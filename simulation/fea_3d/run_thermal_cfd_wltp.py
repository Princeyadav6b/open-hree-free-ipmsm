"""
run_thermal_cfd_wltp.py — Cooling-Jacket Hydraulics (50/50 water-glycol,
6–14 L/min), Genuine 3D Anisotropic Stator-Slot + End-Winding + Al 6061
Housing Steady Thermal FEA (gmsh 3D + TetP1), and Full 1,800 s WLTP Class-3b
Drive-Cycle Thermal Simulation using real v6.1 FEM LUT losses.

Outputs:
  - simulation/fea_3d/v6p2_thermal_wltp.json
  - docs/plots/v6p2_wltp_thermal_profile.png
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from typing import Dict, Tuple

import gmsh
import numpy as np
from scipy import sparse
from scipy.integrate import solve_ivp
from scipy.interpolate import RectBivariateSpline
from scipy.sparse.linalg import spsolve

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PY_DIR = os.path.join(REPO_ROOT, "simulation", "python_fem")
RESULTS_DIR = os.path.join(REPO_ROOT, "docs", "results_json")
LUTS_DIR = os.path.join(REPO_ROOT, "control", "luts")
PLOTS_DIR = os.path.join(REPO_ROOT, "docs", "plots")
OUT_DIR = os.path.dirname(os.path.abspath(__file__))
if PY_DIR not in sys.path:
    sys.path.insert(0, PY_DIR)

from v5p2_config import V5P2Params, check_and_tune_v5p2


# ---------------------------------------------------------------------------
# 3a. 50/50 Water-Glycol Cooling-Jacket Hydraulics (6–14 L/min @ 65 C inlet)
# ---------------------------------------------------------------------------
def compute_jacket_hydraulics() -> Dict:
    # Real 50/50 ethylene glycol-water properties at 65 C
    rho = 1040.0       # kg/m^3
    mu = 1.05e-3       # Pa*s
    k_f = 0.405        # W/(m*K)
    cp = 3520.0        # J/(kg*K)
    Pr = cp * mu / k_f # ~9.13

    # Exact v6.0 geometry: 8 circumferential channels, 18 mm x 6 mm, R_mean = 127.4 mm
    w_ch, h_ch = 0.018, 0.006
    A_ch = w_ch * h_ch                  # 1.08e-4 m^2
    P_wet = 2.0 * (w_ch + h_ch)         # 0.048 m
    Dh = 4.0 * A_ch / P_wet             # 0.009 m (9.0 mm)
    L_ring = 2.0 * math.pi * 0.1274     # 0.8005 m
    A_conv_tot = 8.0 * P_wet * L_ring   # 0.3074 m^2 wetted channel area (outer stator jacket wall)
    A_conv_inner = 8.0 * (w_ch + 2.0 * h_ch) * L_ring  # 0.1921 m^2 active inner+side wall

    # Two manifold layouts: 4-parallel x 2-series (low ΔP EV standard!) vs 1-series x 8-pass
    def _eval_layout(n_par: int, n_ser: int, flow_lpm: float, k_minor: float) -> Dict:
        Q_tot = flow_lpm / 60000.0
        Q_ch = Q_tot / n_par
        v = Q_ch / A_ch
        Re = rho * v * Dh / mu
        # Friction factor: laminar 71/Re (rect AR=3:1); turbulent Petukhov + Gnielinski;
        # smooth linear blend in transitional Re in [2300, 4000] so Nu(Re) is strictly monotonic.
        def _gnielinski(re_val: float) -> Tuple[float, float]:
            f_t = (0.790 * math.log(re_val) - 1.64) ** (-2.0)
            nu_t = ((f_t / 8.0) * (re_val - 1000.0) * Pr) / (
                1.0 + 12.7 * math.sqrt(f_t / 8.0) * (Pr ** (2.0 / 3.0) - 1.0)
            )
            return f_t, nu_t

        if Re <= 2300.0:
            f_d = 71.0 / max(Re, 1.0)
            Nu = 4.44  # constant-heat-flux rectangular 3:1 laminar
        elif Re < 4000.0:
            w_tr = (Re - 2300.0) / 1700.0
            f_4k, nu_4k = _gnielinski(4000.0)
            f_d = (1.0 - w_tr) * (71.0 / 2300.0) + w_tr * f_4k
            Nu = (1.0 - w_tr) * 4.44 + w_tr * nu_4k
        else:
            f_d, Nu = _gnielinski(Re)
        L_path = n_ser * L_ring
        dp_fric = f_d * (L_path / Dh) * 0.5 * rho * v * v
        dp_minor = k_minor * n_ser * 0.5 * rho * v * v
        dp_kpa = (dp_fric + dp_minor) * 1e-3
        h_j = Nu * k_f / Dh
        mdot = rho * Q_tot
        # Coolant ΔT for 100 kW cont (~1.85 kW loss) and 210.7 kW peak (~4.62 kW loss)
        dt_100 = 1853.0 / (mdot * cp)
        dt_210 = 4619.6 / (mdot * cp)
        return {
            "flow_lpm": flow_lpm, "v_m_s": float(v), "Re": float(Re),
            "Nu": float(Nu), "h_jacket_W_m2K": float(h_j),
            "dP_kPa": float(dp_kpa), "dT_100kW_K": float(dt_100), "dT_210kW_K": float(dt_210),
        }

    flows = [6.0, 8.0, 10.0, 12.0, 14.0]
    par4_ser2 = [_eval_layout(4, 2, fl, 1.8) for fl in flows]   # 4 parallel pairs in series (realistic EV manifold)
    ser8 = [_eval_layout(1, 8, fl, 2.0) for fl in flows]        # all 8 rings in series
    nom = par4_ser2[2]  # 10 L/min design point!
    return {
        "fluid": "50/50 water-glycol @ 65 C inlet (rho=1040, mu=1.05e-3, k=0.405, cp=3520, Pr=9.13)",
        "geometry": "8 x (18 x 6 mm), Dh=9.0 mm, L_ring=0.8005 m, A_inner_wall=0.192 m^2",
        "layout_4par_2ser": par4_ser2,
        "layout_1ser_8pass": ser8,
        "nominal_design_point": {"layout": "4-parallel x 2-series", **nom},
        "passes_dP_lt_50kPa": bool(nom["dP_kPa"] < 50.0),
    }


# ---------------------------------------------------------------------------
# 3b. Genuine 3D Anisotropic Stator + End-Winding + Housing Thermal FEA
# ---------------------------------------------------------------------------
def run_3d_stator_thermal_fea(p: V5P2Params, h_jacket: float) -> Dict:
    t0 = time.time()
    th_ref = json.load(open(os.path.join(RESULTS_DIR, "v5p2_thermal_results.json"), encoding="utf-8"))
    # Exact 100 kW continuous losses (4,000 rpm, Step A)
    la = th_ref["enclosed_air_h50"]["stepA_100kW_4000rpm_ss"]["losses_and_balance"]
    P_cu_slot = float(la["P_cu_slot_W"])
    P_cu_end = float(la["P_cu_end_W"])
    P_fe_st = float(la["P_fe_stator_W"])

    # Exact 1/96 sector (half slot pitch = 3.75 deg) x axial half-length [0..147 mm] (Z=0 mid-stack symmetry!)
    a0, a1 = 0.0, math.radians(3.75)
    L_half_stk = 0.5 * p.L_stack       # 105.0 mm
    L_ew = p.end_copper_extra          # 30.0 mm
    L_hsg = L_half_stk + 42.0          # 147.0 mm
    r_si, r_so = p.R_si, p.R_so        # 77.0, 116.4
    r_hsg_out = r_so + 8.0             # 124.4 (jacket inner coolant wall!)
    r_sl_in, r_sl_out = r_si + p.tip_depth + 0.5, r_so - p.yoke - 0.35  # 80.0, 103.15
    a_slot_half = math.radians(1.65)   # exact half-slot angular width ~1.65 deg (tooth = 2.10 deg)

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.option.setNumber("Mesh.Algorithm3D", 1)
    gmsh.model.add("stator_thermal_3d")
    occ = gmsh.model.occ

    def _wedge_vol(ri, ro, th0, th1, z0, h):
        p1 = occ.addPoint(ri * math.cos(th0), ri * math.sin(th0), z0)
        p2 = occ.addPoint(ro * math.cos(th0), ro * math.sin(th0), z0)
        p3 = occ.addPoint(ro * math.cos(th1), ro * math.sin(th1), z0)
        p4 = occ.addPoint(ri * math.cos(th1), ri * math.sin(th1), z0)
        pc = occ.addPoint(0.0, 0.0, z0)
        s = occ.addPlaneSurface([occ.addCurveLoop([occ.addLine(p1, p2), occ.addCircleArc(p2, pc, p3), occ.addLine(p3, p4), occ.addCircleArc(p4, pc, p1)])])
        ext = occ.extrude([(2, s)], 0.0, 0.0, h)
        return [(d, t) for d, t in ext if d == 3]

    # Build 4 distinct conformal regions: Cu slot, Cu end-winding, Stator Fe, Al Housing
    v_cu_s = _wedge_vol(r_sl_in, r_sl_out, 0.0, a_slot_half, 0.0, L_half_stk)
    v_cu_e = _wedge_vol(r_sl_in, r_sl_out, 0.0, a1, L_half_stk, L_ew)
    v_fe_full = _wedge_vol(r_si, r_so, 0.0, a1, 0.0, L_half_stk)
    v_fe, _ = occ.cut(v_fe_full, occ.copy(v_cu_s), removeObject=True, removeTool=True)
    v_hsg = _wedge_vol(r_so, r_hsg_out, 0.0, a1, 0.0, L_hsg)

    all_in = v_cu_s + v_cu_e + v_fe + v_hsg
    _, omap = occ.fragment(all_in, [])
    occ.synchronize()

    n_cs, n_ce, n_fe = len(v_cu_s), len(v_cu_e), len(v_fe)
    def _tags(i0, i1):
        return sorted({t for i in range(i0, i1) for d, t in omap[i] if d == 3})
    tags_cs = _tags(0, n_cs)
    tags_ce = _tags(n_cs, n_cs + n_ce)
    tags_fe = _tags(n_cs + n_ce, n_cs + n_ce + n_fe)
    tags_hs = _tags(n_cs + n_ce + n_fe, len(all_in))

    gmsh.model.mesh.setSize(gmsh.model.getEntities(0), 4.0)
    gmsh.model.mesh.generate(3)

    nt, nc, _ = gmsh.model.mesh.getNodes()
    t2i = {int(t): i for i, t in enumerate(nt)}
    pts = np.asarray(nc, float).reshape(-1, 3)

    tets_l, mat_l = [], []
    for mid, tlist in [(1, tags_cs), (2, tags_ce), (3, tags_fe), (4, tags_hs)]:
        for vt in tlist:
            ets, _, ens = gmsh.model.mesh.getElements(3, vt)
            for et, en in zip(ets, ens):
                if et == 4:
                    arr = np.vectorize(t2i.__getitem__)(np.asarray(en, np.int64).reshape(-1, 4))
                    tets_l.append(arr); mat_l.append(np.full(len(arr), mid, np.int32))
    tets = np.vstack(tets_l)
    mat = np.concatenate(mat_l)

    # Extract exterior triangles for Robin convection BCs
    tri_l = []
    for d, st in gmsh.model.getEntities(2):
        ets, _, ens = gmsh.model.mesh.getElements(2, st)
        for et, en in zip(ets, ens):
            if et == 2:
                tri_l.append(np.vectorize(t2i.__getitem__)(np.asarray(en, np.int64).reshape(-1, 3)))
    tris_b = np.vstack(tri_l)
    gmsh.finalize()

    used = np.unique(tets); rm = np.full(len(pts), -1, np.int64); rm[used] = np.arange(len(used))
    pts = pts[used]; tets = rm[tets]
    tb = rm[tris_b]; tris_b = tb[np.all(tb >= 0, axis=1)]
    n_nodes, n_tets = len(pts), len(tets)
    pts_m = pts * 1e-3

    # Exact TetP1 anisotropic conduction matrix: K_e = vol * sum(G^T k G)
    xe = pts_m[tets]
    Mj = np.ones((n_tets, 4, 4)); Mj[:, :, 1:] = xe
    vol = np.abs(np.linalg.det(Mj)) / 6.0
    grads = np.linalg.inv(Mj)[:, 1:, :].transpose(0, 2, 1)  # (ne, 4, 3): [dNx, dNy, dNz]

    # Effective thermal conductivities (W/m·K):
    #   1 = Cu slot (equiv. homogenized incl. 0.35 mm Class-H liner serial resistance ~ k_rad=1.45, k_ax=250)
    #   2 = Cu end-winding (potted VPI, k_rad=2.5, k_ax=180)
    #   3 = CRNO stator laminations (anisotropic: k_rad=28.0, k_ax=1.5)
    #   4 = Al 6061-T6 housing (isotropic k=167.0)
    k_xy = np.where(mat == 1, 1.45, np.where(mat == 2, 2.5, np.where(mat == 3, 28.0, 167.0)))
    k_z = np.where(mat == 1, 250.0, np.where(mat == 2, 180.0, np.where(mat == 3, 1.5, 167.0)))

    Ke = np.einsum("e,e,ei,ej->eij", vol, k_xy, grads[:, :, 0], grads[:, :, 0])
    Ke += np.einsum("e,e,ei,ej->eij", vol, k_xy, grads[:, :, 1], grads[:, :, 1])
    Ke += np.einsum("e,e,ei,ej->eij", vol, k_z, grads[:, :, 2], grads[:, :, 2])
    K = sparse.csc_matrix((Ke.ravel(), (np.repeat(tets, 4, axis=1).ravel(), np.tile(tets, (1, 4)).ravel())), shape=(n_nodes, n_nodes))

    # Exact volumetric heat sources (1/96 sector carries 1/96 of full-machine losses!)
    # Divide by 2 for axial half-length -> wait: total sector volume = 1/96 of full machine (48 slots * 2 sides * 2 half-lengths?
    # Full machine = 48 slots x 2 halves (axial) x 2 (left/right symmetry of slot) = 192 sectors!
    frac = 1.0 / 192.0
    v_cs = float(np.sum(vol[mat == 1]))
    v_ce = float(np.sum(vol[mat == 2]))
    v_fe = float(np.sum(vol[mat == 3]))
    q_vol = np.where(mat == 1, (P_cu_slot * frac) / v_cs,
            np.where(mat == 2, (P_cu_end * frac) / v_ce,
            np.where(mat == 3, (P_fe_st * frac) / v_fe, 0.0)))
    f = np.zeros(n_nodes)
    for i in range(4):
        np.add.at(f, tets[:, i], q_vol * vol / 4.0)

    # Robin convection BCs: K += h * M_b, f += h * T_inf * b_vec
    T_cool = 65.0
    tc = np.mean(pts[tris_b], axis=1)
    rc = np.hypot(tc[:, 0], tc[:, 1])
    zc = tc[:, 2]
    ta = 0.5 * np.linalg.norm(np.cross(pts_m[tris_b[:, 1]] - pts_m[tris_b[:, 0]], pts_m[tris_b[:, 2]] - pts_m[tris_b[:, 0]]), axis=1)

    # Jacket outer wall (r = r_hsg_out, z <= L_half_stk + 8 mm) & end-winding air surfaces (h_end = 50 W/m^2K)
    m_jkt = (np.abs(rc - r_hsg_out) < 0.25) & (zc <= L_half_stk + 8.0)
    m_ew_air = (zc >= L_half_stk + L_ew - 0.3) & (zc <= L_half_stk + L_ew + 0.3) & (rc >= r_sl_in - 0.5) & (rc <= r_sl_out + 0.5)
    m_ew_rad = (zc > L_half_stk + 0.3) & (zc < L_half_stk + L_ew - 0.3) & ((np.abs(rc - r_sl_in) < 0.5) | (np.abs(rc - r_sl_out) < 0.5))

    def _apply_robin(mask, h_val, T_inf):
        nonlocal K, f
        if not np.any(mask):
            return
        tr = tris_b[mask]
        ar = ta[mask]
        Me_loc = (h_val / 12.0) * np.array([[2, 1, 1], [1, 2, 1], [1, 1, 2]])
        Me = ar[:, None, None] * Me_loc[None, :, :]
        K = K + sparse.csc_matrix((Me.ravel(), (np.repeat(tr, 3, axis=1).ravel(), np.tile(tr, (1, 3)).ravel())), shape=(n_nodes, n_nodes))
        for k in range(3):
            np.add.at(f, tr[:, k], h_val * T_inf * ar / 3.0)

    def _solve_case(h_end: float) -> Dict:
        # Include stator-OD-to-Al shrink-fit contact resistance h_contact = 3,000 W/(m^2*K) in series with h_jacket
        h_jkt_eff = 1.0 / (1.0 / h_jacket + 1.0 / 3000.0)
        _apply_robin(m_jkt, h_jkt_eff, T_cool)
        _apply_robin(m_ew_air | m_ew_rad, h_end, T_cool)
        T = spsolve(K.tocsc(), f)
        res = float(np.linalg.norm(K @ T - f) / max(np.linalg.norm(f), 1e-12))
        T_e = np.mean(T[tets], axis=1)
        out_c = {
            "h_end_W_m2K": h_end, "h_jacket_eff_incl_contact_W_m2K": float(h_jkt_eff),
            "solver_rel_residual": res,
            "T_cu_slot_max_C": float(np.max(T_e[mat == 1])),
            "T_cu_slot_mean_C": float(np.mean(T_e[mat == 1])),
            "T_cu_end_max_C": float(np.max(T_e[mat == 2])),
            "T_cu_end_mean_C": float(np.mean(T_e[mat == 2])),
            "T_stator_fe_mean_C": float(np.mean(T_e[mat == 3])),
            "T_housing_mean_C": float(np.mean(T_e[mat == 4])),
        }
        return out_c

    # Solve enclosed air (h_end=50) and oil spray (h_end=350) cleanly
    K_save, f_save = K.copy(), f.copy()
    res_air = _solve_case(50.0)
    K, f = K_save, f_save
    res_oil = _solve_case(350.0)

    return {
        "backend": "gmsh 5.0.0 3D Delaunay tetrahedra + anisotropic TetP1 conduction (direct spsolve)",
        "n_nodes": int(n_nodes),
        "n_tets": int(n_tets),
        "h_jacket_applied_W_m2K": float(h_jacket),
        "conductivities_W_mK": {"cu_slot_equiv": [1.45, 250.0], "cu_end_potted": [2.5, 180.0], "stator_fe": [28.0, 1.5], "al6061": 167.0},
        "enclosed_air_h50": res_air,
        "oil_spray_h350": res_oil,
        "passes_cu_hotspot_lt_180C_air": bool(max(res_air["T_cu_slot_max_C"], res_air["T_cu_end_max_C"]) < 180.0),
        "runtime_s": float(time.time() - t0),
    }


# ---------------------------------------------------------------------------
# 3c. 1,800 s WLTP Class-3b Representative Drive-Cycle Thermal Simulation
# ---------------------------------------------------------------------------
def _build_wltp_class3b_profile() -> Tuple[np.ndarray, np.ndarray]:
    """
    Construct a 1,800 s WLTP Class-3b envelope velocity profile (m/s) matching
    the official 4-phase durations & speed milestones (Low 589s/56.5 km/h,
    Med 433s/76.6 km/h, High 455s/97.4 km/h, Extra-High 323s/131.3 km/h;
    total ~23.3 km, avg ~46.5 km/h). Clearly labeled representative profile
    since no proprietary WLTP CSV is bundled offline.
    """
    t = np.arange(0, 1801, dtype=float)
    v_kmh = np.zeros_like(t)
    # Build realistic stop-go + acceleration + cruise micro-trips inside each phase
    rng = np.random.default_rng(2026)
    def _add_phase(t0, t1, peak_kmh, n_pulses, duty_stop=0.14):
        seg = np.linspace(0, 1, t1 - t0)
        wave = np.zeros_like(seg)
        for p_i in range(n_pulses):
            c0 = (p_i + 0.08) / n_pulses
            c1 = (p_i + 1.0 - duty_stop) / n_pulses
            m = (seg >= c0) & (seg <= c1)
            u = (seg[m] - c0) / max(c1 - c0, 1e-6)
            amp = peak_kmh * (0.55 + 0.45 * (1.0 if p_i == n_pulses - 1 else (0.5 + 0.5 * math.sin(1.9 * p_i + 0.7))))
            # Smooth trapezoidal cruise profile
            shape = np.minimum(1.0, np.minimum(u / 0.22, (1.0 - u) / 0.18))
            wave[m] = amp * (shape ** 0.85) * (0.94 + 0.06 * np.sin(11.0 * u + p_i))
        v_kmh[t0:t1] = np.clip(wave, 0.0, peak_kmh)

    _add_phase(0, 589, 56.5, 6, 0.22)
    _add_phase(589, 1022, 76.6, 4, 0.14)
    _add_phase(1022, 1477, 97.4, 3, 0.08)
    _add_phase(1477, 1800, 131.3, 2, 0.05)
    # Smooth lightly to keep accelerations realistic (<= 1.75 m/s^2)
    kernel = np.ones(7) / 7.0
    v_kmh = np.convolve(v_kmh, kernel, mode="same")
    v_kmh[0] = 0.0; v_kmh[-1] = 0.0
    return t, v_kmh / 3.6  # m/s


def run_wltp_thermal(p: V5P2Params, h_jacket: float) -> Dict:
    t, v = _build_wltp_class3b_profile()
    dt = 1.0
    acc = np.gradient(v, dt)
    m_veh, CdA, Crr, R_tire, G_ratio, eta_gb = 1850.0, 0.65, 0.009, 0.365, 8.0, 0.97
    rho_air, g_acc = 1.225, 9.81
    F_drag = 0.5 * rho_air * CdA * v * v
    F_roll = np.where(v > 0.05, m_veh * g_acc * Crr, 0.0)
    F_tot = m_veh * acc + F_drag + F_roll
    P_wheel = F_tot * v
    rpm = (v / (2.0 * math.pi * R_tire)) * G_ratio * 60.0
    wm = 2.0 * math.pi * rpm / 60.0
    wm_safe = np.where(wm > 1.0, wm, 1.0)
    T_motor = np.where(wm > 1.0, np.where(P_wheel >= 0, P_wheel / (eta_gb * wm_safe), P_wheel * eta_gb / wm_safe), 0.0)
    T_motor = np.clip(T_motor, -200.0, 381.0)
    P_motor = T_motor * wm

    # Pull real losses from control/luts/v6p1_dq_maps.json!
    lut = json.load(open(os.path.join(LUTS_DIR, "v6p1_dq_maps.json"), encoding="utf-8"))
    id_v = np.asarray(lut["id_vec_A"], float)
    iq_v = np.asarray(lut["iq_vec_A"], float)
    R_dc = float(lut["R_dc_150C_ohm"])
    p_pairs = int(lut["pole_pairs"])
    spl_t = RectBivariateSpline(id_v, iq_v, np.asarray(lut["T_skewed_Nm"], float))
    spl_h = RectBivariateSpline(id_v, iq_v, np.asarray(lut["P_core_hyst_352Hz_W"], float))
    spl_e = RectBivariateSpline(id_v, iq_v, np.asarray(lut["P_core_eddy_352Hz_W"], float))
    spl_x = RectBivariateSpline(id_v, iq_v, np.asarray(lut["P_core_excess_352Hz_W"], float))
    I_max = float(lut["I_max_A"])
    I_base = float(math.hypot(lut["verification_vs_frozen_v5p2"]["ref_id_A"], lut["verification_vs_frozen_v5p2"]["ref_iq_A"]))

    # Pre-tabulate TRUE MTPA (minimum current magnitude I) for each torque level!
    rr = np.linspace(0.0, I_max, 90)
    bb = np.linspace(0.0, math.pi / 2.0, 61)
    RR, BB = np.meshgrid(rr, bb, indexing="ij")
    IDC, IQC = np.clip((-RR * np.sin(BB)).ravel(), id_v[0], id_v[-1]), np.clip((RR * np.cos(BB)).ravel(), iq_v[0], iq_v[-1])
    TC = np.maximum(spl_t.ev(IDC, IQC), 0.0)
    HC, EC, XC = np.maximum(spl_h.ev(IDC, IQC), 0.0), np.maximum(spl_e.ev(IDC, IQC), 0.0), np.maximum(spl_x.ev(IDC, IQC), 0.0)
    IC = np.hypot(IDC, IQC)

    t_bins = np.linspace(0.0, 381.0, 80)
    i_lut, h_lut, e_lut, x_lut = np.zeros(80), np.zeros(80), np.zeros(80), np.zeros(80)
    for k, tb in enumerate(t_bins):
        if tb <= 1e-6:
            idx = int(np.argmin(IC))
        else:
            cand = np.where(TC >= tb - 0.5)[0]
            if len(cand) > 0:
                idx = int(cand[np.argmin(IC[cand])])
            else:
                idx = int(np.argmin(np.abs(TC - tb)))
        i_lut[k], h_lut[k], e_lut[k], x_lut[k] = IC[idx], HC[idx], EC[idx], XC[idx]

    # Compute exact time-series motor losses at every 1 s step
    t_abs = np.abs(T_motor)
    i_s = np.interp(t_abs, t_bins, i_lut)
    fe = p_pairs * rpm / 60.0
    fr = fe / 352.0
    p_cu = 1.5 * R_dc * (1.0 + 0.25 * fr ** 2) * (i_s ** 2)
    p_fe = np.interp(t_abs, t_bins, h_lut) * fr + np.interp(t_abs, t_bins, e_lut) * (fr ** 2) + np.interp(t_abs, t_bins, x_lut) * (fr ** 1.5)
    sr = rpm / 5280.0
    p_mag = 300.0 * (sr ** 2) * (0.3 + 0.7 * (i_s / I_base) ** 2)
    p_mech = 200.0 * (sr ** 1.2) + 10.435 * (sr ** 2.8)
    p_loss = p_cu + p_fe + p_mag + p_mech

    # Cycle energy metrics (drive energy vs motor loss, plus regen energy!)
    pos_m = P_motor > 0.0
    neg_m = P_motor < 0.0
    E_drive_kWh = float(np.sum(P_motor[pos_m]) * dt / 3.6e6)
    E_regen_kWh = float(np.sum(-P_motor[neg_m]) * dt / 3.6e6)
    E_loss_kWh = float(np.sum(p_loss) * dt / 3.6e6)
    E_elec_in_kWh = E_drive_kWh + float(np.sum(p_loss[pos_m]) * dt / 3.6e6)
    cyc_eta = 100.0 * E_drive_kWh / max(E_elec_in_kWh, 1e-9)

    # 3-node lumped thermal transient (Winding, Stator Fe, Rotor+Magnets) anchored to v5.2 mass & computed h_jacket!
    th_ref = json.load(open(os.path.join(RESULTS_DIR, "v5p2_thermal_results.json"), encoding="utf-8"))
    mb = th_ref["mass_breakdown"]
    C_w = (mb["copper_slot_kg"] + mb["copper_end_kg"]) * 385.0
    C_s = mb["stator_iron_kg"] * 460.0
    C_r = mb["rotor_iron_kg"] * 460.0 + mb["magnets_kg"] * 440.0
    T_cool = 65.0
    G_ws = 1.0 / (0.00035 / (0.25 * 0.24))   # 0.35 mm slot liner over ~0.24 m^2 slot wall -> ~171 W/K
    h_jkt_eff = 1.0 / (1.0 / h_jacket + 1.0 / 3000.0)  # series shrink-fit contact resistance
    G_sc = h_jkt_eff * 0.1536                 # active stator-OD jacket area (matching v5.2)
    G_wa = 50.0 * 0.095                       # enclosed air end-winding cooling
    G_rs = 12.0                               # airgap + shaft oil combined (conservative!)
    G_ro = 1200.0 * (math.pi * 0.014 * 0.210) # 14 mm hollow shaft oil bore

    Tw, Ts, Tr = np.zeros_like(t), np.zeros_like(t), np.zeros_like(t)
    Tw[0], Ts[0], Tr[0] = 65.0, 65.0, 65.0
    for k in range(len(t) - 1):
        # 5 substeps RK1 -> stable since C/G >> 0.2 s
        tw, ts, tr = Tw[k], Ts[k], Tr[k]
        # Scale Cu resistance with live winding temp
        r_scale = (234.5 + tw) / (234.5 + 150.0)
        pc, pf, pr = p_cu[k] * r_scale, p_fe[k], p_mag[k] + 0.5 * p_mech[k]
        for _ in range(5):
            h = dt / 5.0
            dtw = (pc - G_ws * (tw - ts) - G_wa * (tw - T_cool)) / C_w
            dts = (pf + G_ws * (tw - ts) + G_rs * (tr - ts) - G_sc * (ts - T_cool)) / C_s
            dtr = (pr - G_rs * (tr - ts) - G_ro * (tr - T_cool)) / C_r
            tw += dtw * h; ts += dts * h; tr += dtr * h
        Tw[k + 1], Ts[k + 1], Tr[k + 1] = tw, ts, tr

    # Plot 3-panel WLTP profile
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(10.2, 7.8), dpi=160, sharex=True)
    ax1.plot(t, v * 3.6, color="#1d4ed8", lw=1.4, label=f"Speed (dist={np.sum(v)*dt/1e3:.2f} km, avg={np.mean(v)*3.6:.1f} km/h)")
    ax1.set_ylabel("Speed (km/h)"); ax1.legend(loc="upper left", fontsize=8.0); ax1.grid(True, alpha=0.25)
    ax1.set_title("v6.2 1,800 s WLTP Class-3b Representative Thermal Drive-Cycle (1,850 kg EV, 8.0:1 GB, 65 °C Coolant)", fontsize=10.2, weight="bold")
    ax2.plot(t, P_motor * 1e-3, color="#0f766e", lw=1.0, alpha=0.85, label=f"Motor Power (pk={np.max(P_motor)*1e-3:.1f} kW, η_cyc={cyc_eta:.2f}%)")
    ax2_r = ax2.twinx()
    ax2_r.plot(t, p_loss * 1e-3, color="#dc2626", lw=1.0, alpha=0.8, label=f"Total Loss (E_loss={E_loss_kWh:.3f} kWh)")
    ax2.set_ylabel("Power (kW)", color="#0f766e"); ax2_r.set_ylabel("Loss (kW)", color="#dc2626")
    ax2.legend(loc="upper left", fontsize=7.8); ax2_r.legend(loc="upper right", fontsize=7.8); ax2.grid(True, alpha=0.25)
    ax3.plot(t, Tw, color="#dc2626", lw=1.8, label=f"Winding Cu (max={np.max(Tw):.1f} °C)")
    ax3.plot(t, Tr, color="#7c3aed", lw=1.8, label=f"Rotor / Magnets (max={np.max(Tr):.1f} °C)")
    ax3.plot(t, Ts, color="#2563eb", lw=1.5, label=f"Stator Fe (max={np.max(Ts):.1f} °C)")
    ax3.axhline(150.0, color="#16a34a", ls=":", lw=1.1, label="Magnet Limit (150 °C)")
    ax3.set_xlabel("Time (s)"); ax3.set_ylabel("Temperature (°C)"); ax3.set_ylim(60.0, 158.0)
    ax3.legend(loc="center left", fontsize=7.8, ncol=2, framealpha=0.94); ax3.grid(True, alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(PLOTS_DIR, "v6p2_wltp_thermal_profile.png"), dpi=160)
    plt.close(fig)

    return {
        "profile_note": "Representative synthetic WLTP Class-3b envelope (Low 589s/56.5, Med 433s/76.6, High 455s/97.4, ExHigh 323s/131.3 km/h); no official CSV bundled offline.",
        "vehicle": {"mass_kg": m_veh, "CdA_m2": CdA, "Crr": Crr, "R_tire_m": R_tire, "gear_ratio": G_ratio, "eta_gb": eta_gb},
        "distance_km": float(np.sum(v) * dt / 1e3),
        "avg_speed_kmh": float(np.mean(v) * 3.6),
        "max_speed_kmh": float(np.max(v) * 3.6),
        "drive_energy_kWh": E_drive_kWh,
        "regen_energy_kWh": E_regen_kWh,
        "motor_loss_energy_kWh": E_loss_kWh,
        "cycle_motor_only_efficiency_pct": float(cyc_eta),
        "max_T_winding_C": float(np.max(Tw)),
        "max_T_stator_fe_C": float(np.max(Ts)),
        "max_T_rotor_magnet_C": float(np.max(Tr)),
        "magnet_margin_to_150C_K": float(150.0 - np.max(Tr)),
        "passes_magnet_lt_150C": bool(np.max(Tr) < 150.0),
        "passes_winding_lt_180C": bool(np.max(Tw) < 180.0),
    }


def main():
    em = json.load(open(os.path.join(RESULTS_DIR, "v5p2_em_results.json"), encoding="utf-8"))
    d = em["params"]
    p, _ = check_and_tune_v5p2(V5P2Params(
        R_ro=d["R_ro"], L_stack=d["L_stack"], yoke=d["yoke"],
        tooth_width=d["tooth_width"], main_slot_depth=d["main_slot_depth"],
        tip_depth=d["tip_depth"], rib_inter1=d["rib_inter1"],
        rib_d1=d["rib_d1"], rib_d2=d["rib_d2"],
        bridge1=d["bridge1"], bridge2=d["bridge2"], pocket_fillet=d["pocket_fillet"],
    ))

    print("[v6.2 Mod 3a] Computing 50/50 water-glycol cooling jacket hydraulics...", flush=True)
    hyd = compute_jacket_hydraulics()
    nd = hyd["nominal_design_point"]
    print(f"  10 L/min (4par x 2ser): v={nd['v_m_s']:.2f} m/s, Re={nd['Re']:,.0f}, h={nd['h_jacket_W_m2K']:,.0f} W/m2K, dP={nd['dP_kPa']:.2f} kPa, dT100={nd['dT_100kW_K']:.2f} K", flush=True)

    print("[v6.2 Mod 3b] Running 3D anisotropic stator+EW+housing steady thermal FEA...", flush=True)
    t3d = run_3d_stator_thermal_fea(p, nd["h_jacket_W_m2K"])
    print(f"  3D Mesh: {t3d['n_tets']} tets | air h=50: Cu_end_max={t3d['enclosed_air_h50']['T_cu_end_max_C']:.1f} C | oil h=350: Cu_end_max={t3d['oil_spray_h350']['T_cu_end_max_C']:.1f} C", flush=True)

    print("[v6.2 Mod 3c] Running 1,800 s WLTP Class-3b thermal simulation...", flush=True)
    wltp = run_wltp_thermal(p, nd["h_jacket_W_m2K"])
    print(f"  WLTP: {wltp['distance_km']:.2f} km, η_cyc={wltp['cycle_motor_only_efficiency_pct']:.2f}%, max Tw={wltp['max_T_winding_C']:.1f} C, max Tm={wltp['max_T_rotor_magnet_C']:.1f} C", flush=True)

    json.dump({"cooling_hydraulics": hyd, "thermal_3d_stator": t3d, "wltp_1800s_thermal": wltp}, open(os.path.join(OUT_DIR, "v6p2_thermal_wltp.json"), "w"), indent=2)


if __name__ == "__main__":
    main()
