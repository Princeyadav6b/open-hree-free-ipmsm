"""
generate_dq_maps.py — Genuine nonlinear 2D P2 FEM (Id, Iq) flux-linkage,
inductance (apparent + incremental), torque, copper-loss & Bertotti core-loss
map generator for the frozen v5.2 HREE-Free 210 kW EV IPMSM.

Also executes:
  - Peak operating-point cross-check vs docs/results_json/v5p2_em_results.json
  - Exact 0.6 mm FEM 150 C demagnetization check at the LTspice ASC peak (-838.0 A)
  - 20 C cold-PM open-circuit Psi_pm check for UCG/ASC fault accuracy

Outputs:
  - control/luts/v6p1_dq_maps.json
  - control/luts/v6p1_dq_maps.csv
"""

from __future__ import annotations

import csv
import json
import math
import os
import sys
import time
from typing import Dict

import numpy as np

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PY_DIR = os.path.join(REPO_ROOT, "simulation", "python_fem")
RESULTS_DIR = os.path.join(REPO_ROOT, "docs", "results_json")
LUTS_DIR = os.path.join(REPO_ROOT, "control", "luts")
if PY_DIR not in sys.path:
    sys.path.insert(0, PY_DIR)

from v5_common import CRNOMaterial, compute_resistance
from v5_geometry import _tag_and_build_gmsh_em_data
from v5_em_solver import EMNonlinearSolver, align_rotor_d_axis, solve_dq
from v5p2_config import V5P2Params, check_and_tune_v5p2


def _load_frozen_v5p2():
    em = json.load(open(os.path.join(RESULTS_DIR, "v5p2_em_results.json"), encoding="utf-8"))
    d = em["params"]
    p = V5P2Params(
        R_ro=d["R_ro"], L_stack=d["L_stack"], yoke=d["yoke"],
        tooth_width=d["tooth_width"], main_slot_depth=d["main_slot_depth"],
        tip_depth=d["tip_depth"], rib_inter1=d["rib_inter1"],
        rib_d1=d["rib_d1"], rib_d2=d["rib_d2"],
        bridge1=d["bridge1"], bridge2=d["bridge2"],
        pocket_fillet=d["pocket_fillet"],
    )
    p, geom_rep = check_and_tune_v5p2(p)
    return p, geom_rep, em


def main() -> None:
    t0 = time.time()
    os.makedirs(LUTS_DIR, exist_ok=True)
    p, geom_rep, em_ref = _load_frozen_v5p2()
    crno = CRNOMaterial()
    slot_area = geom_rep["slot_main_area_mm2"]

    # Current limit strictly obeying BOTH I <= 919.24 A and J_pk <= 15.0 A/mm^2
    I_jcap = p.J_pk_max * (p.fill * slot_area) * p.paths / (2.0 * p.N_coil)
    I_max = float(min(p.I_ph_pk_max, I_jcap))

    # Frozen v5.2 skew factor (avg 2-step 3.75 deg skewed / theta=0 peak torque)
    op5_ref = em_ref["operating_points"]["5280rpm_210kW_400V"]
    sw5_ref = em_ref["sweep_6step_5280rpm"]
    sk_ratio = float(sw5_ref["avg_T_vw_Nm"] / op5_ref["T_vw_Nm"])  # ~0.86799

    f_base = 5280.0 * p.p / 60.0  # 352.0 Hz
    R_dc_150 = compute_resistance(p, slot_area, T_w_C=150.0, freq_Hz=0.0)["R_dc_ohm"]
    R_ac_352 = compute_resistance(p, slot_area, T_w_C=150.0, freq_Hz=f_base)["R_ac_ohm"]

    print(f"[v6.1 Map] Building 9x9 nonlinear P2 FEM grid (Id in [{-I_max:.1f}, 0], Iq in [0, {I_max:.1f}] A, 150 C PM)...", flush=True)
    md = _tag_and_build_gmsh_em_data(p, 0.0, lc_gap=1.0, lc_core=2.4, lc_mag=1.1)
    sv = EMNonlinearSolver(p, md, crno=crno, T_mag_C=150.0)
    align = align_rotor_d_axis(sv)
    th_d0 = align["theta_d0_mech_deg"]
    psi_pm_150 = float(align["psi_pm_d_Wb"])

    # 9x9 grid (81 genuine nonlinear 2D FEM solves, serpentine warm start for fast convergence)
    id_vec = np.linspace(-I_max, 0.0, 9)
    iq_vec = np.linspace(0.0, I_max, 9)
    nid, niq = len(id_vec), len(iq_vec)

    psi_d = np.zeros((nid, niq))
    psi_q = np.zeros((nid, niq))
    t_vw0 = np.zeros((nid, niq))
    t_dq0 = np.zeros((nid, niq))
    t_skew = np.zeros((nid, niq))
    p_cu = np.zeros((nid, niq))
    p_hyst = np.zeros((nid, niq))
    p_eddy = np.zeros((nid, niq))
    p_exc = np.zeros((nid, niq))
    p_core = np.zeros((nid, niq))
    b_tooth = np.zeros((nid, niq))
    b_yoke = np.zeros((nid, niq))

    for i_idx in range(nid):
        # Serpentine sweep along Iq keeps Newton warm-start ultra-close!
        j_order = range(niq) if (i_idx % 2 == 0) else range(niq - 1, -1, -1)
        for j_idx in j_order:
            ida = float(id_vec[i_idx])
            iqa = float(iq_vec[j_idx])
            sol = solve_dq(sv, ida, iqa, th_d0, 0.0)
            cl = sv.compute_bertotti_core_loss(sol, f_base)
            psi_d[i_idx, j_idx] = sol["psi_d_Wb"]
            psi_q[i_idx, j_idx] = sol["psi_q_Wb"]
            t_vw0[i_idx, j_idx] = sol["T_vw"]
            t_dq0[i_idx, j_idx] = sol["T_dq"]
            t_skew[i_idx, j_idx] = sol["T_vw"] * sk_ratio
            p_cu[i_idx, j_idx] = 1.5 * R_ac_352 * (ida * ida + iqa * iqa)
            p_hyst[i_idx, j_idx] = cl["stator_hyst_W"] + cl["rotor_ripple_loss_W"] * 0.4
            p_eddy[i_idx, j_idx] = cl["stator_eddy_W"] + cl["rotor_ripple_loss_W"] * 0.4
            p_exc[i_idx, j_idx] = cl["stator_excess_W"] + cl["rotor_ripple_loss_W"] * 0.2
            p_core[i_idx, j_idx] = cl["total_core_loss_W"]
            b_tooth[i_idx, j_idx] = sol["B_tooth"]["mean"]
            b_yoke[i_idx, j_idx] = sol["B_yoke"]["mean"]
        print(f"  Row {i_idx + 1}/{nid} (Id={id_vec[i_idx]:7.1f} A) done ({time.time() - t0:.1f} s)", flush=True)

    # Incremental inductances from central differences on the 9x9 nonlinear flux maps
    ld_inc = np.gradient(psi_d, id_vec, axis=0)
    lq_inc = np.gradient(psi_q, iq_vec, axis=1)

    # Apparent inductances: Ld_app = (Psi_d - Psi_d(0, Iq)) / Id, Lq_app = Psi_q / Iq
    # (Fall back cleanly to incremental value along the zero-current axis!)
    ld_app = np.zeros_like(psi_d)
    lq_app = np.zeros_like(psi_q)
    for i_idx, ida in enumerate(id_vec):
        for j_idx, iqa in enumerate(iq_vec):
            if abs(ida) > 1e-6:
                ld_app[i_idx, j_idx] = (psi_d[i_idx, j_idx] - psi_d[-1, j_idx]) / ida
            else:
                ld_app[i_idx, j_idx] = ld_inc[i_idx, j_idx]
            if abs(iqa) > 1e-6:
                lq_app[i_idx, j_idx] = psi_q[i_idx, j_idx] / iqa
            else:
                lq_app[i_idx, j_idx] = lq_inc[i_idx, j_idx]

    # Verify map interpolation at frozen v5.2 op5 (5,280 rpm / 400 V)
    from scipy.interpolate import RectBivariateSpline
    spl_t = RectBivariateSpline(id_vec, iq_vec, t_skew)
    spl_pd = RectBivariateSpline(id_vec, iq_vec, psi_d)
    spl_pq = RectBivariateSpline(id_vec, iq_vec, psi_q)
    t_map_op5 = float(spl_t(op5_ref["id_A"], op5_ref["iq_A"])[0, 0])
    pd_map_op5 = float(spl_pd(op5_ref["id_A"], op5_ref["iq_A"])[0, 0])
    pq_map_op5 = float(spl_pq(op5_ref["id_A"], op5_ref["iq_A"])[0, 0])
    res_t_pct = 100.0 * (t_map_op5 - sw5_ref["avg_T_vw_Nm"]) / sw5_ref["avg_T_vw_Nm"]
    res_pd_mwb = (pd_map_op5 - op5_ref["psi_d_Wb"]) * 1e3
    res_pq_mwb = (pq_map_op5 - op5_ref["psi_q_Wb"]) * 1e3
    print(f"[v6.1 Verify] Map @ op5: T_sk={t_map_op5:.2f} Nm vs ref {sw5_ref['avg_T_vw_Nm']:.2f} Nm ({res_t_pct:+.3f}%)", flush=True)
    print(f"              Psi_d err={res_pd_mwb:+.3f} mWb | Psi_q err={res_pq_mwb:+.3f} mWb", flush=True)

    # Also compute true 0.6 mm FEM 20 C Psi_pm AND 150 C demag at LTspice peak (-838.0 A) + ASC ss!
    print("[v6.1 ASC/Demag] Running 0.6 mm FEM checks: 20 C OC + 150 C (-838.0 A LTspice peak)...", flush=True)
    md06 = _tag_and_build_gmsh_em_data(p, 0.0, lc_gap=0.6, lc_core=1.7, lc_mag=0.8)
    sv150 = EMNonlinearSolver(p, md06, crno=crno, T_mag_C=150.0)
    al150 = align_rotor_d_axis(sv150); th150 = al150["theta_d0_mech_deg"]
    # Exact 150 C demag at LTspice 15k loaded-to-ASC peak (-838.0 A)
    sp_ref = json.load(open(os.path.join(REPO_ROOT, "simulation", "ltspice", "v5p2_spice_results.json"), encoding="utf-8"))
    id_lt_pk = float(sp_ref["ltspice_runs"]["15000rpm"]["id_peak_neg_A"])
    sol_lt838 = solve_dq(sv150, id_lt_pk, 0.0, th150, 0.0)
    dem_lt838 = sv150.compute_demag_metrics(sol_lt838)
    # Solve exact 150 C steady-state I_asc where Psi_d(Id, 0) = 0
    sv20 = EMNonlinearSolver(p, md06, crno=crno, T_mag_C=20.0)
    al20 = align_rotor_d_axis(sv20); th20 = al20["theta_d0_mech_deg"]
    psi_pm_20 = float(al20["psi_pm_d_Wb"])

    def _find_i_asc_zero_psi(solver_t, th_d, i_guess=-450.0):
        lo, hi = -900.0, -50.0
        for _ in range(28):
            mid = 0.5 * (lo + hi)
            sm = solve_dq(solver_t, mid, 0.0, th_d, 0.0)
            if sm["psi_d_Wb"] > 0.0:
                hi = mid
            else:
                lo = mid
        i_asc = 0.5 * (lo + hi)
        s_asc = solve_dq(solver_t, i_asc, 0.0, th_d, 0.0)
        return float(i_asc), s_asc

    i_asc_150, s_asc_150 = _find_i_asc_zero_psi(sv150, th150)
    i_asc_20, s_asc_20 = _find_i_asc_zero_psi(sv20, th20)
    dem_asc_150 = sv150.compute_demag_metrics(s_asc_150)
    dem_asc_20 = sv20.compute_demag_metrics(s_asc_20)
    # Approximate Ld_secant along d-axis at ASC
    ld_d_150 = al150["psi_pm_d_Wb"] / abs(i_asc_150)
    ld_d_20 = al20["psi_pm_d_Wb"] / abs(i_asc_20)

    print(f"  150 C Psi_pm={al150['psi_pm_d_Wb']*1e3:.3f} mWb | I_asc,ss={i_asc_150:.1f} A (Ld_sec={ld_d_150*1e6:.2f} uH) | demag90={dem_asc_150['demag_area_pct_vs_knee90']:.3f}%", flush=True)
    print(f"   20 C Psi_pm={psi_pm_20*1e3:.3f} mWb | I_asc,ss={i_asc_20:.1f} A (Ld_sec={ld_d_20*1e6:.2f} uH) | demag90={dem_asc_20['demag_area_pct_vs_knee90']:.3f}%", flush=True)
    print(f"  150 C LTspice peak ({id_lt_pk:.1f} A): demag_Hcj={dem_lt838['demag_area_pct_vs_Hcj']:.3f}% | demag_0.9Hcj={dem_lt838['demag_area_pct_vs_knee90']:.3f}% | min_H={dem_lt838['min_Hpar_kAm']:.1f} kA/m", flush=True)

    # Save flat CSV
    csv_path = os.path.join(LUTS_DIR, "v6p1_dq_maps.csv")
    with open(csv_path, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["id_a", "iq_a", "psi_d_wb", "psi_q_wb", "ld_uh", "lq_uh", "torque_nm", "p_cu_w", "p_core_w"])
        for i_idx, ida in enumerate(id_vec):
            for j_idx, iqa in enumerate(iq_vec):
                w.writerow([
                    f"{ida:.4f}", f"{iqa:.4f}",
                    f"{psi_d[i_idx, j_idx]:.8f}", f"{psi_q[i_idx, j_idx]:.8f}",
                    f"{ld_app[i_idx, j_idx] * 1e6:.4f}", f"{lq_app[i_idx, j_idx] * 1e6:.4f}",
                    f"{t_skew[i_idx, j_idx]:.4f}", f"{p_cu[i_idx, j_idx]:.3f}",
                    f"{p_core[i_idx, j_idx]:.3f}",
                ])

    out = {
        "release": "v6.1",
        "solver": "scikit-fem P2 nonlinear 2D FEM (1-pole 45 deg anti-periodic, 150 C PM)",
        "grid_shape": [nid, niq],
        "I_max_A": I_max,
        "pole_pairs": int(p.p),
        "theta_d0_mech_deg": float(th_d0),
        "skew_ratio_2step_3p75deg": sk_ratio,
        "f_core_ref_Hz": float(f_base),
        "R_dc_150C_ohm": float(R_dc_150),
        "R_ac_150C_352Hz_ohm": float(R_ac_352),
        "psi_pm_150C_Wb": psi_pm_150,
        "psi_pm_20C_Wb": psi_pm_20,
        "id_vec_A": id_vec.tolist(),
        "iq_vec_A": iq_vec.tolist(),
        "psi_d_Wb": psi_d.tolist(),
        "psi_q_Wb": psi_q.tolist(),
        "Ld_app_H": ld_app.tolist(),
        "Lq_app_H": lq_app.tolist(),
        "Ld_inc_H": ld_inc.tolist(),
        "Lq_inc_H": lq_inc.tolist(),
        "T_vw_theta0_Nm": t_vw0.tolist(),
        "T_dq_theta0_Nm": t_dq0.tolist(),
        "T_skewed_Nm": t_skew.tolist(),
        "P_cu_150C_352Hz_W": p_cu.tolist(),
        "P_core_352Hz_W": p_core.tolist(),
        "P_core_hyst_352Hz_W": p_hyst.tolist(),
        "P_core_eddy_352Hz_W": p_eddy.tolist(),
        "P_core_excess_352Hz_W": p_exc.tolist(),
        "B_tooth_mean_T": b_tooth.tolist(),
        "B_yoke_mean_T": b_yoke.tolist(),
        "verification_vs_frozen_v5p2": {
            "ref_id_A": float(op5_ref["id_A"]),
            "ref_iq_A": float(op5_ref["iq_A"]),
            "ref_T_skewed_Nm": float(sw5_ref["avg_T_vw_Nm"]),
            "ref_P_kW": float(sw5_ref["avg_T_vw_Nm"] * 2 * math.pi * 5280.0 / 60.0 * 1e-3),
            "map_T_skewed_Nm": t_map_op5,
            "torque_residual_pct": float(res_t_pct),
            "psi_d_residual_mWb": float(res_pd_mwb),
            "psi_q_residual_mWb": float(res_pq_mwb),
        },
        "asc_06mm_fem_checks": {
            "asc_ss_150C": {
                "psi_pm_Wb": float(al150["psi_pm_d_Wb"]),
                "I_asc_ss_A": i_asc_150,
                "Ld_secant_uH": float(ld_d_150 * 1e6),
                "demag_150C": dem_asc_150,
            },
            "asc_ss_20C": {
                "psi_pm_Wb": psi_pm_20,
                "I_asc_ss_A": i_asc_20,
                "Ld_secant_uH": float(ld_d_20 * 1e6),
                "demag_20C": dem_asc_20,
            },
            "ltspice_peak_150C_demag": {
                "I_d_peak_neg_A": id_lt_pk,
                "demag_150C": dem_lt838,
            },
        },
        "runtime_s": float(time.time() - t0),
    }
    json_path = os.path.join(LUTS_DIR, "v6p1_dq_maps.json")
    json.dump(out, open(json_path, "w", encoding="utf-8"), indent=2)
    print(f"[v6.1 Map DONE in {time.time() - t0:.1f} s] Saved {json_path} & {csv_path}", flush=True)


if __name__ == "__main__":
    main()
