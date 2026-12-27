"""
mtpa_fw_analysis.py — Constrained MTPA + Field-Weakening / MTPV Optimizer,
Full Torque-Speed Efficiency Map (500–14,040 rpm), and ASC Fault Safety Audit
using the genuine 9x9 nonlinear FEM LUTs in control/luts/v6p1_dq_maps.json.

Outputs:
  - control/mtpa_fw_results.json
  - control/plots/v6p1_efficiency_map.png
  - control/plots/v6p1_mtpa_fw_trajectories.png
"""

from __future__ import annotations

import json
import math
import os
import time
from typing import Dict, List, Tuple

import numpy as np
from scipy.interpolate import RectBivariateSpline

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CTRL_DIR = os.path.join(REPO_ROOT, "control")
LUTS_DIR = os.path.join(CTRL_DIR, "luts")
PLOTS_DIR = os.path.join(CTRL_DIR, "plots")


def _r_ac(f_e: float, R_dc: float) -> float:
    return R_dc * (1.0 + 0.25 * (f_e / 352.0) ** 2)


def _core_loss_scale(h: np.ndarray, e: np.ndarray, x: np.ndarray, f_e: float) -> np.ndarray:
    fr = f_e / 352.0
    return h * fr + e * (fr ** 2) + x * (fr ** 1.5)


def _aux_mech_losses(rpm: float, i_pk: np.ndarray, i_base: float) -> Tuple[np.ndarray, float, float]:
    sr = rpm / 5280.0
    p_mag = 300.0 * (sr ** 2) * (0.3 + 0.7 * (i_pk / i_base) ** 2)
    p_brg = 200.0 * (sr ** 1.2)
    p_wind = 10.435 * (sr ** 2.8)
    return p_mag, float(p_brg), float(p_wind)


def main() -> None:
    t0 = time.time()
    os.makedirs(PLOTS_DIR, exist_ok=True)

    lut = json.load(open(os.path.join(LUTS_DIR, "v6p1_dq_maps.json"), encoding="utf-8"))
    sp = json.load(open(os.path.join(REPO_ROOT, "simulation", "ltspice", "v5p2_spice_results.json"), encoding="utf-8"))

    id_v = np.asarray(lut["id_vec_A"], float)
    iq_v = np.asarray(lut["iq_vec_A"], float)
    p_pairs = int(lut["pole_pairs"])
    I_max = float(lut["I_max_A"])
    R_dc = float(lut["R_dc_150C_ohm"])
    I_base = float(lut["verification_vs_frozen_v5p2"]["ref_id_A"] ** 2 + lut["verification_vs_frozen_v5p2"]["ref_iq_A"] ** 2) ** 0.5

    V_dc = 400.0
    m_max = 0.95
    V_lim_95 = m_max * V_dc / math.sqrt(3.0)   # 219.393 V (practical SVPWM)
    V_lim_100 = 1.00 * V_dc / math.sqrt(3.0)   # 230.940 V (nominal linear ceiling)

    spl_pd = RectBivariateSpline(id_v, iq_v, np.asarray(lut["psi_d_Wb"], float))
    spl_pq = RectBivariateSpline(id_v, iq_v, np.asarray(lut["psi_q_Wb"], float))
    spl_t = RectBivariateSpline(id_v, iq_v, np.asarray(lut["T_skewed_Nm"], float))
    spl_h = RectBivariateSpline(id_v, iq_v, np.asarray(lut["P_core_hyst_352Hz_W"], float))
    spl_e = RectBivariateSpline(id_v, iq_v, np.asarray(lut["P_core_eddy_352Hz_W"], float))
    spl_x = RectBivariateSpline(id_v, iq_v, np.asarray(lut["P_core_excess_352Hz_W"], float))

    # Build dense pre-evaluated candidate cloud inside current circle (fast exact vectorized search!)
    r_g = np.linspace(0.0, I_max, 95)
    b_g = np.linspace(0.0, math.pi / 2.0, 91)  # beta from 0 (+q) to 90 deg (-d)
    RR, BB = np.meshgrid(r_g, b_g, indexing="ij")
    ID_c = (-RR * np.sin(BB)).ravel()
    IQ_c = (RR * np.cos(BB)).ravel()
    # Clamp tiny spline boundary rounding
    ID_c = np.clip(ID_c, id_v[0], id_v[-1])
    IQ_c = np.clip(IQ_c, iq_v[0], iq_v[-1])
    PD_c = spl_pd.ev(ID_c, IQ_c)
    PQ_c = spl_pq.ev(ID_c, IQ_c)
    T_c = np.maximum(spl_t.ev(ID_c, IQ_c), 0.0)
    H_c = np.maximum(spl_h.ev(ID_c, IQ_c), 0.0)
    E_c = np.maximum(spl_e.ev(ID_c, IQ_c), 0.0)
    X_c = np.maximum(spl_x.ev(ID_c, IQ_c), 0.0)
    I2_c = ID_c * ID_c + IQ_c * IQ_c
    IPK_c = np.sqrt(I2_c)

    # 1. Exact MTPA trajectory (max T at each current radius I_s)
    mtpa_id, mtpa_iq, mtpa_T, mtpa_I = [], [], [], []
    for k, ir in enumerate(r_g):
        sl = slice(k * len(b_g), (k + 1) * len(b_g))
        idx = int(np.argmax(T_c[sl]))
        mtpa_I.append(float(ir))
        mtpa_id.append(float(ID_c[sl][idx]))
        mtpa_iq.append(float(IQ_c[sl][idx]))
        mtpa_T.append(float(T_c[sl][idx]))

    def _solve_speed_envelope(rpm: float, v_lim: float) -> Dict:
        wm = 2.0 * math.pi * rpm / 60.0
        we = p_pairs * wm
        fe = we / (2.0 * math.pi)
        Rs = _r_ac(fe, R_dc)
        vd = Rs * ID_c - we * PQ_c
        vq = Rs * IQ_c + we * PD_c
        vpk = np.hypot(vd, vq)
        feas = vpk <= v_lim
        if not np.any(feas):
            return {"rpm": rpm, "T_max_Nm": 0.0, "P_max_kW": 0.0, "id_A": -I_max, "iq_A": 0.0, "V_pk_V": float(np.min(vpk)), "eta_pct": 0.0}
        # Max torque feasible
        t_f = np.where(feas, T_c, -1.0)
        idx = int(np.argmax(t_f))
        p_cu = 1.5 * Rs * I2_c[idx]
        p_fe = float(_core_loss_scale(H_c[idx], E_c[idx], X_c[idx], fe))
        pmag, pbrg, pwind = _aux_mech_losses(rpm, np.array([IPK_c[idx]]), I_base)
        p_out = float(T_c[idx] * wm)
        p_tot_loss = p_cu + p_fe + float(pmag[0]) + pbrg + pwind
        eta = 100.0 * p_out / max(p_out + p_tot_loss, 1e-6)
        return {
            "rpm": float(rpm), "T_max_Nm": float(T_c[idx]), "P_max_kW": float(p_out * 1e-3),
            "id_A": float(ID_c[idx]), "iq_A": float(IQ_c[idx]), "I_pk_A": float(IPK_c[idx]),
            "V_pk_V": float(vpk[idx]), "P_cu_W": float(p_cu), "P_core_W": float(p_fe),
            "P_mech_est_W": float(pmag[0] + pbrg + pwind), "eta_pct": float(eta),
        }

    rpms_env = np.array([500, 1000, 1500, 2000, 2500, 3000, 3500, 4000, 4500, 4800, 5000, 5280, 6000, 6500, 7500, 8500, 10000, 11700, 13000, 14040], dtype=float)
    env_95 = [_solve_speed_envelope(float(r), V_lim_95) for r in rpms_env]
    env_100 = [_solve_speed_envelope(float(r), V_lim_100) for r in rpms_env]

    # 2. Full Torque-Speed Efficiency Map (m_max = 0.95 practical SVPWM, 500..14,040 rpm x 15..385 Nm)
    rpm_grid = np.linspace(500.0, 14040.0, 28)
    tq_grid = np.linspace(15.0, 381.0, 26)
    eta_map = np.full((len(tq_grid), len(rpm_grid)), np.nan)
    id_star_map = np.full_like(eta_map, np.nan)
    iq_star_map = np.full_like(eta_map, np.nan)

    for j, rpm in enumerate(rpm_grid):
        wm = 2.0 * math.pi * rpm / 60.0
        we = p_pairs * wm
        fe = we / (2.0 * math.pi)
        Rs = _r_ac(fe, R_dc)
        vd = Rs * ID_c - we * PQ_c
        vq = Rs * IQ_c + we * PD_c
        vpk = np.hypot(vd, vq)
        feas = vpk <= V_lim_95
        if not np.any(feas):
            continue
        p_cu_all = 1.5 * Rs * I2_c
        p_fe_all = _core_loss_scale(H_c, E_c, X_c, fe)
        pmag_all, pbrg, pwind = _aux_mech_losses(float(rpm), IPK_c, I_base)
        p_loss_all = p_cu_all + p_fe_all + pmag_all + pbrg + pwind

        t_max_spd = float(np.max(T_c[feas]))
        for i, t_tgt in enumerate(tq_grid):
            if t_tgt > t_max_spd:
                continue
            # Min total loss among feasible cloud points hitting torque within +-2.2 Nm (tight band)
            band = feas & (np.abs(T_c - t_tgt) <= max(2.2, 0.015 * t_tgt))
            if not np.any(band):
                band = feas & (T_c >= t_tgt - 4.0) & (T_c <= t_tgt + 6.0)
            if not np.any(band):
                continue
            idxs = np.where(band)[0]
            best = idxs[int(np.argmin(p_loss_all[idxs]))]
            p_out = float(t_tgt * wm)
            eta_map[i, j] = 100.0 * p_out / (p_out + float(p_loss_all[best]))
            id_star_map[i, j] = float(ID_c[best])
            iq_star_map[i, j] = float(IQ_c[best])

    # Specific key operating efficiencies (exact min-loss lookup at m_max=0.95)
    def _eval_pt(rpm: float, t_tgt: float, v_lim: float = V_lim_95) -> Dict:
        wm = 2.0 * math.pi * rpm / 60.0
        we = p_pairs * wm
        fe = we / (2.0 * math.pi)
        Rs = _r_ac(fe, R_dc)
        vpk = np.hypot(Rs * ID_c - we * PQ_c, Rs * IQ_c + we * PD_c)
        band = (vpk <= v_lim) & (np.abs(T_c - t_tgt) <= 2.5)
        idxs = np.where(band)[0]
        if len(idxs) == 0:
            return {"rpm": rpm, "T_Nm": t_tgt, "feasible": False}
        p_cu_all = 1.5 * Rs * I2_c[idxs]
        p_fe_all = _core_loss_scale(H_c[idxs], E_c[idxs], X_c[idxs], fe)
        pmag_all, pbrg, pwind = _aux_mech_losses(rpm, IPK_c[idxs], I_base)
        p_tot = p_cu_all + p_fe_all + pmag_all + pbrg + pwind
        k = int(np.argmin(p_tot))
        p_out = t_tgt * wm
        return {
            "rpm": rpm, "T_Nm": t_tgt, "P_kW": float(p_out * 1e-3), "feasible": True,
            "id_A": float(ID_c[idxs[k]]), "iq_A": float(IQ_c[idxs[k]]), "I_pk_A": float(IPK_c[idxs[k]]),
            "V_pk_V": float(vpk[idxs[k]]), "P_cu_W": float(p_cu_all[k]), "P_core_W": float(p_fe_all[k]),
            "P_mag_eddy_est_W": float(pmag_all[k]), "P_brg_wind_est_W": float(pbrg + pwind),
            "eta_pct": float(100.0 * p_out / (p_out + p_tot[k])),
        }

    flat_idx = int(np.nanargmax(eta_map))
    pi_i, pi_j = np.unravel_index(flat_idx, eta_map.shape)
    peak_eta = {
        "eta_pct": float(eta_map[pi_i, pi_j]),
        "rpm": float(rpm_grid[pi_j]),
        "T_Nm": float(tq_grid[pi_i]),
        "P_kW": float(tq_grid[pi_i] * (2 * math.pi * rpm_grid[pi_j] / 60.0) * 1e-3),
    }
    wltp_pts = [_eval_pt(4000.0, t) for t in (80.0, 100.0, 120.0)]
    cont_100kw = _eval_pt(4000.0, 238.7324)
    pk_5280_95 = _solve_speed_envelope(5280.0, V_lim_95)
    pk_5280_100 = _solve_speed_envelope(5280.0, V_lim_100)
    pk_14040_95 = _solve_speed_envelope(14040.0, V_lim_95)

    # 3. ASC Steady-State & Transient Cross-Check against LTspice & 0.6 mm FEM demag!
    asc = lut["asc_06mm_fem_checks"]
    lt_15k = float(sp["ltspice_runs"]["15000rpm"]["id_peak_neg_A"])
    lt_18k = float(sp["ltspice_runs"]["18000rpm"]["id_peak_neg_A"])
    dem_lt = asc["ltspice_peak_150C_demag"]["demag_150C"]
    dem_safe_ss150 = bool(asc["asc_ss_150C"]["demag_150C"]["demag_area_pct_vs_knee90"] < 0.5)
    dem_safe_lt_pk = bool(dem_lt["demag_area_pct_vs_knee90"] < 0.5)
    asc_audit = {
        "I_asc_ss_150C_A": float(asc["asc_ss_150C"]["I_asc_ss_A"]),
        "Ld_secant_150C_uH": float(asc["asc_ss_150C"]["Ld_secant_uH"]),
        "demag_area_pct_ss_150C_vs_knee90": float(asc["asc_ss_150C"]["demag_150C"]["demag_area_pct_vs_knee90"]),
        "I_asc_ss_20C_A": float(asc["asc_ss_20C"]["I_asc_ss_A"]),
        "Ld_secant_20C_uH": float(asc["asc_ss_20C"]["Ld_secant_uH"]),
        "demag_area_pct_ss_20C_vs_knee90": float(asc["asc_ss_20C"]["demag_20C"]["demag_area_pct_vs_knee90"]),
        "ltspice_15k_peak_neg_A": lt_15k,
        "ltspice_18k_peak_neg_A": lt_18k,
        "ltspice_peak_150C_min_Hpar_kAm": float(dem_lt["min_Hpar_kAm"]),
        "ltspice_peak_150C_p01_Hpar_kAm": float(dem_lt["p01_Hpar_kAm"]),
        "ltspice_peak_150C_demag_pct_vs_Hcj": float(dem_lt["demag_area_pct_vs_Hcj"]),
        "ltspice_peak_150C_demag_pct_vs_knee90": float(dem_lt["demag_area_pct_vs_knee90"]),
        "demag_safe_ss_150C": dem_safe_ss150,
        "demag_safe_ltspice_peak_150C": dem_safe_lt_pk,
        "verdict": (
            "ASC DEMAG-SAFE (150 C SS & LTspice -838 A peak both < 0.5% area vs 0.90*Hcj) — MANDATORY for UCG above 10,913 rpm (cold) / 12,594 rpm (hot)"
            if (dem_safe_ss150 and dem_safe_lt_pk)
            else "ASC EXCEEDS 0.5% DEMAG AREA AT LTspice PEAK — CONTROLLED ZERO-CURRENT / CROWBAR / BRAKE-CHOPPER TRANSITION REQUIRED"
        ),
    }

    # Plot 1: Efficiency Contour Map (up to 14,040 rpm)
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(9.4, 5.6), dpi=160)
    levels = [78, 82, 86, 89, 91, 93, 94, 95, 96, 97, 98]
    cf = ax.contourf(rpm_grid, tq_grid, eta_map, levels=levels, cmap="viridis", extend="both")
    cs = ax.contour(rpm_grid, tq_grid, eta_map, levels=[86, 90, 93, 95, 96, 97], colors="white", linewidths=0.85, alpha=0.85)
    ax.clabel(cs, fmt="%d%%", fontsize=7.8, inline=True)
    fig.colorbar(cf, ax=ax, label="System Efficiency η (%)  [Cu + FEM Core + Est. Mag/Brg/Wind]")

    # Envelopes: m=0.95 peak, m=1.00 peak, 100 kW continuous
    r_e = np.array([d["rpm"] for d in env_95])
    t_e95 = np.array([d["T_max_Nm"] for d in env_95])
    t_e100 = np.array([d["T_max_Nm"] for d in env_100])
    t_cont = np.minimum(t_e95, 100e3 / (2 * math.pi * r_e / 60.0))
    ax.plot(r_e, t_e95, "k-", lw=2.3, label=f"Peak Envelope (400 V, m_max=0.95, {V_lim_95:.1f} V pk)")
    ax.plot(r_e, t_e100, "r--", lw=1.6, label=f"Nominal Linear Limit (400 V, m=1.00, {V_lim_100:.1f} V pk)")
    ax.plot(r_e, t_cont, color="#f97316", ls="-.", lw=2.0, label="100 kW Continuous Envelope")
    ax.plot([peak_eta["rpm"]], [peak_eta["T_Nm"]], "*", color="#fde047", ms=14, mec="k", mew=0.8,
            label=f"Peak η = {peak_eta['eta_pct']:.2f}% @ {peak_eta['rpm']:.0f} rpm, {peak_eta['T_Nm']:.0f} Nm")
    ax.plot([4000, 4000, 4000], [80, 100, 120], "wo", ms=5.5, mec="k", mew=0.8, label="WLTP Cruise Ref (4,000 rpm, 80–120 Nm)")
    ax.set_xlim(500, 14040); ax.set_ylim(0, 405)
    ax.set_xlabel("Rotor Speed (rpm) — Certified Envelope up to 14,040 rpm")
    ax.set_ylabel("2-Step Skewed Average Torque (Nm)")
    ax.set_title("v6.1 Motor-Only Efficiency Map η(rpm, T) — Nonlinear v5.2 FEM LUTs (excl. inverter/gearbox/PWM)", fontsize=10.3, weight="bold")
    ax.legend(loc="upper right", fontsize=7.6, framealpha=0.92)
    ax.grid(True, alpha=0.22)
    fig.tight_layout()
    fig.savefig(os.path.join(PLOTS_DIR, "v6p1_efficiency_map.png"), dpi=160)
    plt.close(fig)

    # Plot 2: Id-Iq Plane (Current Circle, Voltage Ellipses, MTPA/FW) + Ld/Lq Saturation
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 5.0), dpi=160)
    th_c = np.linspace(math.pi / 2, math.pi, 180)
    ax1.plot(I_max * np.cos(th_c), I_max * np.sin(th_c), "k-", lw=2.0, label=f"I_max Circle ({I_max:.1f} A pk)")
    # Voltage ellipses at 5,280 / 8,000 / 11,700 / 14,040 rpm (m_max=0.95)
    ID_g, IQ_g = np.meshgrid(id_v, iq_v, indexing="ij")
    PD_g = np.asarray(lut["psi_d_Wb"], float)
    PQ_g = np.asarray(lut["psi_q_Wb"], float)
    for spd, col in [(5280, "#2563eb"), (8000, "#0284c7"), (11700, "#16a34a"), (14040, "#dc2626")]:
        we = p_pairs * 2 * math.pi * spd / 60.0
        Rs = _r_ac(we / (2 * math.pi), R_dc)
        V_g = np.hypot(Rs * ID_g - we * PQ_g, Rs * IQ_g + we * PD_g)
        cs = ax1.contour(ID_g, IQ_g, V_g, levels=[V_lim_95], colors=[col], linewidths=1.5, linestyles="--")
        ax1.plot([], [], color=col, ls="--", lw=1.5, label=f"V_lim ({V_lim_95:.0f} V) @ {spd:,} rpm")
    # Torque contours
    T_g = np.asarray(lut["T_skewed_Nm"], float)
    cst = ax1.contour(ID_g, IQ_g, T_g, levels=[100, 200, 300, 380], colors="#64748b", linewidths=0.7, alpha=0.65)
    ax1.clabel(cst, fmt="%d Nm", fontsize=7.0)
    # MTPA & peak FW trajectories
    ax1.plot(mtpa_id, mtpa_iq, color="#ea580c", lw=2.4, label="MTPA Trajectory (FEM LUT)")
    fw_id = [d["id_A"] for d in env_95 if d["rpm"] >= 4500]
    fw_iq = [d["iq_A"] for d in env_95 if d["rpm"] >= 4500]
    ax1.plot(fw_id, fw_iq, "o-", color="#7c3aed", lw=1.8, ms=4.0, label="FW Peak Envelope (4.5k–14.04k rpm)")
    ax1.set_xlim(-I_max - 30, 20); ax1.set_ylim(-10, I_max + 30); ax1.set_aspect("equal")
    ax1.set_xlabel("I_d (A)"); ax1.set_ylabel("I_q (A)")
    ax1.set_title("Id–Iq Plane: MTPA, FW & Voltage Ellipses (m=0.95)", fontsize=10.2, weight="bold")
    ax1.legend(loc="lower left", fontsize=6.9, framealpha=0.93)
    ax1.grid(True, alpha=0.25)

    # Right subplot: Ld/Lq apparent saturation curves vs |Iq| at Id = 0, -459, -919 A
    ld_a = np.asarray(lut["Ld_app_H"], float) * 1e6
    lq_a = np.asarray(lut["Lq_app_H"], float) * 1e6
    for i_idx, col, ls in [(8, "#2563eb", "-"), (4, "#0f766e", "--"), (0, "#dc2626", ":")]:
        ax2.plot(iq_v, lq_a[i_idx], color=col, ls=ls, lw=2.0, label=f"Lq_app (Id={id_v[i_idx]:.0f} A)")
        ax2.plot(iq_v, ld_a[i_idx], color=col, ls=ls, lw=1.2, alpha=0.7, label=f"Ld_app (Id={id_v[i_idx]:.0f} A)")
    ax2.set_xlabel("I_q (A)"); ax2.set_ylabel("Apparent Inductance (µH)")
    ax2.set_title("Nonlinear Cross-Saturation: Ld_app & Lq_app (150 °C PM)", fontsize=10.2, weight="bold")
    ax2.legend(loc="upper right", fontsize=7.0, ncol=2, framealpha=0.93)
    ax2.grid(True, alpha=0.25)
    fig.suptitle("v6.1 Nonlinear FEM Control Trajectories & Inductance Saturation (v5.2 Core)", fontsize=11.0, weight="bold")
    fig.tight_layout()
    fig.savefig(os.path.join(PLOTS_DIR, "v6p1_mtpa_fw_trajectories.png"), dpi=160)
    plt.close(fig)

    out = {
        "release": "v6.1",
        "V_dc_V": V_dc,
        "m_max_svpwm": m_max,
        "V_lim_m95_V": V_lim_95,
        "V_lim_m100_V": V_lim_100,
        "I_max_A": I_max,
        "loss_model_assumptions": {
            "P_cu": "1.5 * R_dc_150 * (1 + 0.25*(f/352)^2) * (Id^2 + Iq^2)",
            "P_core": "FEM Bertotti scaled per term: hyst*(f/352) + eddy*(f/352)^2 + excess*(f/352)^1.5",
            "P_mag_eddy_est": "300 W @ 5,280 rpm ref, scaled (rpm/5280)^2 * (0.3 + 0.7*(I/I_base)^2) [ESTIMATED]",
            "P_bearing_est": "200 W @ 5,280 rpm ref, scaled (rpm/5280)^1.2 [ESTIMATED]",
            "P_windage_est": "10.435 W @ 5,280 rpm ref, scaled (rpm/5280)^2.8 [ESTIMATED]",
        },
        "peak_efficiency": peak_eta,
        "wltp_cruise_4000rpm": wltp_pts,
        "continuous_100kW_4000rpm": cont_100kw,
        "peak_5280rpm_m95": pk_5280_95,
        "peak_5280rpm_m100": pk_5280_100,
        "peak_14040rpm_m95": pk_14040_95,
        "mtpa_trajectory": {"I_A": mtpa_I, "id_A": mtpa_id, "iq_A": mtpa_iq, "T_Nm": mtpa_T},
        "envelope_m95": env_95,
        "envelope_m100": env_100,
        "asc_fault_audit": asc_audit,
        "runtime_s": float(time.time() - t0),
    }
    json.dump(out, open(os.path.join(CTRL_DIR, "mtpa_fw_results.json"), "w", encoding="utf-8"), indent=2)
    print(f"[v6.1 MTPA/FW DONE in {time.time() - t0:.1f} s]")
    print(f"  Peak eff: {peak_eta['eta_pct']:.2f}% @ {peak_eta['rpm']:.0f} rpm / {peak_eta['T_Nm']:.0f} Nm ({peak_eta['P_kW']:.1f} kW)")
    print(f"  WLTP 4k rpm (80/100/120 Nm): {[round(w['eta_pct'], 2) for w in wltp_pts]}%")
    print(f"  100 kW cont (4k/238.7 Nm): {cont_100kw['eta_pct']:.2f}% | 5280 pk m=0.95: {pk_5280_95['T_max_Nm']:.1f} Nm (m=1.0: {pk_5280_100['T_max_Nm']:.1f} Nm) | 14.04k pk: {pk_14040_95['P_max_kW']:.1f} kW")
    print(f"  ASC Verdict: {asc_audit['verdict']}")


if __name__ == "__main__":
    main()
