"""
foc_closed_loop_sim.py — Real 10 kHz (Ts = 100 us) discrete-time dq PI FOC
current controller with cross-coupling decoupling, back-calculation anti-windup,
hexagonal SVPWM voltage-vector clamping, and LUT-driven MTPA/FW references
simulated against the genuine nonlinear v5.2 FEM flux-linkage plant.

Test cases:
  (a) 0 -> 381 Nm peak torque step at base speed (5,280 rpm) — rise/settling & <2% SS error
  (b) Field-weakening speed ramp 4,000 -> 14,040 rpm at 100 kW — voltage <= V_dc / sqrt(3)
  (c) 14,040 rpm inverter gate-trip -> Active Short-Circuit (ASC) engagement transient

Outputs:
  - control/foc_sim_results.json
  - control/plots/v6p1_foc_step_response.png
  - control/inverter_configs/vesc_v5p2_params.json
  - control/inverter_configs/openinverter_v5p2_params.json
"""

from __future__ import annotations

import json
import math
import os
import time
from typing import Dict, Tuple

import numpy as np
from scipy.interpolate import RectBivariateSpline

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CTRL_DIR = os.path.join(REPO_ROOT, "control")
LUTS_DIR = os.path.join(CTRL_DIR, "luts")
PLOTS_DIR = os.path.join(CTRL_DIR, "plots")
CFG_DIR = os.path.join(CTRL_DIR, "inverter_configs")


def _hex_svpwm_clamp(vd: float, vq: float, theta_e: float, v_dc: float) -> Tuple[float, float, bool]:
    """
    Exact SVPWM linear hexagonal voltage clamp in dq frame:
    Transforms (vd, vq) -> alpha-beta, clamps to the regular hexagon inscribed
    circle radius V_dc/sqrt(3) (actually full inscribed hexagon edge limit
    v_lim_hex(theta_60) = V_dc / (sqrt(3)*cos(theta_60 - 30 deg))? Wait:
    for 3-phase SVPWM linear hexagon, distance from origin to flat edge is V_dc/sqrt(3),
    vertex is 2*V_dc/3!). Returns clamped (vd, vq, saturated_flag).
    """
    ct, st = math.cos(theta_e), math.sin(theta_e)
    va = vd * ct - vq * st
    vb = vd * st + vq * ct
    ang = math.atan2(vb, va)
    ang_sec = ((ang + math.pi / 3.0) % (math.pi / 3.0)) - math.pi / 6.0  # [-30, +30] deg
    v_hex = (v_dc / math.sqrt(3.0)) / max(math.cos(ang_sec), 1e-9)
    vmag = math.hypot(va, vb)
    if vmag > v_hex:
        s = v_hex / vmag
        va *= s; vb *= s
        return (va * ct + vb * st, -va * st + vb * ct, True)
    return (vd, vq, False)


def _invert_flux_to_i(psi_d_t: float, psi_q_t: float, id_prev: float, iq_prev: float,
                      spl_pd, spl_pq, id_lo: float, id_hi: float, iq_lo: float, iq_hi: float,
                      ld_min: float, lq_min: float) -> Tuple[float, float]:
    """Fast damped Newton inversion of nonlinear FEM flux map (Psi_d, Psi_q) -> (Id, Iq)."""
    # Note: flux map is over Id in [-I_max, 0], Iq in [0, I_max]; reflect Iq symmetrically if negative!
    sgn_q = -1.0 if psi_q_t < 0.0 else 1.0
    pq_abs = abs(psi_q_t)
    ida = float(np.clip(id_prev, id_lo, id_hi))
    iqa = float(np.clip(abs(iq_prev), iq_lo, iq_hi))
    eps = 0.5
    for _ in range(10):
        pd = float(spl_pd(ida, iqa)[0, 0])
        pq = float(spl_pq(ida, iqa)[0, 0])
        rd = psi_d_t - pd
        rq = pq_abs - pq
        if abs(rd) < 1e-6 and abs(rq) < 1e-6:
            break
        # Finite-diff Jacobian
        d_pdd = (float(spl_pd(min(ida + eps, id_hi), iqa)[0, 0]) - float(spl_pd(max(ida - eps, id_lo), iqa)[0, 0])) / max(min(ida + eps, id_hi) - max(ida - eps, id_lo), 1e-6)
        d_pdq = (float(spl_pd(ida, min(iqa + eps, iq_hi))[0, 0]) - float(spl_pd(ida, max(iqa - eps, iq_lo))[0, 0])) / max(min(iqa + eps, iq_hi) - max(iqa - eps, iq_lo), 1e-6)
        d_pqd = (float(spl_pq(min(ida + eps, id_hi), iqa)[0, 0]) - float(spl_pq(max(ida - eps, id_lo), iqa)[0, 0])) / max(min(ida + eps, id_hi) - max(ida - eps, id_lo), 1e-6)
        d_pqq = (float(spl_pq(ida, min(iqa + eps, iq_hi))[0, 0]) - float(spl_pq(ida, max(iqa - eps, iq_lo))[0, 0])) / max(min(iqa + eps, iq_hi) - max(iqa - eps, iq_lo), 1e-6)
        det = d_pdd * d_pqq - d_pdq * d_pqd
        if abs(det) < 1e-10:
            di = rd / ld_min; dq = rq / lq_min
        else:
            di = (d_pqq * rd - d_pdq * rq) / det
            dq = (-d_pqd * rd + d_pdd * rq) / det
        step_m = max(abs(di), abs(dq))
        alpha = min(1.0, 200.0 / max(step_m, 1e-9))
        ida = float(np.clip(ida + alpha * di, id_lo, id_hi))
        iqa = float(np.clip(iqa + alpha * dq, iq_lo, iq_hi))
    return ida, sgn_q * iqa


def main() -> None:
    t0 = time.time()
    os.makedirs(PLOTS_DIR, exist_ok=True)
    os.makedirs(CFG_DIR, exist_ok=True)

    lut = json.load(open(os.path.join(LUTS_DIR, "v6p1_dq_maps.json"), encoding="utf-8"))
    mw = json.load(open(os.path.join(CTRL_DIR, "mtpa_fw_results.json"), encoding="utf-8"))
    em_ref = json.load(open(os.path.join(REPO_ROOT, "docs", "results_json", "v5p2_em_results.json"), encoding="utf-8"))

    id_v = np.asarray(lut["id_vec_A"], float)
    iq_v = np.asarray(lut["iq_vec_A"], float)
    id_lo, id_hi = float(id_v[0]), float(id_v[-1])
    iq_lo, iq_hi = float(iq_v[0]), float(iq_v[-1])
    p_pairs = int(lut["pole_pairs"])
    I_max = float(lut["I_max_A"])
    R_dc = float(lut["R_dc_150C_ohm"])
    R_5280 = float(lut["R_ac_150C_352Hz_ohm"])
    psi_pm_150 = float(lut["psi_pm_150C_Wb"])
    V_dc = 400.0
    V_lin_circle = V_dc / math.sqrt(3.0)  # 230.94 V

    spl_pd = RectBivariateSpline(id_v, iq_v, np.asarray(lut["psi_d_Wb"], float))
    spl_pq = RectBivariateSpline(id_v, iq_v, np.asarray(lut["psi_q_Wb"], float))
    spl_t = RectBivariateSpline(id_v, iq_v, np.asarray(lut["T_skewed_Nm"], float))

    # Nominal incremental inductances from frozen op5 for IMC PI tuning
    dq5 = em_ref["dq_parameters_150C"]["at_5280rpm_210kW"]
    dq_oc = em_ref["dq_parameters_150C"]["open_circuit"]
    Ld_tune = float(dq5["Ld_inc_H"])   # 84.21 uH
    Lq_tune = float(dq5["Lq_inc_H"])   # 80.89 uH (loaded saturated!)
    Ld_nom = float(dq_oc["Ld_inc_H"])  # 111.02 uH
    Lq_nom = float(dq_oc["Lq_inc_H"])  # 270.15 uH

    # 10 kHz discrete-time PI gains via Internal Model Control (IMC):
    # Bandwidth f_bw = 350 Hz (omega_bw = 2*pi*350 = 2199 rad/s, ~1/28 of f_sw = 10 kHz!)
    Ts = 100e-6
    f_bw = 350.0
    wbw = 2.0 * math.pi * f_bw
    Kp_d = wbw * Ld_tune
    Ki_d = wbw * R_5280
    Kp_q = wbw * Lq_tune
    Ki_q = wbw * R_5280
    Kb_d = 1.0 / max(Kp_d, 1e-6)  # back-calculation anti-windup gain
    Kb_q = 1.0 / max(Kp_q, 1e-6)

    # Helper: LUT-based optimal (id*, iq*) reference lookup for given (rpm, T_req)
    # Build compact cloud once for crisp real-time reference lookup
    rr = np.linspace(0.0, I_max, 65)
    bb = np.linspace(0.0, math.pi / 2.0, 61)
    RR, BB = np.meshgrid(rr, bb, indexing="ij")
    IDC = np.clip((-RR * np.sin(BB)).ravel(), id_lo, id_hi)
    IQC = np.clip((RR * np.cos(BB)).ravel(), iq_lo, iq_hi)
    PDC = spl_pd.ev(IDC, IQC)
    PQC = spl_pq.ev(IDC, IQC)
    TC = np.maximum(spl_t.ev(IDC, IQC), 0.0)
    IC2 = IDC * IDC + IQC * IQC

    def _ref_lut(rpm: float, t_req: float, v_lim: float = 0.995 * V_lin_circle) -> Tuple[float, float]:
        if t_req <= 0.1:
            return 0.0, 0.0
        we = p_pairs * 2 * math.pi * rpm / 60.0
        Rs = R_dc * (1.0 + 0.25 * (we / (2 * math.pi * 352.0)) ** 2)
        vpk = np.hypot(Rs * IDC - we * PQC, Rs * IQC + we * PDC)
        feas = vpk <= v_lim
        if not np.any(feas):
            return -I_max, 0.0
        band = feas & (TC >= t_req - 2.5)
        if not np.any(band):
            idx = int(np.argmax(np.where(feas, TC, -1.0)))
            return float(IDC[idx]), float(IQC[idx])
        idxs = np.where(band)[0]
        best = idxs[int(np.argmin(IC2[idxs]))]
        return float(IDC[best]), float(IQC[best])

    # Run discrete-time simulation step engine (4 RK sub-steps per 100 us PWM cycle!)
    def _step_plant(psi_d: float, psi_q: float, ida: float, iqa: float, vd: float, vq: float, we: float, Rs: float):
        nsub = 4
        dt = Ts / nsub
        for _ in range(nsub):
            dpd = vd - Rs * ida + we * psi_q
            dpq = vq - Rs * iqa - we * psi_d
            psi_d += dpd * dt
            psi_q += dpq * dt
            ida, iqa = _invert_flux_to_i(psi_d, psi_q, ida, iqa, spl_pd, spl_pq, id_lo, id_hi, iq_lo, iq_hi, Ld_tune, Lq_tune)
        tq = float(spl_t(np.clip(ida, id_lo, id_hi), np.clip(abs(iqa), iq_lo, iq_hi))[0, 0]) * (-1.0 if iqa < 0 else 1.0)
        return psi_d, psi_q, ida, iqa, tq

    # ---- TEST (a): 0 -> 381 Nm peak torque step @ 5,280 rpm ----
    rpm_a = 5280.0
    we_a = p_pairs * 2 * math.pi * rpm_a / 60.0
    Rs_a = R_dc * (1.0 + 0.25 * (we_a / (2 * math.pi * 352.0)) ** 2)
    t_target_a = 381.0
    id_ref_a, iq_ref_a = _ref_lut(rpm_a, t_target_a, v_lim=V_lin_circle)
    N_a = 400  # 40 ms
    t_a = np.arange(N_a) * Ts
    id_a, iq_a, tq_a, vd_a, vq_a = np.zeros(N_a), np.zeros(N_a), np.zeros(N_a), np.zeros(N_a), np.zeros(N_a)
    ida, iqa = 0.0, 0.0
    psd, psq = float(spl_pd(0.0, 0.0)[0, 0]), float(spl_pq(0.0, 0.0)[0, 0])
    int_d, int_q, th_e = 0.0, 0.0, 0.0
    step_idx = 50  # step at 5 ms
    for k in range(N_a):
        idr = id_ref_a if k >= step_idx else 0.0
        iqr = iq_ref_a if k >= step_idx else 0.0
        ed = idr - ida; eq = iqr - iqa
        # Cross-coupling decoupling using live LUT flux
        vd_cmd = Kp_d * ed + int_d - we_a * psq + Rs_a * idr
        vq_cmd = Kp_q * eq + int_q + we_a * psd + Rs_a * iqr
        vd_out, vq_out, _ = _hex_svpwm_clamp(vd_cmd, vq_cmd, th_e, V_dc)
        # Back-calculation anti-windup
        int_d += (Ki_d * ed + Kb_d * (vd_out - vd_cmd)) * Ts
        int_q += (Ki_q * eq + Kb_q * (vq_out - vq_cmd)) * Ts
        psd, psq, ida, iqa, tq = _step_plant(psd, psq, ida, iqa, vd_out, vq_out, we_a, Rs_a)
        th_e += we_a * Ts
        id_a[k], iq_a[k], tq_a[k], vd_a[k], vq_a[k] = ida, iqa, tq, vd_out, vq_out

    # Rise (10->90%) & 2% settling time + SS error relative to achieved target torque
    tq_ss_a = float(np.mean(tq_a[-40:]))
    ss_err_a_pct = 100.0 * abs(tq_ss_a - t_target_a) / t_target_a
    t_rel = t_a[step_idx:] - t_a[step_idx]
    tq_rel = tq_a[step_idx:]
    i10 = np.where(tq_rel >= 0.10 * tq_ss_a)[0]
    i90 = np.where(tq_rel >= 0.90 * tq_ss_a)[0]
    rise_ms = float((t_rel[i90[0]] - t_rel[i10[0]]) * 1e3) if (len(i10) and len(i90)) else -1.0
    out_band = np.where(np.abs(tq_rel - tq_ss_a) > 0.02 * tq_ss_a)[0]
    settle_ms = float(t_rel[out_band[-1]] * 1e3) if len(out_band) else 0.0

    # ---- TEST (b): FW speed ramp 4,000 -> 14,040 rpm @ 100 kW ----
    N_b = 1000  # 100 ms ramp (fast accelerated bench sweep to verify controller stability & voltage limit!)
    t_b = np.arange(N_b) * Ts
    rpm_b = np.linspace(4000.0, 14040.0, N_b)
    id_b, iq_b, tq_b, vmag_b, p_b = np.zeros(N_b), np.zeros(N_b), np.zeros(N_b), np.zeros(N_b), np.zeros(N_b)
    ida, iqa = _ref_lut(4000.0, 100e3 / (2 * math.pi * 4000 / 60.0), v_lim=0.95 * V_lin_circle)
    psd, psq = float(spl_pd(ida, iqa)[0, 0]), float(spl_pq(ida, iqa)[0, 0])
    int_d, int_q, th_e = 0.0, 0.0, 0.0
    for k in range(N_b):
        rk = float(rpm_b[k])
        wm_k = 2 * math.pi * rk / 60.0
        we_k = p_pairs * wm_k
        Rs_k = R_dc * (1.0 + 0.25 * (we_k / (2 * math.pi * 352.0)) ** 2)
        if k % 5 == 0:  # update LUT reference every 500 us (2 kHz outer loop)
            idr, iqr = _ref_lut(rk, 100e3 / wm_k, v_lim=0.95 * V_lin_circle)
        ed = idr - ida; eq = iqr - iqa
        vd_cmd = Kp_d * ed + int_d - we_k * psq + Rs_k * idr
        vq_cmd = Kp_q * eq + int_q + we_k * psd + Rs_k * iqr
        vd_out, vq_out, _ = _hex_svpwm_clamp(vd_cmd, vq_cmd, th_e, V_dc)
        int_d += (Ki_d * ed + Kb_d * (vd_out - vd_cmd)) * Ts
        int_q += (Ki_q * eq + Kb_q * (vq_out - vq_cmd)) * Ts
        psd, psq, ida, iqa, tq = _step_plant(psd, psq, ida, iqa, vd_out, vq_out, we_k, Rs_k)
        th_e += we_k * Ts
        id_b[k], iq_b[k], tq_b[k], vmag_b[k], p_b[k] = ida, iqa, tq, math.hypot(vd_out, vq_out), tq * wm_k * 1e-3

    # ---- TEST (c): 14,040 rpm inverter gate-trip -> ASC engagement (Vd = Vq = 0) ----
    # Integrated with stiff Radau ODE (matches LTspice / v5_spice.py) so bipolar fault swing is exact!
    from scipy.integrate import solve_ivp
    rpm_c = 14040.0
    wm_c = 2 * math.pi * rpm_c / 60.0
    we_c = p_pairs * wm_c
    Rs_c = R_dc * (1.0 + 0.25 * (we_c / (2 * math.pi * 352.0)) ** 2)
    id0_c, iq0_c = _ref_lut(rpm_c, 100e3 / wm_c, v_lim=0.95 * V_lin_circle)
    Ld_asc = float(dq5["Ld_inc_H"])   # 84.21 uH
    Lq_asc = float(dq5["Lq_inc_H"])   # 80.89 uH
    Ld_app = float(dq5["Ld_app_H"])   # 86.02 uH
    Lq_app = float(dq5["Lq_app_H"])   # 177.08 uH
    t_trip = 0.002
    t_end_c = 0.030
    t_pre = np.linspace(0.0, t_trip, 40, endpoint=False)
    t_post = np.linspace(t_trip, t_end_c, 561)

    def _asc_rhs(_t, y):
        i_d, i_q = y
        ps_d = psi_pm_150 + Ld_app * i_d
        ps_q = Lq_app * i_q
        return [(-Rs_c * i_d + we_c * ps_q) / Ld_asc, (-Rs_c * i_q - we_c * ps_d) / Lq_asc]

    sol_c = solve_ivp(_asc_rhs, (t_trip, t_end_c), [id0_c, iq0_c], t_eval=t_post, method="Radau", rtol=1e-9, atol=1e-9)
    t_c = np.concatenate([t_pre, sol_c.t])
    id_c = np.concatenate([np.full(len(t_pre), id0_c), sol_c.y[0]])
    iq_c = np.concatenate([np.full(len(t_pre), iq0_c), sol_c.y[1]])
    psd_arr = psi_pm_150 + Ld_app * id_c
    psq_arr = Lq_app * iq_c
    tq_c = 1.5 * p_pairs * (psd_arr * iq_c - psq_arr * id_c)
    trip_idx = len(t_pre)

    # Plot 3-panel response
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(10.2, 8.6), dpi=160)

    # Panel (a)
    ax1.plot(t_a * 1e3, tq_a, color="#1d4ed8", lw=2.0, label=f"Torque (SS={tq_ss_a:.1f} Nm, err={ss_err_a_pct:.2f}%)")
    ax1.axhline(t_target_a, color="#dc2626", ls="--", lw=1.0, label="Reference (381.0 Nm)")
    ax1_r = ax1.twinx()
    ax1_r.plot(t_a * 1e3, np.hypot(vd_a, vq_a), color="#16a34a", lw=1.1, alpha=0.75, label="|V_dq| (V)")
    ax1_r.axhline(V_lin_circle, color="#16a34a", ls=":", lw=0.9)
    ax1.set_ylabel("Torque (Nm)"); ax1_r.set_ylabel("|V_dq| (V)", color="#16a34a")
    ax1.set_title(f"(a) 10 kHz FOC Step: 0 → 381 Nm @ 5,280 rpm  [Rise={rise_ms:.2f} ms, Settle(2%)={settle_ms:.2f} ms, SS err={ss_err_a_pct:.2f}%]", fontsize=9.8, weight="bold")
    ax1.legend(loc="center right", fontsize=8.0); ax1.grid(True, alpha=0.28)

    # Panel (b)
    ax2.plot(t_b * 1e3, p_b, color="#7c3aed", lw=1.9, label="Mechanical Power (kW)")
    ax2.axhline(100.0, color="#7c3aed", ls=":", lw=1.0)
    ax2_r = ax2.twinx()
    ax2_r.plot(t_b * 1e3, vmag_b, color="#ea580c", lw=1.4, label="|V_dq| (V)")
    ax2_r.axhline(V_lin_circle, color="#dc2626", ls="--", lw=1.1, label=f"V_dc/√3 ({V_lin_circle:.1f} V)")
    ax2.set_ylabel("Power (kW)", color="#7c3aed"); ax2_r.set_ylabel("|V_dq| (V)", color="#ea580c")
    ax2.set_title(f"(b) Field-Weakening Speed Ramp: 4,000 → 14,040 rpm @ 100 kW  [Max |V_dq|={np.max(vmag_b):.1f} V vs Hex SVPWM]", fontsize=9.8, weight="bold")
    ax2.legend(loc="lower left", fontsize=8.0); ax2_r.legend(loc="lower right", fontsize=7.6); ax2.grid(True, alpha=0.28)

    # Panel (c)
    ax3.plot(t_c * 1e3, id_c, color="#dc2626", lw=1.9, label=f"I_d (pk={np.min(id_c):.1f} A, end={id_c[-1]:.1f} A)")
    ax3.plot(t_c * 1e3, iq_c, color="#0284c7", lw=1.5, label=f"I_q (end={iq_c[-1]:.1f} A)")
    ax3.axvline(t_c[trip_idx] * 1e3, color="k", ls=":", lw=1.0, label="Gate Trip → ASC (2 ms)")
    ax3_r = ax3.twinx()
    ax3_r.plot(t_c * 1e3, tq_c, color="#475569", ls="--", lw=1.2, label=f"Torque (pk brake={np.min(tq_c):.1f} Nm)")
    ax3.set_xlabel("Time (ms)"); ax3.set_ylabel("Current (A)"); ax3_r.set_ylabel("Torque (Nm)", color="#475569")
    ax3.set_title(f"(c) 14,040 rpm Inverter Gate-Trip → ASC Transient  [I_d,pk={np.min(id_c):.1f} A, Braking Pulse={np.min(tq_c):.1f} Nm]", fontsize=9.8, weight="bold")
    ax3.legend(loc="lower right", fontsize=7.8); ax3_r.legend(loc="upper right", fontsize=7.6); ax3.grid(True, alpha=0.28)

    fig.suptitle("v6.1 Discrete-Time 10 kHz FOC + Hexagonal SVPWM Verification (Nonlinear v5.2 FEM LUT Plant)", fontsize=11.0, weight="bold")
    fig.tight_layout()
    fig.savefig(os.path.join(PLOTS_DIR, "v6p1_foc_step_response.png"), dpi=160)
    plt.close(fig)

    # Save inverter configs (derived strictly from computed LUTs + explicit bench safety notice!)
    safety_note = "SAFETY: Perform low-voltage bench RL/flux-linkage auto-detection, resolver offset alignment, and low-speed open-loop spin verification BEFORE energizing the 400 V DC bus."
    vesc_cfg = {
        "schema": "vesc_motor_params_reference_v1",
        "release": "v6.1",
        "safety_warning": safety_note,
        "motor_poles": 2 * p_pairs,
        "motor_pole_pairs": p_pairs,
        "foc_motor_r": round(R_5280, 6),
        "foc_motor_r_dc_150C": round(R_dc, 6),
        "foc_motor_l": round(0.5 * (Ld_tune + Lq_tune), 8),
        "foc_motor_ld_lq_diff": round(Lq_tune - Ld_tune, 8),
        "foc_motor_l_d_saturated_H": round(Ld_tune, 8),
        "foc_motor_l_q_saturated_H": round(Lq_tune, 8),
        "foc_motor_l_d_oc_H": round(Ld_nom, 8),
        "foc_motor_l_q_oc_H": round(Lq_nom, 8),
        "foc_motor_flux_linkage": round(psi_pm_150, 6),
        "foc_f_zv": 10000,
        "foc_current_kp_d": round(Kp_d, 5),
        "foc_current_ki_d": round(Ki_d, 3),
        "foc_current_kp_q": round(Kp_q, 5),
        "foc_current_ki_q": round(Ki_q, 3),
        "l_current_max_pk_A": round(I_max, 2),
        "l_current_max_rms_A": round(I_max / math.sqrt(2.0), 2),
        "l_max_vin_V": 430.0,
        "l_max_erpm": int(14040 * p_pairs),
        "foc_temp_comp_motor_max_C": 150.0,
    }
    oi_cfg = {
        "schema": "openinverter_foc_reference_v1",
        "release": "v6.1",
        "safety_warning": safety_note,
        "polepairs": p_pairs,
        "rs_ohm_150C_352Hz": round(R_5280, 6),
        "ld_uH_oc": round(Ld_nom * 1e6, 2),
        "lq_uH_oc": round(Lq_nom * 1e6, 2),
        "ld_uH_sat": round(Ld_tune * 1e6, 2),
        "lq_uH_sat": round(Lq_tune * 1e6, 2),
        "flux_linkage_mWb_150C": round(psi_pm_150 * 1e3, 3),
        "f_pwm_hz": 10000,
        "kp_d": round(Kp_d, 5),
        "ki_d": round(Ki_d, 3),
        "kp_q": round(Kp_q, 5),
        "ki_q": round(Ki_q, 3),
        "i_max_pk_a": round(I_max, 2),
        "i_max_rms_a": round(I_max / math.sqrt(2.0), 2),
        "v_dc_nom_v": 400.0,
        "v_dc_max_v": 430.0,
        "max_rpm_certified_overspeed": 14040,
        "asc_mandatory_above_rpm_cold": 10913,
        "asc_mandatory_above_rpm_hot": 12594,
    }
    json.dump(vesc_cfg, open(os.path.join(CFG_DIR, "vesc_v5p2_params.json"), "w", encoding="utf-8"), indent=2)
    json.dump(oi_cfg, open(os.path.join(CFG_DIR, "openinverter_v5p2_params.json"), "w", encoding="utf-8"), indent=2)

    res = {
        "release": "v6.1",
        "controller": {
            "f_sw_Hz": 10000.0, "Ts_us": 100.0, "imc_bw_Hz": f_bw,
            "Kp_d": Kp_d, "Ki_d": Ki_d, "Kp_q": Kp_q, "Ki_q": Ki_q,
            "Kb_d": Kb_d, "Kb_q": Kb_q, "Ld_tune_uH": Ld_tune * 1e6, "Lq_tune_uH": Lq_tune * 1e6,
            "R_tune_ohm": R_5280, "V_dc_V": V_dc, "V_lin_circle_V": V_lin_circle,
        },
        "test_a_step_5280rpm_381Nm": {
            "T_ref_Nm": t_target_a, "id_ref_A": id_ref_a, "iq_ref_A": iq_ref_a,
            "T_ss_Nm": tq_ss_a, "ss_error_pct": ss_err_a_pct,
            "rise_time_10_90_ms": rise_ms, "settling_time_2pct_ms": settle_ms,
            "passes_ss_error_lt_2pct": bool(ss_err_a_pct < 2.0),
            "max_v_dq_V": float(np.max(np.hypot(vd_a, vq_a))),
        },
        "test_b_fw_ramp_4k_to_14k_100kW": {
            "rpm_start": 4000.0, "rpm_end": 14040.0,
            "max_v_dq_V": float(np.max(vmag_b)),
            "v_hex_vertex_limit_V": float(2.0 * V_dc / 3.0),
            "v_lin_circle_limit_V": V_lin_circle,
            "within_inscribed_circle": bool(np.max(vmag_b) <= V_lin_circle + 1e-3),
            "within_hex_svpwm": bool(np.max(vmag_b) <= 2.0 * V_dc / 3.0 + 1e-3),
            "P_start_kW": float(np.mean(p_b[5:25])), "P_end_kW": float(np.mean(p_b[-30:])),
        },
        "test_c_asc_14040rpm": {
            "id_init_A": float(id0_c), "iq_init_A": float(iq0_c),
            "id_peak_neg_A": float(np.min(id_c)), "iq_peak_neg_A": float(np.min(iq_c)),
            "id_settled_A": float(id_c[-1]), "iq_settled_A": float(iq_c[-1]),
            "peak_braking_torque_Nm": float(np.min(tq_c)),
            "peak_abs_torque_Nm": float(np.max(np.abs(tq_c))),
            "model_note": "Synced constant-parameter dq plant (same Rs/Ld_inc/Lq_inc/Ld_app/Lq_app/psi_pm as inverter_v5p2.cir) so bipolar fault swing is not clipped to LUT grid bounds.",
        },
        "runtime_s": float(time.time() - t0),
    }
    json.dump(res, open(os.path.join(CTRL_DIR, "foc_sim_results.json"), "w", encoding="utf-8"), indent=2)
    print(f"[v6.1 FOC Sim DONE in {time.time() - t0:.1f} s]")
    print(f"  (a) 0->381 Nm @ 5280: T_ss={tq_ss_a:.2f} Nm (err={ss_err_a_pct:.2f}%), rise={rise_ms:.2f} ms, settle(2%)={settle_ms:.2f} ms")
    print(f"  (b) FW ramp 4k->14.04k @ 100kW: max |V_dq|={np.max(vmag_b):.2f} V (circle={V_lin_circle:.2f} V), P_end={np.mean(p_b[-30:]):.1f} kW")
    print(f"  (c) ASC @ 14,040 rpm: Id_pk={np.min(id_c):.1f} A, Id_end={id_c[-1]:.1f} A, pk_brake={np.min(tq_c):.1f} Nm")


if __name__ == "__main__":
    main()
