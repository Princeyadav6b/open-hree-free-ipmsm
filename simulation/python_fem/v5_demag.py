"""
v5_demag.py — Module 2: 150 °C Demagnetization Suite (1.0 mm & 0.6 mm meshes).
  - Loaded 5,280 rpm / 210 kW point at 150 °C
  - Steady-state 3-phase ASC roots at 15,000 rpm & 18,000 rpm via scaled Newton
    driver (voltage residual < 1e-5 V)
  - Transient-fault check: id_transient = 1.6 * id_ss_15k, iq = 0
  - Reports demagnetized magnet area fraction (%) and p01/min margins vs BOTH
    -Hcj(150 C) and -0.90 * Hcj(150 C).
"""

from __future__ import annotations

import json
import math
import os
import time
from typing import Dict, Tuple

import numpy as np

from v5_common import V5Params, CRNOMaterial, compute_resistance
from v5_geometry import check_and_tune_geometry, _tag_and_build_gmsh_em_data
from v5_em_solver import EMNonlinearSolver, solve_dq, eval_voltage, align_rotor_d_axis


def solve_asc_root(
    solver: EMNonlinearSolver,
    theta_d0_mech_deg: float,
    rpm: float,
    slot_area_mm2: float,
    T_w_C: float = 150.0,
    init_dq: Tuple[float, float] = (-600.0, -30.0),
    tol_V: float = 1e-5,
    max_iter: int = 25,
) -> Dict:
    """
    Solve steady-state 3-phase Active Short Circuit (v_d = 0, v_q = 0) at 150 C PM
    using a scaled 2D Newton-Raphson driver on the nonlinear FEM solver.
    """
    p = solver.p
    f_e = p.p * rpm / 60.0
    res_info = compute_resistance(p, slot_area_mm2, T_w_C=T_w_C, freq_Hz=f_e)
    R_s = res_info["R_ac_ohm"]
    I_scale = 500.0
    dI_fd = 2.0  # A central FD step for 2x2 Jacobian

    x = np.array([init_dq[0] / I_scale, init_dq[1] / I_scale], dtype=float)

    def _residual(x_vec: np.ndarray):
        id_A = float(x_vec[0] * I_scale)
        iq_A = float(x_vec[1] * I_scale)
        sol = solve_dq(solver, id_A, iq_A, theta_d0_mech_deg, 0.0)
        v = eval_voltage(sol, rpm, p, R_s)
        return np.array([v["v_d_V"], v["v_q_V"]], dtype=float), sol, v

    r, sol, v = _residual(x)
    res_V = float(np.linalg.norm(r))
    iters = 0

    for it in range(1, max_iter + 1):
        if res_V < tol_V:
            break
        # Scaled 2x2 Jacobian via central finite difference
        J = np.zeros((2, 2), dtype=float)
        h = dI_fd / I_scale
        for col in range(2):
            xp = x.copy(); xp[col] += h
            xm = x.copy(); xm[col] -= h
            rp, _, _ = _residual(xp)
            rm, _, _ = _residual(xm)
            J[:, col] = (rp - rm) / (2.0 * h)
        dx = -np.linalg.solve(J, r)
        # Backtracking line search on ||r||^2
        alpha = 1.0
        accepted = False
        for _ in range(12):
            xt = x + alpha * dx
            rt, sol_t, vt = _residual(xt)
            rn = float(np.linalg.norm(rt))
            if rn < res_V:
                x, r, sol, v, res_V = xt, rt, sol_t, vt, rn
                accepted = True
                break
            alpha *= 0.5
        if not accepted:
            x, r, sol, v = xt, rt, sol_t, vt
            res_V = float(np.linalg.norm(r))
        iters = it

    id_ss = float(x[0] * I_scale)
    iq_ss = float(x[1] * I_scale)
    demag = solver.compute_demag_metrics(sol)
    return {
        "rpm": float(rpm),
        "f_e_Hz": float(f_e),
        "R_s_ohm": float(R_s),
        "id_ss_A": id_ss,
        "iq_ss_A": iq_ss,
        "I_ss_pk_A": float(math.hypot(id_ss, iq_ss)),
        "v_d_res_V": float(r[0]),
        "v_q_res_V": float(r[1]),
        "voltage_residual_V": res_V,
        "passes_1e5V_gate": bool(res_V < 1e-5),
        "newton_iters": int(iters),
        "T_vw_Nm": float(sol["T_vw"]),
        "T_dq_Nm": float(sol["T_dq"]),
        "psi_d_Wb": float(sol["psi_d_Wb"]),
        "psi_q_Wb": float(sol["psi_q_Wb"]),
        "demag_150C": demag,
    }


def _run_suite_on_mesh(
    p: V5Params,
    mesh_label: str,
    lc_gap: float,
    lc_core: float,
    lc_mag: float,
    op_5280: Dict,
    slot_area_mm2: float,
    theta_d0_ref: float,
    crno: CRNOMaterial,
) -> Dict:
    print(f"[Module 2] Mesh {mesh_label} (lc_gap={lc_gap}, lc_core={lc_core}, lc_mag={lc_mag})...")
    md = _tag_and_build_gmsh_em_data(p, rotor_angle_mech_deg=0.0, lc_gap=lc_gap, lc_core=lc_core, lc_mag=lc_mag)
    sv = EMNonlinearSolver(p, md, crno=crno, T_mag_C=150.0)
    align = align_rotor_d_axis(sv)
    th_d0 = align["theta_d0_mech_deg"]

    # 1. Loaded 5,280 rpm / 210 kW point at 150 C
    sol_load = solve_dq(sv, op_5280["id_A"], op_5280["iq_A"], th_d0, 0.0)
    demag_load = sv.compute_demag_metrics(sol_load)

    # 2. Steady-state 3-phase ASC @ 15,000 rpm
    # Estimate initial guess from psi_pm_d / Ld
    sol_guess = solve_dq(sv, -400.0, 0.0, th_d0, 0.0)
    Ld_est = max((align["psi_pm_d_Wb"] - sol_guess["psi_d_Wb"]) / 400.0, 5e-5)
    id_init = -align["psi_pm_d_Wb"] / Ld_est
    asc_15k = solve_asc_root(sv, th_d0, 15000.0, slot_area_mm2, T_w_C=150.0, init_dq=(id_init, -20.0))
    print(f"  ASC 15k: id={asc_15k['id_ss_A']:.2f} A, iq={asc_15k['iq_ss_A']:.2f} A, res={asc_15k['voltage_residual_V']:.2e} V, demag90={asc_15k['demag_150C']['demag_area_pct_vs_knee90']:.3f}%, minH={asc_15k['demag_150C']['min_Hpar_kAm']:.1f} kA/m")

    # 3. Steady-state 3-phase ASC @ 18,000 rpm
    asc_18k = solve_asc_root(sv, th_d0, 18000.0, slot_area_mm2, T_w_C=150.0, init_dq=(asc_15k["id_ss_A"], asc_15k["iq_ss_A"] * 0.85))
    print(f"  ASC 18k: id={asc_18k['id_ss_A']:.2f} A, iq={asc_18k['iq_ss_A']:.2f} A, res={asc_18k['voltage_residual_V']:.2e} V, demag90={asc_18k['demag_150C']['demag_area_pct_vs_knee90']:.3f}%, minH={asc_18k['demag_150C']['min_Hpar_kAm']:.1f} kA/m")

    # 4. Transient fault: id_transient = 1.6 * id_ss_15k, iq = 0 (strictly from solved 15k ASC root!)
    id_tr = 1.6 * asc_15k["id_ss_A"]
    sol_tr = solve_dq(sv, id_tr, 0.0, th_d0, 0.0)
    demag_tr = sv.compute_demag_metrics(sol_tr)
    print(f"  Transient (1.6*id_ss_15k = {id_tr:.2f} A): demag100={demag_tr['demag_area_pct_vs_Hcj']:.3f}%, demag90={demag_tr['demag_area_pct_vs_knee90']:.3f}%, p01H={demag_tr['p01_Hpar_kAm']:.1f} kA/m, minH={demag_tr['min_Hpar_kAm']:.1f} kA/m")

    return {
        "mesh_label": mesh_label,
        "lc_gap": float(lc_gap),
        "lc_core": float(lc_core),
        "lc_mag": float(lc_mag),
        "n_tris": md["n_tris"],
        "n_nodes_p2": md["n_nodes_p2"],
        "theta_d0_mech_deg": float(th_d0),
        "loaded_5280rpm_210kW": {
            "id_A": float(op_5280["id_A"]),
            "iq_A": float(op_5280["iq_A"]),
            "demag_150C": demag_load,
        },
        "asc_15000rpm": asc_15k,
        "asc_18000rpm": asc_18k,
        "transient_fault_1p6x_id_ss_15k": {
            "id_transient_A": float(id_tr),
            "iq_transient_A": 0.0,
            "multiplier_on_id_ss_15k": 1.6,
            "newton_res_rel": float(sol_tr["res_rel"]),
            "demag_150C": demag_tr,
        },
    }


def run_module2(out_dir: str = ".") -> Dict:
    t0 = time.time()
    with open(os.path.join(out_dir, "v5_em_results.json"), "r", encoding="utf-8") as f:
        em_res = json.load(f)

    # Reconstruct winning V5Params from saved EM results
    pd_raw = em_res["params"]
    valid_keys = set(V5Params.__dataclass_fields__.keys())
    p = V5Params(**{k: v for k, v in pd_raw.items() if k in valid_keys})
    slot_area_mm2 = em_res["geometry_report"]["slot_main_area_mm2"]
    op_5280 = em_res["operating_points"]["5280rpm_210kW_400V"]
    th_d0 = em_res["d_axis_alignment"]["theta_d0_mech_deg"]
    crno = CRNOMaterial()

    res_1mm = _run_suite_on_mesh(p, "1.0mm", 1.0, 2.4, 1.1, op_5280, slot_area_mm2, th_d0, crno)
    res_06mm = _run_suite_on_mesh(p, "0.6mm", 0.6, 1.7, 0.8, op_5280, slot_area_mm2, th_d0, crno)

    # Gate checks on 0.6 mm converged mesh
    tr_06 = res_06mm["transient_fault_1p6x_id_ss_15k"]["demag_150C"]
    ld_06 = res_06mm["loaded_5280rpm_210kW"]["demag_150C"]
    a15_06 = res_06mm["asc_15000rpm"]["demag_150C"]
    a18_06 = res_06mm["asc_18000rpm"]["demag_150C"]

    out = {
        "T_mag_C": 150.0,
        "Hcj_150C_kAm": float(p.Hcj(150.0) / 1e3),
        "Hcj_knee_90_150C_kAm": float(p.Hcj_knee(150.0, 0.90) / 1e3),
        "mesh_1mm": res_1mm,
        "mesh_06mm": res_06mm,
        "gates": {
            "asc_15k_res_lt_1e5V": bool(res_06mm["asc_15000rpm"]["passes_1e5V_gate"]),
            "asc_18k_res_lt_1e5V": bool(res_06mm["asc_18000rpm"]["passes_1e5V_gate"]),
            "loaded_demag_vs_Hcj_lt_0p5pct": bool(ld_06["demag_area_pct_vs_Hcj"] < 0.5),
            "loaded_demag_vs_knee90_lt_0p5pct": bool(ld_06["demag_area_pct_vs_knee90"] < 0.5),
            "asc_15k_demag_vs_Hcj_lt_0p5pct": bool(a15_06["demag_area_pct_vs_Hcj"] < 0.5),
            "asc_18k_demag_vs_Hcj_lt_0p5pct": bool(a18_06["demag_area_pct_vs_Hcj"] < 0.5),
            "transient_demag_vs_Hcj_lt_0p5pct": bool(tr_06["demag_area_pct_vs_Hcj"] < 0.5),
            "transient_demag_vs_knee90_lt_0p5pct": bool(tr_06["demag_area_pct_vs_knee90"] < 0.5),
        },
        "runtime_s": float(time.time() - t0),
    }
    with open(os.path.join(out_dir, "v5_demag_results.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    return out


if __name__ == "__main__":
    r = run_module2(".")
    print(f"[Module 2] DONE in {r['runtime_s']:.1f} s -> v5_demag_results.json")
    print("Gates:", r["gates"])
