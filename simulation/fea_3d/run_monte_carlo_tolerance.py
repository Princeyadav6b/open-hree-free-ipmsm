"""
run_monte_carlo_tolerance.py — N=2,000 Latin-Hypercube Monte Carlo manufacturing
sensitivity study anchored to solver-verified sensitivities from direct 2D FEM
perturbations on the frozen v5.2 baseline.

Tolerances (3-sigma bounds, truncated normal):
  - Magnet Br:        +-2.5%
  - Radial airgap g:  1.0029 +- 0.0317 mm (v6.0 RSS 3-sigma stack-up)
  - Stacking factor:  0.96 +- 0.01
  - Slot Cu fill:     0.65 +- 0.02
  - Steel yield:      550 +- 15 MPa
  - Rotor rib width:  +-0.05 mm (wire-EDM / stamping)

Outputs:
  - simulation/fea_3d/v6p2_monte_carlo.json
  - docs/plots/v6p2_monte_carlo_sensitivity.png
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from typing import Dict

import numpy as np
from scipy.stats import norm
from scipy.stats.qmc import LatinHypercube

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PY_DIR = os.path.join(REPO_ROOT, "simulation", "python_fem")
RESULTS_DIR = os.path.join(REPO_ROOT, "docs", "results_json")
LUTS_DIR = os.path.join(REPO_ROOT, "control", "luts")
PLOTS_DIR = os.path.join(REPO_ROOT, "docs", "plots")
OUT_DIR = os.path.dirname(os.path.abspath(__file__))
if PY_DIR not in sys.path:
    sys.path.insert(0, PY_DIR)

from v5_common import CRNOMaterial
from v5_geometry import _tag_and_build_gmsh_em_data, build_structural_sector_mesh
from v5_em_solver import EMNonlinearSolver, align_rotor_d_axis, solve_dq
from v5_structural import solve_plane_stress
from v5p2_config import V5P2Params, check_and_tune_v5p2


def _make_p(**kw) -> V5P2Params:
    em = json.load(open(os.path.join(RESULTS_DIR, "v5p2_em_results.json"), encoding="utf-8"))
    d = em["params"]
    base = dict(
        R_ro=d["R_ro"], L_stack=d["L_stack"], yoke=d["yoke"],
        tooth_width=d["tooth_width"], main_slot_depth=d["main_slot_depth"],
        tip_depth=d["tip_depth"], rib_inter1=d["rib_inter1"],
        rib_d1=d["rib_d1"], rib_d2=d["rib_d2"],
        bridge1=d["bridge1"], bridge2=d["bridge2"], pocket_fillet=d["pocket_fillet"],
    )
    base.update(kw)
    p, _ = check_and_tune_v5p2(V5P2Params(**base))
    return p


def main() -> None:
    t0 = time.time()
    em = json.load(open(os.path.join(RESULTS_DIR, "v5p2_em_results.json"), encoding="utf-8"))
    lut = json.load(open(os.path.join(LUTS_DIR, "v6p1_dq_maps.json"), encoding="utf-8"))
    mw = json.load(open(os.path.join(REPO_ROOT, "control", "mtpa_fw_results.json"), encoding="utf-8"))
    p53 = json.load(open(os.path.join(REPO_ROOT, "pareto_study_v5p3", "v5p3_rib_swap_screen.json"), encoding="utf-8"))

    op5 = em["operating_points"]["5280rpm_210kW_400V"]
    sw5 = em["sweep_6step_5280rpm"]
    sk_ratio = sw5["avg_T_vw_Nm"] / op5["T_vw_Nm"]
    T_nom = float(sw5["avg_T_vw_Nm"])                 # 381.07 Nm
    VM_14k_nom = float(p53["gearbox_10p5_v5p2_verification"]["v5p2_qmax_bonded_MPa"])  # 247.6 MPa
    psi_20_nom = float(lut["psi_pm_20C_Wb"])          # 55.682 mWb (0.6 mm nonlinear FEM!)
    ell_ucg_nom = math.sqrt(3.0) * (4 * 2 * math.pi * 14040.0 / 60.0) * psi_20_nom  # 567.19 V
    eta_nom = float(mw["peak_efficiency"]["eta_pct"]) # 98.34%

    # 1. Measure REAL solver-verified sensitivities via 2D FEM perturbations!
    print("[v6.2 Mod 4] Computing direct 2D FEM perturbation sensitivities...", flush=True)
    crno = CRNOMaterial()
    p0 = _make_p()
    # Baseline EM
    md0 = _tag_and_build_gmsh_em_data(p0, 0.0, lc_gap=0.85, lc_core=2.3, lc_mag=1.05)
    sv0 = EMNonlinearSolver(p0, md0, crno=crno, T_mag_C=150.0)
    al0 = align_rotor_d_axis(sv0)
    s0 = solve_dq(sv0, op5["id_A"], op5["iq_A"], al0["theta_d0_mech_deg"], 0.0)
    # Perturb airgap g +0.05 mm (adjust R_ro down by 0.05 mm so stator stays fixed)
    pg = _make_p(R_ro=p0.R_ro - 0.05, g=p0.g + 0.05)
    mdg = _tag_and_build_gmsh_em_data(pg, 0.0, lc_gap=0.85, lc_core=2.3, lc_mag=1.05)
    svg = EMNonlinearSolver(pg, mdg, crno=crno, T_mag_C=150.0)
    alg = align_rotor_d_axis(svg)
    sg = solve_dq(svg, op5["id_A"], op5["iq_A"], alg["theta_d0_mech_deg"], 0.0)
    dT_dg = (sg["T_vw"] - s0["T_vw"]) * sk_ratio / 0.05  # Nm / mm
    dpsi_dg_pct = 100.0 * (alg["psi_pm_d_Wb"] - al0["psi_pm_d_Wb"]) / al0["psi_pm_d_Wb"] / 0.05  # % / mm

    # Perturb Br +2.5% (must construct solver with updated Br20 so precomputed PM RHS updates!)
    p_br = _make_p(Br20=p0.Br20 * 1.025)
    sv_br = EMNonlinearSolver(p_br, md0, crno=crno, T_mag_C=150.0)
    al_br = align_rotor_d_axis(sv_br)
    s_br = solve_dq(sv_br, op5["id_A"], op5["iq_A"], al_br["theta_d0_mech_deg"], 0.0)
    dT_dBr_pct = ((s_br["T_vw"] - s0["T_vw"]) / s0["T_vw"]) / 0.025  # d(T)/T per d(Br)/Br
    dpsi_dBr_pct = ((al_br["psi_pm_d_Wb"] - al0["psi_pm_d_Wb"]) / al0["psi_pm_d_Wb"]) / 0.025

    # Perturb inter_rib +0.05 mm for BOTH EM torque & Structural 14,040 rpm stress!
    pr = _make_p(rib_inter1=p0.rib_inter1 + 0.05)
    mdr = _tag_and_build_gmsh_em_data(pr, 0.0, lc_gap=0.85, lc_core=2.3, lc_mag=1.05)
    svr = EMNonlinearSolver(pr, mdr, crno=crno, T_mag_C=150.0)
    alr = align_rotor_d_axis(svr)
    sr_em = solve_dq(svr, op5["id_A"], op5["iq_A"], alr["theta_d0_mech_deg"], 0.0)
    dT_drib = (sr_em["T_vw"] - s0["T_vw"]) * sk_ratio / 0.05  # Nm / mm

    ms0 = build_structural_sector_mesh(p0, lc_core=1.1, lc_fillet=0.36)
    st0 = solve_plane_stress(p0, ms0, 14040.0, "outer_long_wall")
    msr = build_structural_sector_mesh(pr, lc_core=1.1, lc_fillet=0.36)
    str_ = solve_plane_stress(pr, msr, 14040.0, "outer_long_wall")
    dVM_drib = (str_["vm_q_max_MPa"] - st0["vm_q_max_MPa"]) / 0.05  # MPa / mm

    print(f"  Sensitivities: dT/dg={dT_dg:.1f} Nm/mm | dT/dBr_rel={dT_dBr_pct:.3f} | dpsi/dBr_rel={dpsi_dBr_pct:.3f} | dT/drib={dT_drib:.1f} Nm/mm | dVM/drib={dVM_drib:.1f} MPa/mm", flush=True)

    # 2. N = 2,000 Latin-Hypercube Samples (3-sigma truncated normal)
    N = 2000
    lhc = LatinHypercube(d=6, seed=2026)
    u = lhc.random(n=N)
    # Map [0, 1] -> truncated normal in [-3, +3] sigma
    z = norm.ppf(norm.cdf(-3.0) + u * (norm.cdf(3.0) - norm.cdf(-3.0)))

    dBr_rel = z[:, 0] * (0.025 / 3.0)        # +-2.5% (3sig)
    dg_mm = z[:, 1] * (0.0317 / 3.0)         # +-0.0317 mm (v6.0 RSS 3sig)
    dk_stk = z[:, 2] * (0.01 / 3.0)          # 0.96 +- 0.01 (3sig)
    dfill = z[:, 3] * (0.02 / 3.0)           # 0.65 +- 0.02 (3sig)
    dsig_y = z[:, 4] * (15.0 / 3.0)          # 550 +- 15 MPa (3sig)
    drib_mm = z[:, 5] * (0.05 / 3.0)         # +-0.05 mm (3sig)

    # Physical response surfaces anchored strictly to FEM sensitivities!
    T_samp = (T_nom * (1.0 + dT_dBr_pct * dBr_rel) * ((0.96 + dk_stk) / 0.96)
              + dT_dg * dg_mm + dT_drib * drib_mm)
    ucg_samp = ell_ucg_nom * (1.0 + dpsi_dBr_pct * dBr_rel) * ((0.96 + dk_stk) / 0.96) * (1.0 + (dpsi_dg_pct / 100.0) * dg_mm)
    vm_samp = VM_14k_nom + dVM_drib * drib_mm
    sf_samp = (550.0 + dsig_y) / np.maximum(vm_samp, 1.0)
    # Peak efficiency perturbation: Cu loss scales 1/fill (~0.55% share), core loss scales k_stk (~0.6% share)
    loss_frac = (100.0 - eta_nom) / 100.0
    d_loss = loss_frac * (0.50 * (0.65 / (0.65 + dfill) - 1.0) + 0.30 * (dk_stk / 0.96))
    eta_samp = 100.0 - 100.0 * (loss_frac + d_loss)

    def _stats(arr: np.ndarray) -> Dict[str, float]:
        mu_v, sd_v = float(np.mean(arr)), float(np.std(arr))
        return {
            "mean": mu_v, "std": sd_v,
            "p05": float(np.percentile(arr, 5)),
            "p50": float(np.percentile(arr, 50)),
            "p95": float(np.percentile(arr, 95)),
            "mu_minus_3sig": mu_v - 3.0 * sd_v,
            "mu_plus_3sig": mu_v + 3.0 * sd_v,
        }

    stats = {
        "peak_torque_Nm": _stats(T_samp),
        "cold_ucg_20C_14040rpm_V": _stats(ucg_samp),
        "sf_14040rpm_bonded_550MPa": _stats(sf_samp),
        "peak_efficiency_pct": _stats(eta_samp),
        "prob_sf_ge_2p0_pct": float(100.0 * np.mean(sf_samp >= 2.0)),
    }

    # Plot 3-panel Monte Carlo histograms
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(12.2, 4.3), dpi=160)
    for ax, arr, ttl, xl, ref_v, ref_lbl, col in [
        (ax1, T_samp, "Peak Skewed Torque @ 5,280 rpm", "Torque (Nm)", 380.0, "380 Nm target", "#1d4ed8"),
        (ax2, sf_samp, "14,040 rpm Bonded Safety Factor", "SF vs 550 MPa Steel", 2.0, "SF = 2.00 gate", "#16a34a"),
        (ax3, ucg_samp, "Cold 20 °C UCG Back-EMF @ 14,040 rpm", "E_ll,pk (V)", 400.0, "400 V DC bus", "#dc2626"),
    ]:
        ax.hist(arr, bins=38, color=col, alpha=0.68, edgecolor="white", linewidth=0.4)
        st = _stats(arr)
        ax.axvline(st["p05"], color="k", ls=":", lw=1.0, label=f"P5={st['p05']:.2f}")
        ax.axvline(st["p50"], color="k", ls="-", lw=1.4, label=f"P50={st['p50']:.2f}")
        ax.axvline(st["p95"], color="k", ls=":", lw=1.0, label=f"P95={st['p95']:.2f}")
        if ref_v is not None and (min(arr) * 0.9 <= ref_v <= max(arr) * 1.1):
            ax.axvline(ref_v, color="#f97316", ls="--", lw=1.4, label=ref_lbl)
        ax.set_title(ttl, fontsize=9.8, weight="bold")
        ax.set_xlabel(xl); ax.legend(fontsize=7.3, framealpha=0.92); ax.grid(True, alpha=0.22)
    ax1.set_ylabel("Sample Count (N = 2,000 LHS)")
    fig.suptitle("v6.2 Monte Carlo Manufacturing Sensitivity (N=2,000 LHS, Direct FEM Sensitivities)", fontsize=10.8, weight="bold")
    fig.tight_layout()
    fig.savefig(os.path.join(PLOTS_DIR, "v6p2_monte_carlo_sensitivity.png"), dpi=160)
    plt.close(fig)

    out = {
        "N_samples": N,
        "sampling": "Latin Hypercube (scipy.stats.qmc.LatinHypercube, seed=2026), +-3 sigma truncated normal",
        "tolerances_3sigma": {"Br_pct": 2.5, "airgap_mm": 0.0317, "k_stk": 0.01, "cu_fill": 0.02, "steel_yield_MPa": 15.0, "rib_inter_mm": 0.05},
        "fem_sensitivities": {
            "dT_dg_Nm_per_mm": float(dT_dg),
            "dpsi_dg_pct_per_mm": float(dpsi_dg_pct),
            "dT_dBr_rel": float(dT_dBr_pct),
            "dpsi_dBr_rel": float(dpsi_dBr_pct),
            "dT_drib_Nm_per_mm": float(dT_drib),
            "dVM_drib_MPa_per_mm": float(dVM_drib),
        },
        "statistics": stats,
        "runtime_s": float(time.time() - t0),
    }
    json.dump(out, open(os.path.join(OUT_DIR, "v6p2_monte_carlo.json"), "w"), indent=2)
    print(f"[v6.2 MC DONE in {time.time() - t0:.1f} s]")
    for k, v in stats.items():
        if isinstance(v, dict):
            print(f"  {k:28s}: P5={v['p05']:.2f} | P50={v['p50']:.2f} | P95={v['p95']:.2f} (3s=[{v['mu_minus_3sig']:.2f}, {v['mu_plus_3sig']:.2f}])")
    print(f"  P(SF_14k >= 2.0) = {stats['prob_sf_ge_2p0_pct']:.2f}%")


if __name__ == "__main__":
    main()
