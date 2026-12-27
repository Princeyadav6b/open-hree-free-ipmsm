"""
v5p3_screen.py — Targeted v5.3 Rib-Redistribution Pre-Screen (R1–R4).
Leaves v5, v5p1, and v5p2 completely untouched.

Locked baseline (identical to v5.2 y129_tw58_s240_L210):
  D_so=232.8, D_si=154.0, D_ro=152.0, g=1.00, L_stack=210.0,
  yoke=12.9, tooth=5.8, main_slot_depth=24.0, tip=2.5 mm, zero hub holes,
  N_coil=3, paths=4, I_pk<=919.24 A, J_pk<=15.0 A/mm^2, 2-step 3.75 deg skew.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from typing import Dict, List

import numpy as np

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PY_DIR = os.path.join(REPO_ROOT, "simulation", "python_fem")
RESULTS_DIR = os.path.join(REPO_ROOT, "docs", "results_json")
V5P3_DIR = os.path.dirname(os.path.abspath(__file__))
for d in (PY_DIR, V5P3_DIR):
    if d not in sys.path:
        sys.path.insert(0, d)

from v5_common import CRNOMaterial, compute_mass_breakdown, compute_resistance
from v5_geometry import _tag_and_build_gmsh_em_data, build_structural_sector_mesh
from v5_em_solver import (
    EMNonlinearSolver,
    align_rotor_d_axis,
    solve_dq,
    eval_voltage,
    _build_dq_flux_map,
    _opt_from_flux_map,
)
from v5_structural import solve_plane_stress
from v5p2_config import V5P2Params, check_and_tune_v5p2


BASE_KW = dict(
    R_ro=76.0,
    L_stack=210.0,
    yoke=12.9,
    tooth_width=5.8,
    main_slot_depth=24.0,
    tip_depth=2.5,
)

CANDIDATES = [
    ("R1_b12_ri20_d20_d18", dict(bridge1=1.2, bridge2=1.2, rib_inter1=2.0, rib_d1=2.0, rib_d2=1.8)),
    ("R2_b12_ri22_d20_d16", dict(bridge1=1.2, bridge2=1.2, rib_inter1=2.2, rib_d1=2.0, rib_d2=1.6)),
    ("R3_b13_ri20_d22_d18", dict(bridge1=1.3, bridge2=1.3, rib_inter1=2.0, rib_d1=2.2, rib_d2=1.8)),
    ("R4_b12_ri18_d20_d16", dict(bridge1=1.2, bridge2=1.2, rib_inter1=1.8, rib_d1=2.0, rib_d2=1.6)),
]


def _pick_best_fillet(cand_kw: Dict) -> Dict:
    """Sweep pocket_fillet in {2.0, 2.2, 2.4} mm (0.6 mm bonded structural @ 18k rpm) to pick lowest stress."""
    best = None
    all_rf = []
    for rf in (2.0, 2.2, 2.4):
        p = V5P2Params(**BASE_KW, **cand_kw, pocket_fillet=rf)
        p, rep = check_and_tune_v5p2(p)
        if not rep["all_gates_pass"]:
            all_rf.append({"rf": rf, "gates_ok": False, "il": rep["inter_layer_iron_mm"], "q": rep["q_axis_ligament_mm"]})
            continue
        ms = build_structural_sector_mesh(p, lc_core=1.05, lc_fillet=0.33)
        sr_b = solve_plane_stress(p, ms, 18000.0, "outer_long_wall")
        all_rf.append({
            "rf": rf, "gates_ok": True,
            "l1_inter_relief_mm": p.l1_inter_relief,
            "r_outer_l2_tip_mm": p.r_outer_l2_tip,
            "vm_bonded_MPa": float(sr_b["vm_q_max_MPa"]),
            "outer_bridge_VM_MPa": float(sr_b["reg_outer_bridge_max_MPa"]),
            "peak_xy_mm": sr_b["peak_xy_mm"],
            "peak_r_mm": float(sr_b["peak_r_mm"]),
        })
        if best is None or sr_b["vm_q_max_MPa"] < best["sr_b"]["vm_q_max_MPa"]:
            sr_s = solve_plane_stress(p, ms, 18000.0, "split_normal_end")
            best = {"rf": rf, "p": p, "rep": rep, "sr_b": sr_b, "sr_s": sr_s}
    return {"best": best, "fillet_sweep": all_rf}


def _skewed_6step(p: V5P2Params, id_A: float, iq_A: float, th_d0: float, crno: CRNOMaterial) -> Dict:
    angs = [0.0, 1.25, 2.5, 3.75, 5.0, 6.25]
    tv, tm, td = [], [], []
    bt, by = [], []
    for ang in angs:
        md = _tag_and_build_gmsh_em_data(p, ang, lc_gap=0.65, lc_core=2.0, lc_mag=0.95)
        sv = EMNonlinearSolver(p, md, crno=crno, T_mag_C=150.0)
        s = solve_dq(sv, id_A, iq_A, th_d0, ang)
        tv.append(s["T_vw"]); tm.append(s["T_maxwell"]); td.append(s["T_dq"])
        bt.append(s["B_tooth"]["mean"]); by.append(s["B_yoke"]["mean"])
    tv, tm, td = np.array(tv), np.array(tm), np.array(td)
    tv_sk = 0.5 * (tv + np.roll(tv, 3))
    tm_sk = 0.5 * (tm + np.roll(tm, 3))
    td_sk = 0.5 * (td + np.roll(td, 3))
    av, am, ad = float(np.mean(tv_sk)), float(np.mean(tm_sk)), float(np.mean(td_sk))
    ref = max(abs(av), 1e-6)
    max_diff = max(100.0 * abs(av - am) / ref, 100.0 * abs(av - ad) / ref, 100.0 * abs(am - ad) / ref)
    return {
        "avg_unskewed_T_vw_Nm": float(np.mean(tv)),
        "avg_T_vw_Nm": av,
        "avg_T_maxwell_Nm": am,
        "avg_T_dq_Nm": ad,
        "max_reconciliation_diff_pct": float(max_diff),
        "ripple_unskewed_pk2pk_pct": float(100.0 * (np.max(tv) - np.min(tv)) / ref),
        "ripple_skewed_pk2pk_pct": float(100.0 * (np.max(tv_sk) - np.min(tv_sk)) / ref),
        "B_tooth_mean_T": float(bt[0]),
        "B_yoke_mean_T": float(by[0]),
    }


def main():
    t0 = time.time()
    crno = CRNOMaterial()
    rows: List[Dict] = []
    print("[v5.3 Screen] Sweeping R1-R4 (0.6 mm bonded/split structural + r_fillet in 2.0-2.4 + 2-step skewed 6-step EM @ 400V & 430V)...", flush=True)

    for name, kw in CANDIDATES:
        fs = _pick_best_fillet(kw)
        best = fs["best"]
        if best is None:
            print(f"  {name}: NO VALID FILLET PASSED GEOMETRY GATES!", flush=True)
            rows.append({"name": name, "params": kw, "gates_ok": False, "fillet_sweep": fs["fillet_sweep"]})
            continue

        p: V5P2Params = best["p"]
        rep: Dict = best["rep"]
        sr_b: Dict = best["sr_b"]
        sr_s: Dict = best["sr_s"]
        slot_area = rep["slot_main_area_mm2"]
        mb = compute_mass_breakdown(
            p, rep["stator_iron_area_full_mm2"], rep["rotor_iron_area_full_mm2"],
            slot_area, rep["magnet_area_full_mm2"], rep["shaft_area_full_mm2"],
        )
        A_cu = p.fill * slot_area
        I_cap = min(p.I_ph_pk_max, p.J_pk_max * A_cu * p.paths / (2.0 * p.N_coil))
        R_s = compute_resistance(p, slot_area, T_w_C=150.0, freq_Hz=352.0)["R_ac_ohm"]

        # Exact EM flux-map optimization at 5,280 rpm for 400 V and 430 V buses
        md1 = _tag_and_build_gmsh_em_data(p, 0.0, lc_gap=1.0, lc_core=2.4, lc_mag=1.1)
        sv1 = EMNonlinearSolver(p, md1, crno=crno, T_mag_C=150.0)
        al = align_rotor_d_axis(sv1)
        th_d0 = al["theta_d0_mech_deg"]
        fmap = _build_dq_flux_map(sv1, th_d0, np.linspace(-I_cap, 0.0, 7), np.linspace(0.0, I_cap, 7))

        id4, iq4, _, _ = _opt_from_flux_map(fmap, p, 5280.0, None, p.V_ph_pk_400, slot_area, maximize_power=True)
        id3, iq3, _, _ = _opt_from_flux_map(fmap, p, 5280.0, None, p.V_ph_pk_430, slot_area, maximize_power=True)

        # Verify exact voltage at theta=0 on 0.65 mm mesh
        s4_0 = solve_dq(sv1, id4, iq4, th_d0, 0.0); v4_0 = eval_voltage(s4_0, 5280.0, p, R_s)
        s3_0 = solve_dq(sv1, id3, iq3, th_d0, 0.0); v3_0 = eval_voltage(s3_0, 5280.0, p, R_s)

        sw4 = _skewed_6step(p, id4, iq4, th_d0, crno)
        if math.hypot(id3 - id4, iq3 - iq4) > 1.0:
            sw3 = _skewed_6step(p, id3, iq3, th_d0, crno)
        else:
            sw3 = sw4

        row = {
            "name": name,
            "params": {**BASE_KW, **kw, "pocket_fillet": best["rf"]},
            "gates_ok": bool(rep["all_gates_pass"]),
            "r_fillet_mm": float(best["rf"]),
            "l1_inter_relief_mm": float(p.l1_inter_relief),
            "r_outer_l2_tip_mm": float(p.r_outer_l2_tip),
            "inter_layer_iron_mm": float(rep["inter_layer_iron_mm"]),
            "q_axis_ligament_mm": float(rep["q_axis_ligament_mm"]),
            "active_mass_kg": float(mb["total_active_mass_kg"]),
            "psi_pm_mWb": float(al["psi_pm_d_Wb"] * 1e3),
            "I_pk_400_A": float(math.hypot(id4, iq4)),
            "J_pk_400_A_mm2": float(2.0 * p.N_coil * math.hypot(id4, iq4) / (p.paths * A_cu)),
            "id_400_A": float(id4), "iq_400_A": float(iq4),
            "V_pk_400_V": float(v4_0["V_ph_pk_V"]),
            "T_skewed_avg_400V_Nm": float(sw4["avg_T_vw_Nm"]),
            "P_skewed_avg_400V_kW": float(sw4["avg_T_vw_Nm"] * (2 * math.pi * 5280 / 60) * 1e-3),
            "ripple_400V_pct": float(sw4["ripple_skewed_pk2pk_pct"]),
            "ripple_unskewed_400V_pct": float(sw4["ripple_unskewed_pk2pk_pct"]),
            "reconcil_diff_400V_pct": float(sw4["max_reconciliation_diff_pct"]),
            "V_pk_430_V": float(v3_0["V_ph_pk_V"]),
            "T_skewed_avg_430V_Nm": float(sw3["avg_T_vw_Nm"]),
            "P_skewed_avg_430V_kW": float(sw3["avg_T_vw_Nm"] * (2 * math.pi * 5280 / 60) * 1e-3),
            "ripple_430V_pct": float(sw3["ripple_skewed_pk2pk_pct"]),
            "B_tooth_mean_T": float(sw4["B_tooth_mean_T"]),
            "B_yoke_mean_T": float(sw4["B_yoke_mean_T"]),
            "VM_18k_bonded_MPa": float(sr_b["vm_q_max_MPa"]),
            "VM_18k_bonded_node_MPa": float(sr_b["vm_node_max_MPa"]),
            "VM_18k_split_MPa": float(sr_s["vm_q_max_MPa"]),
            "outer_bridge_VM_MPa": float(sr_b["reg_outer_bridge_max_MPa"]),
            "hub_bore_VM_MPa": float(sr_b["reg_hub_bore_max_MPa"]),
            "peak_xy_bonded_mm": sr_b["peak_xy_mm"],
            "peak_r_bonded_mm": float(sr_b["peak_r_mm"]),
            "SF_550_bonded": float(sr_b["sf_hs_550_q_max"]),
            "SF_550_split": float(sr_s["sf_hs_550_q_max"]),
            "max_rpm_sf2_550_bonded": float(18000.0 * math.sqrt(275.0 / sr_b["vm_q_max_MPa"])),
            "min_yield_MPa_sf2_18k_bonded": float(2.0 * sr_b["vm_q_max_MPa"]),
            "clears_both_380Nm_and_275MPa": bool(sw4["avg_T_vw_Nm"] >= 380.0 and v4_0["V_ph_pk_V"] <= p.V_ph_pk_400 and sr_b["vm_q_max_MPa"] <= 275.0),
            "fillet_sweep": fs["fillet_sweep"],
        }
        rows.append(row)
        print(
            f"  {name} (rf={row['r_fillet_mm']:.1f}) | m={row['active_mass_kg']:.3f}kg | "
            f"T400={row['T_skewed_avg_400V_Nm']:.2f}Nm ({row['P_skewed_avg_400V_kW']:.1f}kW, V={row['V_pk_400_V']:.1f}V) | "
            f"T430={row['T_skewed_avg_430V_Nm']:.2f}Nm | rip={row['ripple_400V_pct']:.2f}% | "
            f"Bt/By={row['B_tooth_mean_T']:.3f}/{row['B_yoke_mean_T']:.3f}T | "
            f"VM_b={row['VM_18k_bonded_MPa']:.1f} (br={row['outer_bridge_VM_MPa']:.1f}, SF={row['SF_550_bonded']:.2f}) | "
            f"VM_s={row['VM_18k_split_MPa']:.1f} | peak_r={row['peak_r_bonded_mm']:.1f}mm",
            flush=True,
        )

    # Load v5.2 reference for exact comparison
    v52_em = json.load(open(os.path.join(RESULTS_DIR, "v5p2_em_results.json")))
    v52_st = json.load(open(os.path.join(RESULTS_DIR, "v5p2_structural_results.json")))
    v52_th = json.load(open(os.path.join(RESULTS_DIR, "v5p2_thermal_results.json")))
    v52_ref = {
        "name": "v5.2_ref_b15_ri10_d20_d20",
        "active_mass_kg": v52_th["mass_breakdown"]["total_active_mass_kg"],
        "T_skewed_avg_400V_Nm": v52_em["sweep_6step_5280rpm"]["avg_T_vw_Nm"],
        "T_skewed_avg_430V_Nm": v52_em["sweep_6step_5280rpm_430V"]["avg_T_vw_Nm"],
        "ripple_400V_pct": v52_em["sweep_6step_5280rpm"]["ripple_skewed_pk2pk_pct"],
        "VM_18k_bonded_MPa": v52_st["rpm_18000_06mm_bonded"]["vm_q_max_MPa"],
        "VM_18k_split_MPa": v52_st["rpm_18000_06mm_split"]["vm_q_max_MPa"],
        "outer_bridge_VM_MPa": v52_st["rpm_18000_06mm_bonded"]["reg_outer_bridge_max_MPa"],
        "SF_550_bonded": v52_st["rpm_18000_06mm_bonded"]["sf_hs_550_q_max"],
        "max_rpm_sf2_550_bonded": v52_st["honesty_metrics"]["max_rpm_sf2_550_bonded"],
    }

    out = {"v5p2_reference": v52_ref, "candidates": rows, "runtime_s": float(time.time() - t0)}
    out_p = os.path.join(V5P3_DIR, "v5p3_rib_swap_screen.json")
    json.dump(out, open(out_p, "w"), indent=2)
    print(f"\n[v5.3 Screen DONE in {time.time() - t0:.1f} s] Saved {out_p}", flush=True)


if __name__ == "__main__":
    main()
