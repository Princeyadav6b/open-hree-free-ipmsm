"""
v5p2_config.py — Clean v5.2 Final Candidate geometry builder & pre-screener.
  - Zero rotor hub lightening holes (eliminates 419 MPa hub hotspot).
  - Circular corner fillets r = 2.0–2.4 mm (proven lowest Kt).
  - Trimmed stator (radial_build = 38.00 mm: yoke=13.0, slot=22.5, tip=2.5, tooth=5.8 mm).
  - 30-s peak current ceiling raised to 919.24 A pk (650 A rms), strictly enforcing J_pk <= 15.0 A/mm^2.
  - Exact 2-step axial skew (+-1.875 deg mech = 3.75 deg total) via cyclic 6-step slot-pitch average.
"""

from __future__ import annotations

import math
import os
import sys
from dataclasses import dataclass
from typing import Dict, List, Tuple

import numpy as np
from shapely.geometry import LineString, Point
from shapely.ops import unary_union

ROOT = os.path.dirname(os.path.abspath(__file__))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from v5_common import V5Params, CRNOMaterial, build_winding_layout, compute_resistance, compute_mass_breakdown
from v5_geometry import (
    build_stator_slot,
    build_rotor_pole_parts,
    check_and_tune_geometry,
    _tag_and_build_gmsh_em_data,
    build_structural_sector_mesh,
)


@dataclass
class V5P2Params(V5Params):
    # Trimmed stator (exact radial build = 38.00 mm)
    R_so: float = 114.0            # R_si + 38.0 mm (D_so = 228.0 mm for D_ro=150)
    R_si: float = 76.0             # R_ro + 1.0 mm (D_si = 152.0 mm for D_ro=150)
    yoke: float = 13.0             # mm
    main_slot_depth: float = 22.5  # mm
    tip_depth: float = 2.5         # mm (13.0 + 22.5 + 2.5 = 38.0 mm)
    slot_opening: float = 3.2      # mm
    tooth_width: float = 5.8       # mm (parallel)
    L_stack: float = 210.0         # mm (200.0–210.0 mm)
    fill: float = 0.65
    end_copper_extra: float = 30.0

    # Airgap & Hollow Shaft
    g: float = 1.00
    R_ro: float = 75.0             # D_ro = 150.0 mm (sweep 148, 150, 152)
    R_sh: float = 22.0
    r_bore: float = 7.0

    # Slim split-rib Double-V with circular fillets (no hub holes!)
    rib_d1: float = 2.2
    rib_d2: float = 2.2
    rib_inter1: float = 1.5
    bridge1: float = 1.6
    bridge2: float = 1.6
    r_outer_l1_tip: float = 73.4   # R_ro - bridge1
    r_outer_l2_tip: float = 55.0   # Auto-tuned for inter_layer >= 5.5 mm
    pocket_fillet: float = 2.0     # 2.0–2.4 mm circular fillets
    l1_inner_relief: float = 0.8
    l1_outer_relief: float = 0.8
    l1_inter_relief: float = 0.25  # auto-sized in sync_v5p2_radii so mag sits strictly inside r_f fillets
    l2_inner_relief: float = 0.8
    l2_outer_relief: float = 0.8

    # Raised 30-s peak SiC inverter current ceiling (J_pk <= 15.0 still strictly enforced!)
    I_ph_pk_max: float = 650.0 * math.sqrt(2.0)   # 919.2388 A pk (650 A rms)
    J_pk_max: float = 15.0

    # Metadata
    skew_deg_mech: float = 3.75    # 2-step axial skew (+-1.875 deg mech)


def sync_v5p2_radii(p: V5P2Params) -> V5P2Params:
    p.R_si = p.R_ro + p.g
    p.R_so = p.R_si + p.yoke + p.main_slot_depth + p.tip_depth
    p.r_outer_l1_tip = p.R_ro - p.bridge1
    # Ensure chamfered L1 sub-magnets (0.75 mm chamfer, 0.20 mm/side clearance) sit strictly
    # inside circular corner fillets of radius p.pocket_fillet at the inter-rib end too.
    if p.pocket_fillet > 1.55:
        p.l1_inter_relief = math.ceil((0.75 * (p.pocket_fillet - 1.70)) * 20.0) / 20.0
    else:
        p.l1_inter_relief = 0.0
    return p


def check_and_tune_v5p2(p: V5P2Params) -> Tuple[V5P2Params, Dict]:
    """Verify exact v5.2 geometry gates (auto-tuning r_outer_l2_tip cleanly if needed)."""
    p = sync_v5p2_radii(p)
    # Try r_outer_l2_tip inward if inter-layer < 5.5 mm
    p, rep = check_and_tune_geometry(p, allow_angle_tune=False)
    if not rep["all_gates_pass"]:
        for r2 in np.arange(62.0, 44.0, -0.5):
            p.r_outer_l2_tip = float(r2)
            p_try, r_try = check_and_tune_geometry(p, allow_angle_tune=False)
            if (r_try["inter_layer_iron_mm"] >= p.inter_layer_min
                    and r_try["q_axis_ligament_mm"] >= p.q_ligament_min
                    and r_try["mag_overlaps"] == 0 and r_try["cav_overlaps"] == 0
                    and r_try["shaft_wall_mm"] >= 6.0):
                p, rep = p_try, r_try
                break
    return p, rep


def screen_candidates() -> List[Dict]:
    from v5_em_solver import EMNonlinearSolver, align_rotor_d_axis, solve_dq, eval_voltage
    from v5_structural import solve_plane_stress

    crno = CRNOMaterial()
    specs = [
        ("C1_Dro148_L210_r15_d22_b16", dict(R_ro=74.0, L_stack=210.0, rib_inter1=1.5, rib_d1=2.2, rib_d2=2.2, bridge1=1.6, bridge2=1.6, pocket_fillet=2.0)),
        ("C2_Dro150_L200_r15_d22_b16", dict(R_ro=75.0, L_stack=200.0, rib_inter1=1.5, rib_d1=2.2, rib_d2=2.2, bridge1=1.6, bridge2=1.6, pocket_fillet=2.0)),
        ("C3_Dro150_L210_r15_d22_b16", dict(R_ro=75.0, L_stack=210.0, rib_inter1=1.5, rib_d1=2.2, rib_d2=2.2, bridge1=1.6, bridge2=1.6, pocket_fillet=2.0)),
        ("C4_Dro150_L210_r18_d25_b18", dict(R_ro=75.0, L_stack=210.0, rib_inter1=1.8, rib_d1=2.5, rib_d2=2.5, bridge1=1.8, bridge2=1.8, pocket_fillet=2.2)),
        ("C5_Dro152_L200_r15_d22_b16", dict(R_ro=76.0, L_stack=200.0, rib_inter1=1.5, rib_d1=2.2, rib_d2=2.2, bridge1=1.6, bridge2=1.6, pocket_fillet=2.0)),
        ("C6_Dro152_L210_r18_d25_b18", dict(R_ro=76.0, L_stack=210.0, rib_inter1=1.8, rib_d1=2.5, rib_d2=2.5, bridge1=1.8, bridge2=1.8, pocket_fillet=2.4)),
    ]
    rows = []
    print("[v5.2 Screen] Running 6-candidate EM (6-step + 2-step skew) + 0.6 mm Structural @ 18k rpm...", flush=True)
    for name, kw in specs:
        p = V5P2Params(**kw)
        p, rep = check_and_tune_v5p2(p)
        mb = compute_mass_breakdown(p, rep["stator_iron_area_full_mm2"], rep["rotor_iron_area_full_mm2"],
                                    rep["slot_main_area_mm2"], rep["magnet_area_full_mm2"], rep["shaft_area_full_mm2"])
        # Max legal current obeying BOTH I <= 919.24 A AND J_pk <= 15.0 A/mm^2
        A_cu = p.fill * rep["slot_main_area_mm2"]
        I_jcap = p.J_pk_max * A_cu * p.paths / (2.0 * p.N_coil)
        I_cap = min(p.I_ph_pk_max, I_jcap)
        R_s = compute_resistance(p, rep["slot_main_area_mm2"], T_w_C=150.0, freq_Hz=352.0)["R_ac_ohm"]

        # Structural 0.6 mm @ 18k rpm
        ms = build_structural_sector_mesh(p, lc_core=1.1, lc_fillet=0.36)
        sr = solve_plane_stress(p, ms, 18000.0, "outer_long_wall")

        # EM alignment + fast beta scan at I_cap on theta=0
        md0 = _tag_and_build_gmsh_em_data(p, 0.0, lc_gap=0.85, lc_core=2.3, lc_mag=1.05)
        sv0 = EMNonlinearSolver(p, md0, crno=crno, T_mag_C=150.0)
        al = align_rotor_d_axis(sv0)
        th_d0 = al["theta_d0_mech_deg"]
        best_b, best_t0, best_v = 45.0, -1.0, 0.0
        for beta in [36, 42, 48, 54]:
            b = math.radians(beta)
            s = solve_dq(sv0, -I_cap * math.sin(b), I_cap * math.cos(b), th_d0, 0.0)
            v = eval_voltage(s, 5280.0, p, R_s)
            if v["V_ph_pk_V"] <= p.V_ph_pk_400 and s["T_vw"] > best_t0:
                best_t0, best_v, best_b = s["T_vw"], v["V_ph_pk_V"], float(beta)
        if best_t0 < 0:
            # pick beta=52 fallback if slightly over voltage
            b = math.radians(52.0)
            s = solve_dq(sv0, -I_cap * math.sin(b), I_cap * math.cos(b), th_d0, 0.0)
            v = eval_voltage(s, 5280.0, p, R_s)
            best_t0, best_v, best_b = s["T_vw"], v["V_ph_pk_V"], 52.0

        # Exact 6-step slot-pitch sweep -> unskewed avg & 2-step 3.75 deg skewed avg/ripple!
        id_t = -I_cap * math.sin(math.radians(best_b))
        iq_t = I_cap * math.cos(math.radians(best_b))
        t_steps = []
        for ang in [0.0, 1.25, 2.5, 3.75, 5.0, 6.25]:
            md_a = _tag_and_build_gmsh_em_data(p, ang, lc_gap=0.85, lc_core=2.3, lc_mag=1.05)
            sv_a = EMNonlinearSolver(p, md_a, crno=crno, T_mag_C=150.0)
            sa = solve_dq(sv_a, id_t, iq_t, th_d0, ang)
            t_steps.append(sa["T_vw"])
        t_arr = np.array(t_steps)
        t_skew = 0.5 * (t_arr + np.roll(t_arr, 3))
        avg_unsk = float(np.mean(t_arr))
        avg_sk = float(np.mean(t_skew))
        rip_unsk = float(100.0 * (np.max(t_arr) - np.min(t_arr)) / avg_unsk)
        rip_sk = float(100.0 * (np.max(t_skew) - np.min(t_skew)) / avg_sk)

        row = {
            "name": name, "params": kw, "gates_ok": bool(rep["all_gates_pass"]),
            "mass_kg": mb["total_active_mass_kg"], "I_cap_A": I_cap,
            "J_pk": 2.0 * p.N_coil * I_cap / (p.paths * A_cu),
            "beta_deg": best_b, "V_pk_V": best_v,
            "avg_unskewed_Nm": avg_unsk, "avg_skewed_Nm": avg_sk,
            "ripple_unskewed_pct": rip_unsk, "ripple_skewed_pct": rip_sk,
            "vm_18k_MPa": sr["vm_q_max_MPa"], "sf_18k_550": sr["sf_hs_550_q_max"],
            "peak_r_mm": sr["peak_r_mm"], "psi_pm_mWb": al["psi_pm_d_Wb"] * 1e3,
        }
        rows.append(row)
        print(f"  {name:27s} | ok={str(row['gates_ok']):5s} | m={row['mass_kg']:5.2f}kg | Icap={I_cap:5.1f}A | T_sk={avg_sk:6.2f}Nm (V={best_v:5.1f}V) | rip={rip_unsk:4.1f}%->{rip_sk:4.1f}% | VM={row['vm_18k_MPa']:5.1f}MPa SF={row['sf_18k_550']:.2f}", flush=True)
    return rows


if __name__ == "__main__":
    import json
    rows = screen_candidates()
    json.dump({"candidates": rows}, open(os.path.join(os.path.dirname(__file__), "v5p2_screen.json"), "w"), indent=2)
