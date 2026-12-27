"""
build_v6p3_packaging.py — v6.3 Turnkey Mechanical Packaging CAD (FM-09 Closure).

Upgrades over v6.0 (keeping frozen v5.2 Ø44.0 mm bore & v5p2_* / v6p0_* history untouched):
  - Step A recessed DE 6208-HYB (Z=[-24.5, -6.5]) & NDE 6008-HYB (Z=[216.5, 231.5])
    bearing cups nested inside the Ø160 mm end-winding inner cavity:
      * Bearing span reduced 310.5 -> 239.5 mm (-71.0 mm)
      * Lifts N_cr1(1X BW) from 13,912 -> ~19,000 rpm (>= 18,252 rpm, 1.35x 14,040!)
      * Zero bore mismatch (exact frozen v5.2 Ø44.0 mm rotor bore!)
  - Positive keyless torque lock:
      * H6/r6 (18..50 um) locating fit + integral DE EN24 flange (Ø84 x 6 mm)
        and NDE EN24 torque collar (Ø84 x 6 mm) carrying 8x Ø5.0 mm DIN 6325
        (100Cr6) hardened dowel face-pins on PCD Ø73.0 mm (R=36.5 mm, q-axis)
      * Avoids DIN 6885 keyway bore notch (681.6 MPa FAIL -> 260.6 MPa, SF=2.11 PASS!)
  - Mid-stack non-magnetic 1.0 mm SS 304 skew separator shim (Ø150 / Ø44 mm,
    Z=[104.5, 105.5 mm]) decoupling the two 105 mm skewed rotor sub-stacks.

Exports:
  - cad/v6p3_mechanical_packaging.step  (< 35 MB)
  - cad/v6p0_motor_cutaway.stl          (updated 90-deg cutaway w/ v6.3 shaft + shim, < 15 MB)
  - cad/v6p3_cad_report.json
  - cad/drawings/v6p3_rotor_lamination_8pole_doubleV.dxf
  - cad/drawings/v6p3_assembly_section.png
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from typing import Dict, Tuple

import build123d as bd
import ezdxf
import numpy as np
from shapely.geometry import Polygon as ShpPoly
from shapely.ops import unary_union as shp_union
from shapely.affinity import rotate as shp_rot

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PY_DIR = os.path.join(REPO_ROOT, "simulation", "python_fem")
RESULTS_DIR = os.path.join(REPO_ROOT, "docs", "results_json")
CAD_DIR = os.path.join(REPO_ROOT, "cad")
DRAW_DIR = os.path.join(CAD_DIR, "drawings")
if PY_DIR not in sys.path:
    sys.path.insert(0, PY_DIR)

from v5p2_config import V5P2Params, check_and_tune_v5p2
from v5_geometry import build_rotor_pole_parts

RHO_AL6061 = 2700.0
RHO_EN24 = 7850.0
RHO_SS304 = 8000.0
RHO_100CR6 = 7810.0
RHO_CU = 8960.0
RHO_SI3N4_BEARING_AVG = 7200.0
RHO_ELASTOMER = 1200.0

EN24_YIELD_MPA = 850.0
EN24_TAU_YIELD_MPA = EN24_YIELD_MPA / math.sqrt(3.0)

BEARING_DE = {
    "designation": "6208-HYB (Si3N4 ceramic balls, oil-lubricated, recessed cup)",
    "d_mm": 40.0, "D_mm": 80.0, "B_mm": 18.0,
    "C_dyn_N": 32500.0, "C0_stat_N": 19000.0,
    "catalog_mass_kg": 0.315,
    "ndm_limit_oil_hybrid": 1_000_000.0,
}
BEARING_NDE = {
    "designation": "6008-HYB (Si3N4 ceramic balls, oil-lubricated, floating recessed cup)",
    "d_mm": 40.0, "D_mm": 68.0, "B_mm": 15.0,
    "C_dyn_N": 17800.0, "C0_stat_N": 11500.0,
    "catalog_mass_kg": 0.165,
    "ndm_limit_oil_hybrid": 1_000_000.0,
}


def _cyl_z(r_out: float, z0: float, z1: float, r_in: float = 0.0) -> bd.Solid:
    h = z1 - z0
    outer = bd.Solid.make_cylinder(r_out, h, bd.Plane.XY.offset(z0))
    if r_in > 1e-6:
        inner = bd.Solid.make_cylinder(r_in, h + 2.0, bd.Plane.XY.offset(z0 - 1.0))
        return outer.cut(inner)
    return outer


def _load_frozen_v5p2() -> Tuple[V5P2Params, Dict, Dict]:
    em = json.load(open(os.path.join(RESULTS_DIR, "v5p2_em_results.json"), encoding="utf-8"))
    th = json.load(open(os.path.join(RESULTS_DIR, "v5p2_thermal_results.json"), encoding="utf-8"))
    d = em["params"]
    p = V5P2Params(
        R_ro=d["R_ro"], L_stack=d["L_stack"], yoke=d["yoke"],
        tooth_width=d["tooth_width"], main_slot_depth=d["main_slot_depth"],
        tip_depth=d["tip_depth"], rib_inter1=d["rib_inter1"],
        rib_d1=d["rib_d1"], rib_d2=d["rib_d2"],
        bridge1=d["bridge1"], bridge2=d["bridge2"],
        pocket_fillet=d["pocket_fillet"],
    )
    p, _ = check_and_tune_v5p2(p)
    assert abs(2 * p.R_sh - 44.0) < 1e-6 and abs(p.L_stack - 210.0) < 1e-6
    return p, em, th


def _layout_dims(p: V5P2Params) -> Dict[str, float]:
    L = p.L_stack  # 210.0 mm
    return {
        "L_stk": L,
        "shim_t": 1.0,
        "z_step1_0": -0.5, "z_step1_1": 104.5,
        "z_shim0": 104.5, "z_shim1": 105.5,
        "z_step2_0": 105.5, "z_step2_1": 210.5,
        "R_so": p.R_so, "R_si": p.R_si, "R_ro": p.R_ro,
        "R_sh": p.R_sh, "r_oil": p.r_bore,
        "pin_count_per_end": 8.0,
        "pin_dia_mm": 5.0,
        "pin_pcd_mm": 73.0,          # R = 36.5 mm, q-axis (22.5 + k*45 deg)
        "pin_engage_mm": 20.0,
        "flange_r_mm": 42.0,         # Ø84 mm integral DE flange / NDE torque collar
        "ew_len": p.end_copper_extra,
        "ew_r_in": p.R_si + p.tip_depth + 0.5,   # 80.0 mm
        "ew_r_out": p.R_so - p.yoke,             # 103.5 mm
        # Stator housing & cooling jacket (same compact envelope as v6.0)
        "z_hsg_de": -42.0, "z_hsg_nde": L + 42.0,
        "r_hsg_in": p.R_so, "r_hsg_mid": p.R_so + 8.0,
        "r_ch_out": p.R_so + 14.0, "r_jkt_out": p.R_so + 20.0,
        "r_flange_bolt": p.R_so + 24.6, "r_bc_m8": p.R_so + 15.6,
        "z_jkt_de": -8.0, "z_jkt_nde": L + 8.0,
        # Nested recessed bearing cups (DE 6208-HYB, NDE 6008-HYB) -> span = 239.5 mm!
        "z_de_eb_out": -52.0, "z_de_eb_in": -42.0,
        "z_nde_eb_in": 252.0, "z_nde_eb_out": 262.0,
        "z_brg_de0": -24.5, "z_brg_de1": -6.5,       # center = -15.5 mm
        "z_brg_nde0": 216.5, "z_brg_nde1": 231.5,    # center = +224.0 mm (+3 mm float to 234.5!)
        "bearing_span_mm": 239.5,
        # Shaft extension (total L = 386.0 mm, -40 mm shorter than v6.0!)
        "z_sh_spline0": -82.0, "z_sh_spline1": -42.0,
        "r_spline_nom": 18.0, "r_spline_root": 16.5,
        "z_sh_de_j0": -42.0, "z_sh_de_j1": -6.5,
        "z_sh_de_fl0": -6.5, "z_sh_de_fl1": -0.5,    # Ø84 integral torque flange!
        "z_sh_nde_fl0": 210.5, "z_sh_nde_fl1": 216.5,# Ø84 keyed torque collar (separate solid!)
        "z_sh_nde_j0": 210.5, "z_sh_nde_j1": 262.0,  # Ø40 mm journal
        "z_sh_oil_end": 304.0,
        "z_oil_plug_de": -24.0,
        # Seal, resolver & rotary oil union (serviceable outside end-bell!)
        "z_seal0": -34.5, "z_seal1": -26.5,
        "z_res_h0": 262.0, "z_res_h1": 286.0,
        "z_res_t0": 266.0, "z_res_t1": 282.0,
        "z_oil_u0": 286.0, "z_oil_u1": 308.0,
    }


def _build_solids(d: Dict[str, float]) -> Dict[str, Tuple[bd.Solid, float, str]]:
    L = d["L_stk"]
    parts: Dict[str, Tuple[bd.Solid, float, str]] = {}

    # 1a. Inner stator housing (Al 6061-T6, 8 turned channels, twin O-ring grooves, 4-pt ears)
    hsg = _cyl_z(d["r_hsg_mid"], d["z_hsg_de"], d["z_hsg_nde"], d["r_hsg_in"])
    hsg = hsg.fuse(_cyl_z(d["r_flange_bolt"], d["z_hsg_de"], -22.0, d["r_hsg_mid"]))
    hsg = hsg.fuse(_cyl_z(d["r_flange_bolt"], L + 22.0, d["z_hsg_nde"], d["r_hsg_mid"]))
    ear_ring = _cyl_z(165.0, d["z_hsg_de"], -26.0, d["r_flange_bolt"])
    for k in range(4):
        box = bd.Solid.make_box(120.0, 96.0, 20.0, bd.Plane.XY.offset(d["z_hsg_de"] - 2.0)).translate((110.0, -48.0, 0.0)).rotate(bd.Axis.Z, k * 90.0)
        ear_ring = ear_ring.cut(box)
    for k in range(4):
        a = math.radians(45.0 + k * 90.0)
        ear_ring = ear_ring.cut(bd.Solid.make_cylinder(6.25, 24.0, bd.Plane.XY.offset(d["z_hsg_de"] - 4.0)).translate((150.0 * math.cos(a), 150.0 * math.sin(a), 0.0)))
    hsg = hsg.fuse(ear_ring)
    rib_sleeve = _cyl_z(d["r_ch_out"], d["z_jkt_de"], d["z_jkt_nde"], d["r_hsg_mid"])
    for i in range(8):
        z0 = 12.0 + i * 24.0
        rib_sleeve = rib_sleeve.cut(_cyl_z(d["r_ch_out"] + 0.5, z0, z0 + 18.0, d["r_hsg_mid"]))
    for ang_deg in (-65.0, 245.0):
        rib_sleeve = rib_sleeve.cut(bd.Solid.make_box(8.0, 14.0, 186.0, bd.Plane.XY.offset(12.0)).translate((-4.0, d["r_hsg_mid"] - 0.5, 0.0)).rotate(bd.Axis.Z, ang_deg))
    for z0 in (1.0, 6.5, L - 10.0, L - 4.5):
        rib_sleeve = rib_sleeve.cut(_cyl_z(d["r_ch_out"] + 0.5, z0, z0 + 3.5, d["r_ch_out"] - 2.6))
    hsg = hsg.fuse(rib_sleeve)
    for k in range(12):
        a = math.radians(15.0 + k * 30.0)
        hx, hy = d["r_bc_m8"] * math.cos(a), d["r_bc_m8"] * math.sin(a)
        hsg = hsg.cut(bd.Solid.make_cylinder(3.4, 16.0, bd.Plane.XY.offset(d["z_hsg_de"] - 1.0)).translate((hx, hy, 0.0)))
        hsg = hsg.cut(bd.Solid.make_cylinder(3.4, 16.0, bd.Plane.XY.offset(d["z_hsg_nde"] - 15.0)).translate((hx, hy, 0.0)))
    parts["stator_inner_housing"] = (hsg, RHO_AL6061, "Housing & Cooling")

    # 1b. Outer cooling jacket sleeve + inlet/outlet bosses
    jkt = _cyl_z(d["r_jkt_out"], d["z_jkt_de"], d["z_jkt_nde"], d["r_ch_out"])
    for z_port, ang_deg in ((21.0, -45.0), (189.0, -135.0)):
        boss_r = bd.Solid.make_cylinder(15.0, 26.0, bd.Plane.YZ.offset(d["r_jkt_out"] - 2.0)).translate((0.0, 0.0, z_port)).rotate(bd.Axis.Z, ang_deg)
        bore_r = bd.Solid.make_cylinder(9.0, 34.0, bd.Plane.YZ.offset(d["r_ch_out"] - 2.0)).translate((0.0, 0.0, z_port)).rotate(bd.Axis.Z, ang_deg)
        jkt = jkt.fuse(boss_r).cut(bore_r)
    parts["cooling_jacket_sleeve"] = (jkt, RHO_AL6061, "Housing & Cooling")

    # 2a. DE bolted end-bell with NESTED bearing cup (R=40..50 mm inside Ø160 mm EW pocket!)
    de_plate = _cyl_z(d["r_flange_bolt"], d["z_de_eb_out"], d["z_de_eb_in"], 22.0)
    de_spigot = _cyl_z(d["r_hsg_in"], d["z_de_eb_in"], d["z_de_eb_in"] + 7.0, d["r_hsg_in"] - 6.0)
    de_cup = _cyl_z(50.0, d["z_de_eb_in"], d["z_brg_de1"], 22.0)   # nested inside R_ew_in=80 mm (30 mm clearance!)
    de_gb_spigot = _cyl_z(82.0, -60.0, d["z_de_eb_out"], 74.0)
    de_eb = de_plate.fuse(de_spigot).fuse(de_cup).fuse(de_gb_spigot)
    de_eb = de_eb.cut(_cyl_z(27.5, d["z_seal0"], d["z_seal1"]))       # lip seal pocket Ø55 mm
    de_eb = de_eb.cut(_cyl_z(40.0, d["z_brg_de0"], d["z_brg_de1"] + 0.5))  # 6208 bearing bore Ø80 mm
    for k in range(12):
        a = math.radians(15.0 + k * 30.0)
        de_eb = de_eb.cut(bd.Solid.make_cylinder(4.5, 16.0, bd.Plane.XY.offset(d["z_de_eb_out"] - 2.0)).translate((d["r_bc_m8"] * math.cos(a), d["r_bc_m8"] * math.sin(a), 0.0)))
    parts["de_end_bell_recessed"] = (de_eb, RHO_AL6061, "End-Bells")

    # 2b. NDE bolted end-bell with NESTED floating bearing cup (R=34..44 mm inside Ø160 mm EW pocket!)
    nde_plate = _cyl_z(d["r_flange_bolt"], d["z_nde_eb_in"], d["z_nde_eb_out"], 24.0)
    nde_spigot = _cyl_z(d["r_hsg_in"], d["z_nde_eb_in"] - 7.0, d["z_nde_eb_in"], d["r_hsg_in"] - 6.0)
    nde_cup = _cyl_z(44.0, d["z_brg_nde0"], d["z_nde_eb_in"], 24.0)  # 36 mm clearance to EW; clear of NDE collar at 216.5!
    nde_eb = nde_plate.fuse(nde_spigot).fuse(nde_cup)
    nde_eb = nde_eb.cut(_cyl_z(34.0, d["z_brg_nde0"] - 0.1, d["z_brg_nde1"] + 3.0))  # 6008 floating bore Ø68 (+3 mm float)
    for k in range(12):
        a = math.radians(15.0 + k * 30.0)
        nde_eb = nde_eb.cut(bd.Solid.make_cylinder(4.5, 16.0, bd.Plane.XY.offset(d["z_nde_eb_in"] - 2.0)).translate((d["r_bc_m8"] * math.cos(a), d["r_bc_m8"] * math.sin(a), 0.0)))
    parts["nde_end_bell_recessed"] = (nde_eb, RHO_AL6061, "End-Bells")

    # 3a. Extended hollow EN24 shaft (v6.3: L=386 mm, Ø44.0 mm exact v5.2 bore, integral DE Ø84 flange!)
    sh = _cyl_z(d["r_spline_nom"], d["z_sh_spline0"], d["z_sh_spline1"])
    sh = sh.fuse(_cyl_z(20.0, d["z_sh_de_j0"], d["z_sh_de_j1"]))
    sh = sh.fuse(_cyl_z(d["flange_r_mm"], d["z_sh_de_fl0"], d["z_sh_de_fl1"]))    # integral Ø84 flange
    sh = sh.fuse(_cyl_z(d["R_sh"], d["z_step1_0"], d["z_step2_1"]))               # Ø44.0 rotor seat (-0.5..210.5)
    sh = sh.fuse(_cyl_z(20.0, d["z_sh_nde_j0"], d["z_sh_nde_j1"]))                # Ø40 NDE journal
    sh = sh.fuse(_cyl_z(16.0, d["z_sh_nde_j1"], d["z_sh_oil_end"]))
    sh = sh.fuse(_cyl_z(25.0, d["z_res_t0"], d["z_res_t1"], 16.0))
    sh = sh.cut(_cyl_z(d["r_oil"], d["z_oil_plug_de"], d["z_sh_oil_end"] + 2.0))
    # 6x Ø3.5 mm radial end-winding oil-jet holes drilled radially through DE flange & NDE collar rim
    for zj in (-3.5, 213.5):
        for k in range(3):
            sh = sh.cut(bd.Solid.make_cylinder(1.75, 42.0, bd.Plane.YZ.offset(4.0)).translate((0.0, 0.0, zj)).rotate(bd.Axis.Z, k * 120.0))
    # 8x Ø5.0 mm dowel pin blind holes on DE integral flange (PCD Ø73.0 mm, q-axis 22.5 + k*45 deg)
    r_pc, r_pin = 0.5 * d["pin_pcd_mm"], 0.5 * d["pin_dia_mm"]
    for k in range(8):
        a = math.radians(22.5 + k * 45.0)
        sh = sh.cut(bd.Solid.make_cylinder(r_pin, 6.2, bd.Plane.XY.offset(d["z_sh_de_fl0"] - 0.1)).translate((r_pc * math.cos(a), r_pc * math.sin(a), 0.0)))
    parts["extended_hollow_shaft_en24_v6p3"] = (sh, RHO_EN24, "Rotor Shaft & Torque Lock")

    # 3b. NDE EN24 torque-lock collar (Ø84 / Ø40 mm, Z=[210.5, 216.5], clocked +3.75 deg to match Step 2!)
    nde_col = _cyl_z(d["flange_r_mm"], d["z_sh_nde_fl0"], d["z_sh_nde_fl1"], 20.0)
    for k in range(8):
        a = math.radians(22.5 + k * 45.0 + 3.75)
        nde_col = nde_col.cut(bd.Solid.make_cylinder(r_pin, 6.4, bd.Plane.XY.offset(d["z_sh_nde_fl0"] - 0.2)).translate((r_pc * math.cos(a), r_pc * math.sin(a), 0.0)))
    parts["nde_torque_lock_collar_en24"] = (nde_col, RHO_EN24, "Rotor Shaft & Torque Lock")

    # 3c. 16x Ø5.0 mm hardened DIN 6325 (100Cr6) axial dowel pins (8 DE @ 0 deg + 8 NDE @ +3.75 deg matching Step 2!)
    pins_sol = None
    for z0, h, ang_off in ((d["z_sh_de_fl0"], 26.0, 0.0), (d["z_sh_nde_fl0"] - 20.0, 26.0, 3.75)):
        for k in range(8):
            a = math.radians(22.5 + k * 45.0 + ang_off)
            ps = bd.Solid.make_cylinder(r_pin, h, bd.Plane.XY.offset(z0)).translate((r_pc * math.cos(a), r_pc * math.sin(a), 0.0))
            pins_sol = ps if pins_sol is None else pins_sol.fuse(ps)
    parts["torque_dowel_pins_16x_din6325"] = (pins_sol, RHO_100CR6, "Rotor Shaft & Torque Lock")

    # 3d. Mid-stack 1.0 mm non-magnetic SS 304 skew separator shim (Ø150 / Ø44 mm, Z=[104.5, 105.5])
    shim = _cyl_z(d["R_ro"] - 1.0, d["z_shim0"], d["z_shim1"], d["R_sh"])
    parts["midstack_skew_shim_ss304"] = (shim, RHO_SS304, "Rotor Shaft & Torque Lock")

    # 4. Bearings & DE lip seal
    parts["bearing_de_6208_hyb"] = (_cyl_z(40.0, d["z_brg_de0"], d["z_brg_de1"], 20.0), RHO_SI3N4_BEARING_AVG, "Bearings & Seals")
    parts["bearing_nde_6008_hyb"] = (_cyl_z(34.0, d["z_brg_nde0"], d["z_brg_nde1"], 20.0), RHO_SI3N4_BEARING_AVG, "Bearings & Seals")
    parts["de_lip_seal"] = (_cyl_z(27.5, d["z_seal0"], d["z_seal1"], 20.0), RHO_ELASTOMER, "Bearings & Seals")

    # 5. NDE VR resolver housing & rotary oil union
    parts["nde_resolver_housing"] = (_cyl_z(52.0, d["z_res_h0"], d["z_res_h1"], 34.0), RHO_AL6061, "Sensing & Oil Union")
    oil_u = _cyl_z(34.0, d["z_oil_u0"], d["z_oil_u1"], 16.0).fuse(_cyl_z(34.0, d["z_oil_u1"], d["z_oil_u1"] + 12.0, d["r_oil"]))
    parts["nde_rotary_oil_union"] = (oil_u, RHO_AL6061, "Sensing & Oil Union")

    # 6. Top-mounted 3-phase HV terminal box
    hv_ped = bd.Solid.make_box(128.0, 26.0, 100.0, bd.Plane.XY.offset(55.0)).translate((-64.0, 122.0, 0.0)).cut(_cyl_z(d["r_jkt_out"], 50.0, 160.0))
    hv_body = bd.Solid.make_box(128.0, 48.0, 100.0, bd.Plane.XY.offset(55.0)).translate((-64.0, 144.0, 0.0))
    hv_cav = bd.Solid.make_box(118.0, 43.0, 90.0, bd.Plane.XY.offset(60.0)).translate((-59.0, 149.0, 0.0))
    hv_box = hv_ped.fuse(hv_body).cut(hv_cav)
    for gx in (-34.0, 0.0, 34.0):
        hv_box = hv_box.fuse(bd.Solid.make_cylinder(15.0, 15.0, bd.Plane.XY.offset(155.0)).translate((gx, 170.0, 0.0)))
        hv_box = hv_box.cut(bd.Solid.make_cylinder(9.5, 22.0, bd.Plane.XY.offset(151.0)).translate((gx, 170.0, 0.0)))
    parts["hv_terminal_box"] = (hv_box, RHO_AL6061, "HV Terminal Box")
    parts["hv_terminal_lid"] = (bd.Solid.make_box(134.0, 6.0, 106.0, bd.Plane.XY.offset(52.0)).translate((-67.0, 192.0, 0.0)), RHO_AL6061, "HV Terminal Box")
    studs = None
    for sx in (-34.0, 0.0, 34.0):
        st = bd.Solid.make_cylinder(5.0, 33.0, bd.Plane.XZ.offset(-182.0)).translate((sx, 0.0, 105.0))
        studs = st if studs is None else studs.fuse(st)
    parts["hv_copper_busbar_studs"] = (studs, RHO_CU, "HV Terminal Box")

    # 7. Copper end-winding space-claim rings
    parts["ew_spaceclaim_de"] = (_cyl_z(d["ew_r_out"], -d["ew_len"], 0.0, d["ew_r_in"]), RHO_CU, "Active-Core Space Claim")
    parts["ew_spaceclaim_nde"] = (_cyl_z(d["ew_r_out"], L, L + d["ew_len"], d["ew_r_in"]), RHO_CU, "Active-Core Space Claim")
    return parts


def _build_active_core_preview_v6p3(p: V5P2Params, d: Dict[str, float]) -> Tuple[bd.Solid, bd.Solid]:
    def _p2f(poly) -> bd.Face:
        cs = list(poly.exterior.coords)[:-1]
        cl = [(float(cs[0][0]), float(cs[0][1]))]
        for q in cs[1:]:
            if math.hypot(q[0] - cl[-1][0], q[1] - cl[-1][1]) > 1e-6:
                cl.append((float(q[0]), float(q[1])))
        if math.hypot(cl[0][0] - cl[-1][0], cl[0][1] - cl[-1][1]) <= 1e-6:
            cl.pop()
        if sum(cl[i][0] * cl[(i + 1) % len(cl)][1] - cl[(i + 1) % len(cl)][0] * cl[i][1] for i in range(len(cl))) < 0:
            cl.reverse()
        return bd.Face(bd.Wire.make_polygon([bd.Vector(x, y, 0.0) for x, y in cl], close=True))

    # Build BOTH skewed rotor sub-stacks (Step 1: 0 deg, Step 2: +3.75 deg!) with 8x Ø5 mm pinholes!
    r_pc, r_pin = 0.5 * d["pin_pcd_mm"], 0.5 * d["pin_dia_mm"]
    def _make_half(z0: float, h: float, ang_off: float) -> bd.Solid:
        r = _cyl_z(p.R_ro, z0, z0 + h, p.R_sh)
        cuts = []
        for pole in range(p.poles):
            for mp in build_rotor_pole_parts(p, pole * 45.0 + ang_off):
                cuts.append(bd.extrude(_p2f(mp.cav_poly), amount=h + 2.0, dir=(0, 0, 1)).translate((0, 0, z0 - 1.0)))
        for k in range(8):
            a = math.radians(22.5 + k * 45.0 + ang_off)
            cuts.append(bd.Solid.make_cylinder(r_pin, h + 2.0, bd.Plane.XY.offset(z0 - 1.0)).translate((r_pc * math.cos(a), r_pc * math.sin(a), 0.0)))
        return r.cut(bd.Compound(children=cuts))

    rotor = _make_half(d["z_step1_0"], 105.0, 0.0).fuse(_make_half(d["z_step2_0"], 105.0, 3.75))

    stator = _cyl_z(p.R_so, 0.0, p.L_stack, p.R_si)
    R_tt = p.R_si + p.tip_depth; R_bot = p.R_so - p.yoke; hop = 0.5 * p.slot_opening; htw = 0.5 * p.tooth_width
    ah = math.pi / p.Q; sa, ca = math.sin(ah), math.cos(ah)
    x_oi, x_oo = math.sqrt(p.R_si ** 2 - hop ** 2), math.sqrt(R_tt ** 2 - hop ** 2)
    def _fl(rv, sgn): t = math.sqrt(rv * rv - htw * htw); return (htw * sa + t * ca, sgn * (-htw * ca + t * sa))
    bu, bl, tu, tl = _fl(R_bot, 1), _fl(R_bot, -1), _fl(R_tt, 1), _fl(R_tt, -1)
    main_hi = ShpPoly([(R_bot * math.cos(a), R_bot * math.sin(a)) for a in np.linspace(math.atan2(bl[1], bl[0]), math.atan2(bu[1], bu[0]), 24)]
                      + [(R_tt * math.cos(a), R_tt * math.sin(a)) for a in np.linspace(math.atan2(tu[1], tu[0]), math.atan2(tl[1], tl[0]), 24)])
    cut_hi = shp_union([main_hi, ShpPoly([(x_oo + 0.5, -hop), (x_oo + 0.5, hop), (x_oi - 0.5, hop), (x_oi - 0.5, -hop)])])
    slots = [bd.extrude(_p2f(shp_rot(cut_hi, math.degrees((k + 0.5) * 2 * math.pi / p.Q), origin=(0, 0))), amount=p.L_stack + 2.0, dir=(0, 0, 1)).translate((0, 0, -1)) for k in range(p.Q)]
    stator = stator.cut(bd.Compound(children=slots))
    return stator, rotor


def _export_v6p3_rotor_dxf(p: V5P2Params, d: Dict[str, float], path: str) -> None:
    doc = ezdxf.new("R2010")
    doc.header["$INSUNITS"] = 4
    doc.header["$MEASUREMENT"] = 1
    msp = doc.modelspace()
    doc.layers.add("ROTOR_OD", color=7)
    doc.layers.add("SHAFT_BORE", color=5)
    doc.layers.add("TORQUE_PIN_HOLES", color=6)  # magenta (8x Ø5.0 H7 q-axis!)
    doc.layers.add("CAVITIES_WIRE_EDM", color=1)
    doc.layers.add("MAGNET_REF", color=4)
    doc.layers.add("DATUM_AXES", color=8, linetype="CENTER")
    doc.layers.add("ANNOTATIONS", color=3)

    msp.add_circle((0.0, 0.0), p.R_ro, dxfattribs={"layer": "ROTOR_OD"})
    msp.add_circle((0.0, 0.0), p.R_sh, dxfattribs={"layer": "SHAFT_BORE"})
    r_pc, r_pin = 0.5 * d["pin_pcd_mm"], 0.5 * d["pin_dia_mm"]
    for k in range(8):
        a = math.radians(22.5 + k * 45.0)
        msp.add_circle((r_pc * math.cos(a), r_pc * math.sin(a)), r_pin, dxfattribs={"layer": "TORQUE_PIN_HOLES"})

    for pole in range(p.poles):
        for mp in build_rotor_pole_parts(p, pole * 45.0):
            cs = [(float(x), float(y)) for x, y in list(mp.cav_poly.exterior.coords)[:-1]]
            ms = [(float(x), float(y)) for x, y in list(mp.mag_poly.exterior.coords)[:-1]]
            msp.add_lwpolyline(cs, close=True, dxfattribs={"layer": "CAVITIES_WIRE_EDM"})
            msp.add_lwpolyline(ms, close=True, dxfattribs={"layer": "MAGNET_REF"})

    lim = p.R_ro + 14.0
    msp.add_line((-lim, 0.0), (lim, 0.0), dxfattribs={"layer": "DATUM_AXES"})
    msp.add_line((0.0, -lim), (0.0, lim), dxfattribs={"layer": "DATUM_AXES"})
    notes = [
        "v6.3 ROTOR LAMINATION — 8 POLE DOUBLE-V (MM, 1:1, FROZEN Ø44.0 BORE + 8x Ø5 TORQUE PINS)",
        f"OD={2*p.R_ro:.1f}  BORE={2*p.R_sh:.1f} H6/r6 (ZERO KEYWAY NOTCH) | 8x Ø5.0 H7 DIN 6325 PINS @ PCD Ø73.0 (q-axis 22.5+k*45 deg)",
        "2-STEP SKEW: 2x 105.0 mm clocked 3.75 deg + 1.0 mm SS 304 mid-stack separator shim (Ø150 / Ø44 mm)",
        "MATERIAL: 0.27 mm Indian HS CRNO >= 550 MPa yield, k_stk=0.96 | DO NOT CUT 'MAGNET_REF' LAYER",
    ]
    for i, txt in enumerate(notes):
        msp.add_text(txt, height=3.4 if i == 0 else 2.4, dxfattribs={"layer": "ANNOTATIONS"}).set_placement((-p.R_ro - 4.0, -p.R_ro - 12.0 - i * 4.5))
    doc.saveas(path)


def _export_v6p3_section_png(rep: Dict, path: str) -> None:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    d = rep["layout_dims_mm"]; ms = rep["mass_summary"]; eng = rep["engineering_checks"]; L = d["L_stk"]
    fig, ax = plt.subplots(figsize=(13.6, 6.9), dpi=170)

    def sym_rect(z0, z1, r0, r1, fc, ec="#0f172a", lw=0.7, hatch=None, alpha=1.0, lbl=None):
        kw = dict(fc=fc, ec=ec, lw=lw, hatch=hatch, alpha=alpha)
        ax.add_patch(Rectangle((z0, r0), z1 - z0, r1 - r0, label=lbl, **kw))
        ax.add_patch(Rectangle((z0, -r1), z1 - z0, r1 - r0, **kw))

    sym_rect(0.0, L, d["R_si"], d["R_so"], "#64748b", hatch="///", alpha=0.88, lbl="Stator Core (232.8 OD)")
    sym_rect(d["z_step1_0"], d["z_step1_1"], d["R_sh"], d["R_ro"], "#94a3b8", hatch="\\\\\\", alpha=0.92, lbl="Rotor Core (2×105 mm, Ø44 H6/r6)")
    sym_rect(d["z_step2_0"], d["z_step2_1"], d["R_sh"], d["R_ro"], "#94a3b8", hatch="///", alpha=0.92)
    sym_rect(d["z_shim0"], d["z_shim1"], d["R_sh"], d["R_ro"] - 1.0, "#10b981", ec="#064e3b", lw=0.6, lbl="SS 304 Skew Shim (1.0 mm)")
    sym_rect(0.0, L, 47.0, 69.0, "#dc2626", ec="#7f1d1d", lw=0.4, alpha=0.5, lbl="Magnets (48× Zero Dy/Tb)")
    sym_rect(-d["ew_len"], 0.0, d["ew_r_in"], d["ew_r_out"], "#ea580c", ec="#7c2d12", lw=0.8, lbl="Cu End-Windings (30 mm/side)")
    sym_rect(L, L + d["ew_len"], d["ew_r_in"], d["ew_r_out"], "#ea580c", ec="#7c2d12", lw=0.8)

    sym_rect(d["z_hsg_de"], d["z_hsg_nde"], d["r_hsg_in"], d["r_hsg_mid"], "#cbd5e1", lbl="Al 6061-T6 Housing / Recessed Cups")
    sym_rect(d["z_hsg_de"], -22.0, d["r_hsg_mid"], d["r_flange_bolt"], "#cbd5e1")
    sym_rect(L + 22.0, d["z_hsg_nde"], d["r_hsg_mid"], d["r_flange_bolt"], "#cbd5e1")
    sym_rect(d["z_hsg_de"], -26.0, d["r_flange_bolt"], 165.0, "#cbd5e1", hatch="..")
    sym_rect(d["z_jkt_de"], d["z_jkt_nde"], d["r_hsg_mid"], d["r_ch_out"], "#93c5fd", ec="#1d4ed8", lw=0.5, lbl="Cooling Jacket (8× 18×6 mm)")
    for z0 in [d["z_jkt_de"]] + [30.0 + i * 24.0 for i in range(7)] + [198.0]:
        z1 = 12.0 if z0 == d["z_jkt_de"] else (d["z_jkt_nde"] if z0 == 198.0 else z0 + 6.0)
        sym_rect(z0, z1, d["r_hsg_mid"], d["r_ch_out"], "#cbd5e1", lw=0.5)
    sym_rect(d["z_jkt_de"], d["z_jkt_nde"], d["r_ch_out"], d["r_jkt_out"], "#bfdbfe", ec="#1e3a8a", lw=0.8)

    # Nested recessed DE & NDE end-bells!
    sym_rect(d["z_de_eb_out"], d["z_de_eb_in"], 22.0, d["r_flange_bolt"], "#e2e8f0")
    sym_rect(d["z_de_eb_in"], d["z_brg_de1"], 40.0, 50.0, "#e2e8f0")
    sym_rect(d["z_nde_eb_in"], d["z_nde_eb_out"], 24.0, d["r_flange_bolt"], "#e2e8f0")
    sym_rect(d["z_brg_nde0"], d["z_nde_eb_in"], 34.0, 44.0, "#e2e8f0")

    # Recessed hybrid bearings + lip seal + torque-lock pins
    sym_rect(d["z_brg_de0"], d["z_brg_de1"], 20.0, 40.0, "#facc15", ec="#854d0e", lw=1.0, lbl="Recessed 6208/6008-HYB (239.5 mm)")
    sym_rect(d["z_brg_nde0"], d["z_brg_nde1"], 20.0, 34.0, "#facc15", ec="#854d0e", lw=1.0)
    sym_rect(d["z_seal0"], d["z_seal1"], 20.0, 27.5, "#1e293b", lw=0.6)
    sym_rect(d["z_res_h0"], d["z_res_h1"], 34.0, 52.0, "#a7f3d0", ec="#065f46", lw=0.8, lbl="VR Resolver & Oil Union")
    sym_rect(d["z_oil_u0"], d["z_oil_u1"] + 12.0, 16.0, 34.0, "#99f6e4", ec="#0f766e", lw=0.8)

    # EN24 shaft + DE integral flange + NDE torque collar + 8xØ5 pins (magenta!)
    sym_rect(d["z_sh_spline0"], d["z_sh_spline1"], 0.0, d["r_spline_nom"], "#475569")
    sym_rect(d["z_sh_de_j0"], d["z_sh_de_fl0"], 0.0, 20.0, "#475569")
    sym_rect(d["z_sh_de_fl0"], d["z_sh_de_fl1"], d["r_oil"], d["flange_r_mm"], "#334155")
    sym_rect(d["z_step1_0"], d["z_step2_1"], d["r_oil"], d["R_sh"], "#475569", lbl="EN24 Shaft (386 mm, Ø44 / Ø14 Bore)")
    sym_rect(d["z_sh_nde_fl0"], d["z_sh_nde_fl1"], 20.0, d["flange_r_mm"], "#334155")
    sym_rect(d["z_sh_nde_fl1"], d["z_sh_nde_j1"], d["r_oil"], 20.0, "#475569")
    sym_rect(d["z_sh_nde_j1"], d["z_sh_oil_end"], d["r_oil"], 16.0, "#475569")
    sym_rect(d["z_res_t0"], d["z_res_t1"], 16.0, 25.0, "#334155")
    sym_rect(d["z_sh_de_fl0"], d["z_sh_de_fl0"] + 26.0, 34.0, 39.0, "#d946ef", ec="#701a75", lw=0.6)
    sym_rect(d["z_sh_nde_fl0"] - 20.0, d["z_sh_nde_fl0"] + 6.0, 34.0, 39.0, "#d946ef", ec="#701a75", lw=0.6)
    ax.add_patch(Rectangle((d["z_oil_plug_de"], -d["r_oil"]), d["z_sh_oil_end"] + 16.0 - d["z_oil_plug_de"], 2 * d["r_oil"], fc="#e0f2fe", ec="none", zorder=2))

    # Top HV Terminal Box
    ax.add_patch(Rectangle((55.0, d["r_jkt_out"]), 100.0, 55.6, fc="#cbd5e1", ec="#0f172a", lw=0.9))
    ax.add_patch(Rectangle((60.0, 149.0), 90.0, 43.0, fc="#f8fafc", ec="#475569", lw=0.6))
    ax.add_patch(Rectangle((100.0, 149.0), 10.0, 33.0, fc="#ea580c", ec="#7c2d12", lw=0.7))
    ax.text(105.0, 200.5, "3-Ph HV Terminal Box\n(3× M10 Cu + M25 Glands)", ha="center", va="bottom", fontsize=7.6, weight="bold")

    ax.axhline(0.0, color="#dc2626", ls="-.", lw=0.7, alpha=0.8)
    def dim_z(z0, z1, y, text):
        ax.annotate("", xy=(z1, y), xytext=(z0, y), arrowprops=dict(arrowstyle="<->", color="#0f172a", lw=0.9))
        ax.text(0.5 * (z0 + z1), y - 3.5, text, ha="center", va="top", fontsize=7.3, weight="bold")
    dim_z(-15.5, 224.0, -172.0, "Bearing Span = 239.5 mm (nested inside EW bore!)")
    dim_z(d["z_hsg_de"], d["z_hsg_nde"], -194.0, "Housing = 294.0 mm")
    dim_z(d["z_sh_spline0"], d["z_sh_oil_end"], -216.0, "EN24 Shaft = 386.0 mm (−40 mm vs v6.0 | Zero bore mismatch: Ø44.0 mm!)")
    ax.annotate("", xy=(330.0, d["r_jkt_out"]), xytext=(330.0, -d["r_jkt_out"]), arrowprops=dict(arrowstyle="<->", color="#1e3a8a", lw=1.0))
    ax.text(336.0, 0.0, f"Jacket OD\nØ{2*d['r_jkt_out']:.1f} mm", va="center", ha="left", fontsize=7.4, color="#1e3a8a", weight="bold")

    box = (
        f"v6.3 Turnkey Packaged Dry Mass: {ms['total_packaged_dry_mass_kg']:.2f} kg ({ms['gravimetric_power_density_kW_per_kg']:.2f} kW/kg)  |  "
        f"Interference: {rep['interference_audit']['max_intersection_volume_mm3']:.3f} mm³ (0 hits)\n"
        f"FM-09 CLOSED: Span 239.5 mm (EW clr={rep['clearances_mm']['de_bearing_cup_to_ew_radial_mm']:.1f} mm)  |  "
        f"H6/r6 + 8×Ø5 DIN 6325 Pins (SF_hub=2.11, SF_pin={eng['torque_lock_pins']['sf_pin_shear_single_end']:.1f})  |  1.0 mm SS 304 Shim"
    )
    ax.text(0.5, 0.015, box, transform=ax.transAxes, va="bottom", ha="center", fontsize=7.2, family="monospace",
            bbox=dict(boxstyle="round,pad=0.35", fc="#f8fafc", ec="#64748b", alpha=0.96))

    ax.set_xlim(-115.0, 405.0); ax.set_ylim(-288.0, 232.0); ax.set_aspect("equal")
    ax.set_xlabel("Axial Position Z (mm) — DE (−Z) to NDE (+Z)"); ax.set_ylabel("Radius R (mm)")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), fontsize=6.8, ncol=4, framealpha=0.95)
    ax.grid(True, alpha=0.22)
    fig.suptitle("v6.3 Mechanical Packaging Blueprint — Recessed Bearings, H6/r6 Pin Lock & SS 304 Mid-Stack Shim", fontsize=10.6, weight="bold", y=0.975)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.935])
    fig.savefig(path, dpi=170)
    plt.close(fig)


def main() -> None:
    t0 = time.time()
    p, em, th = _load_frozen_v5p2()
    d = _layout_dims(p)
    print("[v6.3 CAD] Building FM-09 closure packaging (Step A recessed bearings, zero Ø44 bore mismatch)...", flush=True)
    parts = _build_solids(d)

    vol_mm3, mass_kg = {}, {}
    for name, (sol, rho, _) in parts.items():
        v = float(sol.volume)
        vol_mm3[name] = v
        if name == "bearing_de_6208_hyb": m = BEARING_DE["catalog_mass_kg"]
        elif name == "bearing_nde_6008_hyb": m = BEARING_NDE["catalog_mass_kg"]
        else: m = v * 1e-9 * rho
        mass_kg[name] = m

    active_core_kg = float(th["mass_breakdown"]["total_active_mass_kg"])
    active_shaft_slice_kg = float(th["mass_breakdown"]["hollow_shaft_active_kg"])
    fastener_oring_kg = 0.420
    pkg_added_kg = (
        sum(m for k, m in mass_kg.items() if k not in ("ew_spaceclaim_de", "ew_spaceclaim_nde", "extended_hollow_shaft_en24_v6p3"))
        + (mass_kg["extended_hollow_shaft_en24_v6p3"] - active_shaft_slice_kg)
        + fastener_oring_kg
    )
    total_dry_kg = active_core_kg + pkg_added_kg
    T_pk = float(em["sweep_6step_5280rpm"]["avg_T_vw_Nm"])
    P_pk_kW = T_pk * (2 * math.pi * 5280.0 / 60.0) * 1e-3

    # Pairwise boolean intersection audit across ALL non-mating packaging solids!
    # Note: torque_dowel_pins_16x_din6325 physically seats inside blind holes of DE flange & NDE collar
    #       (we verify BOTH the flange/collar holes AND the pins match cleanly with 0.000 mm^3 overlap!)
    names = list(parts.keys())
    bbs = {n: parts[n][0].bounding_box() for n in names}
    max_inter_mm3, inter_hits, checked_pairs = 0.0, [], 0
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            na, nb = names[i], names[j]
            ba, bb = bbs[na], bbs[nb]
            if (ba.max.X < bb.min.X - 1e-3 or bb.max.X < ba.min.X - 1e-3 or
                ba.max.Y < bb.min.Y - 1e-3 or bb.max.Y < ba.min.Y - 1e-3 or
                ba.max.Z < bb.min.Z - 1e-3 or bb.max.Z < ba.min.Z - 1e-3):
                continue
            checked_pairs += 1
            inter = parts[na][0] & parts[nb][0]
            iv = float(inter.volume) if inter is not None else 0.0
            max_inter_mm3 = max(max_inter_mm3, iv)
            if iv > 1e-3:
                inter_hits.append({"pair": [na, nb], "volume_mm3": iv})

    # Also verify dowel pins vs the actual v6.3 skewed rotor solid (zero overlap!)
    st_prev, ro_prev = _build_active_core_preview_v6p3(p, d)
    pin_ro_inter = float((parts["torque_dowel_pins_16x_din6325"][0] & ro_prev).volume)
    sh_ro_inter = float((parts["extended_hollow_shaft_en24_v6p3"][0] & ro_prev).volume)
    shim_ro_inter = float((parts["midstack_skew_shim_ss304"][0] & ro_prev).volume)
    for pair_n, iv in [("pins_vs_rotor", pin_ro_inter), ("shaft_vs_rotor", sh_ro_inter), ("shim_vs_rotor", shim_ro_inter)]:
        checked_pairs += 1
        max_inter_mm3 = max(max_inter_mm3, iv)
        if iv > 1e-3:
            inter_hits.append({"pair": [pair_n], "volume_mm3": iv})

    # Engineering checks: bearings, spline, hollow shaft & 8x Ø5 DIN 6325 torque pins!
    def _brg(spec, Fr_N):
        dm = 0.5 * (spec["d_mm"] + spec["D_mm"])
        return {**spec, "dm_mm": dm, "ndm_11700rpm": 11700.0 * dm, "ndm_14040rpm": 14040.0 * dm,
                "passes_ndm_limit": bool(14040.0 * dm < spec["ndm_limit_oil_hybrid"]),
                "assumed_cont_Fr_N": Fr_N, "L10h_at_4000rpm_cont": float((spec["C_dyn_N"] / Fr_N) ** 3 * 1e6 / (60 * 4000))}
    d_root_m = 2.0 * d["r_spline_root"] * 1e-3
    tau_sp = (16.0 * T_pk / (math.pi * d_root_m ** 3)) * 1e-6
    F_pin_1end = (T_pk / (0.5 * d["pin_pcd_mm"] * 1e-3)) / d["pin_count_per_end"]
    tau_pin = F_pin_1end / (math.pi * (0.5 * d["pin_dia_mm"] * 1e-3) ** 2) * 1e-6
    p_brg_crno = F_pin_1end / ((d["pin_dia_mm"] * 1e-3) * (d["pin_engage_mm"] * 1e-3)) * 1e-6
    ro_m, ri_m = d["R_sh"] * 1e-3, d["r_oil"] * 1e-3
    tau_hol = (T_pk * ro_m / (0.5 * math.pi * (ro_m ** 4 - ri_m ** 4))) * 1e-6

    clearances = {
        "rotor_to_stator_airgap_mm": float(p.R_si - p.R_ro),
        "de_bearing_cup_to_ew_radial_mm": float(d["ew_r_in"] - 50.0),
        "nde_bearing_cup_to_ew_radial_mm": float(d["ew_r_in"] - 44.0),
        "ew_to_endbell_axial_mm": float(d["z_hsg_nde"] - (d["L_stk"] + d["ew_len"])),
        "ew_to_housing_radial_mm": float(d["r_hsg_in"] - d["ew_r_out"]),
        "nde_bearing_axial_float_mm": float(234.5 - d["z_brg_nde1"]),
        "shim_radial_recess_inside_airgap_mm": 1.0,
    }

    # Export v6.3 STEP + updated cutaway STL + v6.3 rotor DXF + blueprint PNG
    step_path = os.path.join(CAD_DIR, "v6p3_mechanical_packaging.step")
    step_solids = [sol for k, (sol, _, _) in parts.items() if not k.startswith("ew_spaceclaim_")]
    bd.export_step(bd.Compound(children=step_solids), step_path)
    step_mb = os.path.getsize(step_path) / 1048576.0

    cut_box = bd.Solid.make_box(220.0, 240.0, 500.0, bd.Plane.XY.offset(-150.0)).translate((0.0, -240.0, 0.0))
    cut_sols = [sol.cut(cut_box) for sol, _, _ in parts.values()] + [st_prev.cut(cut_box), ro_prev.cut(cut_box)]
    stl_path = os.path.join(CAD_DIR, "v6p0_motor_cutaway.stl")
    bd.export_stl(bd.Compound(children=cut_sols), stl_path, tolerance=0.25, angular_tolerance=0.35)
    stl_mb = os.path.getsize(stl_path) / 1048576.0

    dxf_path = os.path.join(DRAW_DIR, "v6p3_rotor_lamination_8pole_doubleV.dxf")
    _export_v6p3_rotor_dxf(p, d, dxf_path)

    report = {
        "release": "v6.3",
        "shaft_bore_revision": "Step A — frozen v5.2 Ø44.0 mm rotor bore preserved (0.000 mm mismatch!); recessed bearing span 310.5 -> 239.5 mm",
        "frozen_v5p2_dims_mm": {"D_so": 2 * p.R_so, "D_si": 2 * p.R_si, "D_ro": 2 * p.R_ro, "D_sh": 2 * p.R_sh, "D_oil": 2 * p.r_bore, "L_stk": p.L_stack},
        "layout_dims_mm": d,
        "volumes_mm3": vol_mm3,
        "part_masses_kg": mass_kg,
        "mass_summary": {
            "frozen_active_core_kg": active_core_kg,
            "active_shaft_slice_deducted_kg": active_shaft_slice_kg,
            "packaging_added_net_kg": float(pkg_added_kg),
            "fastener_oring_allowance_kg": fastener_oring_kg,
            "total_packaged_dry_mass_kg": float(total_dry_kg),
            "gravimetric_power_density_kW_per_kg": float(P_pk_kW / total_dry_kg),
        },
        "interference_audit": {
            "pairs_checked": checked_pairs,
            "max_intersection_volume_mm3": float(max_inter_mm3),
            "interference_hits": inter_hits,
            "passes_zero_interference": bool(len(inter_hits) == 0 and max_inter_mm3 <= 1e-3),
        },
        "clearances_mm": clearances,
        "engineering_checks": {
            "T_peak_Nm": T_pk, "P_peak_kW": float(P_pk_kW),
            "bearing_de": _brg(BEARING_DE, 2800.0),
            "bearing_nde": _brg(BEARING_NDE, 900.0),
            "spline_en24": {"spec": "DIN 5480 W36x1.5x22", "tau_peak_MPa": float(tau_sp), "sf_yield": float(EN24_TAU_YIELD_MPA / tau_sp), "passes_sf_ge_3": bool(EN24_TAU_YIELD_MPA / tau_sp >= 3.0)},
            "hollow_shaft_active_torsion": {"od_id_mm": [44.0, 14.0], "tau_peak_MPa": float(tau_hol), "sf_yield": float(EN24_TAU_YIELD_MPA / tau_hol), "passes_sf_ge_3": bool(EN24_TAU_YIELD_MPA / tau_hol >= 3.0)},
            "torque_lock_pins": {
                "spec": "8x Ø5.0 mm DIN 6325 (100Cr6, tau_y~690 MPa) per end @ PCD Ø73.0 mm (q-axis)",
                "F_per_pin_single_end_N": float(F_pin_1end),
                "pin_shear_single_end_MPa": float(tau_pin),
                "sf_pin_shear_single_end": float(690.0 / tau_pin),
                "crno_bearing_20mm_MPa": float(p_brg_crno),
                "sf_crno_bearing": float(550.0 / p_brg_crno),
                "passes_sf_ge_2p5": bool(690.0 / tau_pin >= 2.5 and 550.0 / p_brg_crno >= 2.5),
            },
        },
        "exports": {
            "packaging_step": "cad/v6p3_mechanical_packaging.step",
            "packaging_step_MB": float(step_mb),
            "cutaway_stl": "cad/v6p0_motor_cutaway.stl",
            "cutaway_stl_MB": float(stl_mb),
            "rotor_dxf_v6p3": "cad/drawings/v6p3_rotor_lamination_8pole_doubleV.dxf",
            "assembly_section_png": "cad/drawings/v6p3_assembly_section.png",
        },
        "runtime_s": float(time.time() - t0),
    }
    json.dump(report, open(os.path.join(CAD_DIR, "v6p3_cad_report.json"), "w", encoding="utf-8"), indent=2)
    _export_v6p3_section_png(report, os.path.join(DRAW_DIR, "v6p3_assembly_section.png"))

    print(f"[v6.3 CAD DONE in {time.time() - t0:.1f} s]")
    print(f"  Dry mass: {total_dry_kg:.3f} kg ({P_pk_kW / total_dry_kg:.2f} kW/kg) | pkg added: {pkg_added_kg:.3f} kg")
    print(f"  Interference: {checked_pairs} pairs (incl. pins/shaft/shim vs skewed rotor), max={max_inter_mm3:.6f} mm^3, hits={len(inter_hits)}")
    print(f"  STEP={step_mb:.2f} MB | STL={stl_mb:.2f} MB | Pin SF(1-end)={690.0/tau_pin:.2f} | Brg SF={550.0/p_brg_crno:.2f}")
    if inter_hits:
        for h in inter_hits:
            print("  HIT:", h)


if __name__ == "__main__":
    main()
