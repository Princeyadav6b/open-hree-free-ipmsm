"""
build_v6p0_packaging.py — Parametric v6.0 Mechanical Packaging CAD,
Pairwise Interference Audit, Mass Breakdown, Bearing/Spline Sizing &
STEP/STL Cutaway Exporter for the frozen v5.2 HREE-Free 210 kW EV IPMSM.

Reads exact active-core dimensions directly from:
  - simulation/python_fem/v5p2_config.py
  - docs/results_json/v5p2_em_results.json
  - docs/results_json/v5p2_thermal_results.json
  - cad/v5p2_cad_report.json

Does NOT modify any frozen v5.2 files or solver JSONs.
Exports:
  - cad/v6p0_mechanical_packaging.step  (< 35 MB)
  - cad/v6p0_motor_cutaway.stl          (< 15 MB, 90 deg front cutaway)
  - cad/v6p0_cad_report.json
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from typing import Dict, List, Tuple

import build123d as bd
import numpy as np

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PY_DIR = os.path.join(REPO_ROOT, "simulation", "python_fem")
RESULTS_DIR = os.path.join(REPO_ROOT, "docs", "results_json")
CAD_DIR = os.path.join(REPO_ROOT, "cad")
if PY_DIR not in sys.path:
    sys.path.insert(0, PY_DIR)

from v5p2_config import V5P2Params, check_and_tune_v5p2
from v5_geometry import build_rotor_pole_parts, build_stator_slot
from shapely.geometry import Polygon as ShpPoly
from shapely.ops import unary_union as shp_union
from shapely.affinity import rotate as shp_rot

# Densities (kg/m^3)
RHO_AL6061 = 2700.0
RHO_EN24 = 7850.0
RHO_CU = 8960.0
RHO_SI3N4_BEARING_AVG = 7200.0  # approx steel races + hybrid Si3N4 balls (catalog mass used explicitly)
RHO_ELASTOMER = 1200.0

# Catalog high-speed hybrid ceramic bearing specs (6208-HYB DE fixed, 6008-HYB NDE floating)
BEARING_DE = {
    "designation": "6208-HYB (Si3N4 ceramic balls, oil-lubricated)",
    "d_mm": 40.0, "D_mm": 80.0, "B_mm": 18.0,
    "C_dyn_N": 32500.0, "C0_stat_N": 19000.0,
    "catalog_mass_kg": 0.315,  # hybrid lighter than steel 0.366 kg
    "ndm_limit_oil_hybrid": 1_000_000.0,
}
BEARING_NDE = {
    "designation": "6008-HYB (Si3N4 ceramic balls, oil-lubricated)",
    "d_mm": 40.0, "D_mm": 68.0, "B_mm": 15.0,
    "C_dyn_N": 17800.0, "C0_stat_N": 11500.0,
    "catalog_mass_kg": 0.165,  # hybrid lighter than steel 0.192 kg
    "ndm_limit_oil_hybrid": 1_000_000.0,
}

# Material properties for EN24 shaft & spline (hardened & tempered, 850 MPa yield)
EN24_YIELD_MPA = 850.0
EN24_TAU_YIELD_MPA = EN24_YIELD_MPA / math.sqrt(3.0)  # von Mises shear yield = 490.7 MPa


def _cyl_z(r_out: float, z0: float, z1: float, r_in: float = 0.0) -> bd.Solid:
    h = z1 - z0
    outer = bd.Solid.make_cylinder(r_out, h, bd.Plane.XY.offset(z0))
    if r_in > 1e-6:
        inner = bd.Solid.make_cylinder(r_in, h + 2.0, bd.Plane.XY.offset(z0 - 1.0))
        return outer.cut(inner)
    return outer


def _load_frozen_v5p2() -> Tuple[V5P2Params, Dict, Dict, Dict]:
    em = json.load(open(os.path.join(RESULTS_DIR, "v5p2_em_results.json"), encoding="utf-8"))
    th = json.load(open(os.path.join(RESULTS_DIR, "v5p2_thermal_results.json"), encoding="utf-8"))
    cad_r = json.load(open(os.path.join(CAD_DIR, "v5p2_cad_report.json"), encoding="utf-8"))
    # Construct strictly from frozen EM params (same source as v5p2_config.py winner)
    p_d = em["params"]
    p = V5P2Params(
        R_ro=p_d["R_ro"], L_stack=p_d["L_stack"], yoke=p_d["yoke"],
        tooth_width=p_d["tooth_width"], main_slot_depth=p_d["main_slot_depth"],
        tip_depth=p_d["tip_depth"], rib_inter1=p_d["rib_inter1"],
        rib_d1=p_d["rib_d1"], rib_d2=p_d["rib_d2"],
        bridge1=p_d["bridge1"], bridge2=p_d["bridge2"],
        pocket_fillet=p_d["pocket_fillet"],
    )
    p, _ = check_and_tune_v5p2(p)
    assert abs(2 * p.R_so - 232.8) < 1e-6
    assert abs(2 * p.R_si - 154.0) < 1e-6
    assert abs(2 * p.R_ro - 152.0) < 1e-6
    assert abs(2 * p.R_sh - 44.0) < 1e-6
    assert abs(2 * p.r_bore - 14.0) < 1e-6
    assert abs(p.L_stack - 210.0) < 1e-6
    return p, em, th, cad_r


def _build_layout_dims(p: V5P2Params) -> Dict[str, float]:
    """Single source of truth for all v6.0 packaging coordinates (mm)."""
    L = p.L_stack  # 210.0
    return {
        "L_stk": L,
        "R_so": p.R_so, "R_si": p.R_si, "R_ro": p.R_ro,
        "R_sh": p.R_sh, "r_oil": p.r_bore,
        "ew_len": p.end_copper_extra,            # 30.0 mm/side
        "ew_r_in": p.R_si + p.tip_depth + 0.5,   # 80.0 mm
        "ew_r_out": p.R_so - p.yoke,             # 103.5 mm
        "z_hsg_de": -42.0, "z_hsg_nde": L + 42.0,  # 252.0 mm -> 294.0 mm total inner housing
        "r_hsg_in": p.R_so,                      # 116.4 mm shrink-fit bore
        "r_hsg_mid": p.R_so + 8.0,               # 124.4 mm (8.0 mm inner wall)
        "r_ch_out": p.R_so + 14.0,               # 130.4 mm (6.0 mm channel depth)
        "r_jkt_out": p.R_so + 20.0,              # 136.4 mm (6.0 mm outer sleeve wall)
        "r_flange_bolt": p.R_so + 24.6,          # 141.0 mm end-bell bolt flange OD
        "r_bc_m8": p.R_so + 15.6,                # 132.0 mm (BCD = 264 mm, 12x M8 bolts)
        "z_jkt_de": -8.0, "z_jkt_nde": L + 8.0,  # 218.0 mm (226.0 mm sleeve length)
        # DE & NDE end-bells
        "z_de_eb_out": -60.0, "z_de_eb_in": -42.0,
        "z_nde_eb_in": L + 42.0, "z_nde_eb_out": L + 60.0,  # 252..270
        # Bearings (DE fixed 6208, NDE floating 6008)
        "z_brg_de0": -60.0, "z_brg_de1": -42.0,
        "z_brg_nde0": L + 42.0, "z_brg_nde1": L + 57.0,     # 252..267 (+3 mm float space)
        # Shaft extension
        "z_sh_spline0": -114.0, "z_sh_spline1": -74.0,      # 40 mm DIN 5480 spline W36x1.5x22
        "r_spline_nom": 18.0, "r_spline_root": 16.5,        # Ø36 nom, Ø33 root
        "z_sh_de_j0": -74.0, "z_sh_de_j1": -6.0,            # Ø40 mm journal
        "z_sh_de_sh0": -6.0, "z_sh_de_sh1": 0.0,            # Ø52 mm locating shoulder
        "z_sh_nde_sh0": L, "z_sh_nde_sh1": L + 6.0,         # Ø52 mm locknut/collar zone
        "z_sh_nde_j0": L + 6.0, "z_sh_nde_j1": L + 62.0,    # 216..272 Ø40 mm journal
        "z_sh_oil_end": L + 102.0,                          # 312.0 mm rotary oil union end
        "z_oil_plug_de": -48.0,                             # solid spline front of -48 mm!
        # Seal & resolver
        "z_seal0": -70.0, "z_seal1": -62.0,
        "z_res_h0": L + 60.0, "z_res_h1": L + 84.0,         # 270..294 mm
        "z_res_t0": L + 64.0, "z_res_t1": L + 80.0,         # 274..290 mm target hub
        "z_oil_u0": L + 84.0, "z_oil_u1": L + 106.0,        # 294..316 mm union body
    }


def _build_packaging_solids(d: Dict[str, float]) -> Dict[str, Tuple[bd.Solid, float, str]]:
    """
    Build every v6.0 packaging solid as {name: (solid, density_kg_m3, category)}.
    Exact zero-volume mating contact only; zero unintended overlap across non-mating parts.
    """
    L = d["L_stk"]
    parts: Dict[str, Tuple[bd.Solid, float, str]] = {}

    # 1a. Inner Stator Housing (Al 6061-T6) with 8 cooling channels, twin O-ring grooves,
    #     12x M8 end-flange bolt holes, and integrated DE 4-point gearbox/chassis flange.
    hsg = _cyl_z(d["r_hsg_mid"], d["z_hsg_de"], d["z_hsg_nde"], d["r_hsg_in"])
    # End bolt flanges (clear of outer jacket sleeve [-8, 218]!)
    fl_de = _cyl_z(d["r_flange_bolt"], d["z_hsg_de"], -22.0, d["r_hsg_mid"])
    fl_nde = _cyl_z(d["r_flange_bolt"], L + 22.0, d["z_hsg_nde"], d["r_hsg_mid"])
    hsg = hsg.fuse(fl_de).fuse(fl_nde)
    # Integrated 4-point chassis/gearbox mounting ears at DE (Z=[-42, -26])
    ear_ring = _cyl_z(165.0, d["z_hsg_de"], -26.0, d["r_flange_bolt"])
    ear_cuts = []
    # Keep 4 ears centered at 45, 135, 225, 315 deg (trim out 0, 90, 180, 270 sectors)
    for k in range(4):
        ang = k * 90.0
        box = bd.Solid.make_box(120.0, 96.0, 20.0, bd.Plane.XY.offset(d["z_hsg_de"] - 2.0)).translate((110.0, -48.0, 0.0))
        box = box.rotate(bd.Axis.Z, ang)
        ear_cuts.append(box)
    for ec in ear_cuts:
        ear_ring = ear_ring.cut(ec)
    for k in range(4):
        a = math.radians(45.0 + k * 90.0)
        m12 = bd.Solid.make_cylinder(6.25, 24.0, bd.Plane.XY.offset(d["z_hsg_de"] - 4.0)).translate((150.0 * math.cos(a), 150.0 * math.sin(a), 0.0))
        ear_ring = ear_ring.cut(m12)
    hsg = hsg.fuse(ear_ring)
    # 8 turned coolant channels (R=124.4 -> wait: channels machined into inner sleeve?!
    # No, inner wall is R=116.4..124.4 -> cut 4.0 mm deep into R=124.4 AND outer sleeve has 2.0 mm groove = 6.0 mm total channel,
    # OR build inner housing outer rib lands at R=130.4 and cut 8 channels down to R=124.4!)
    rib_sleeve = _cyl_z(d["r_ch_out"], d["z_jkt_de"], d["z_jkt_nde"], d["r_hsg_mid"])
    # Cut 8 circumferential cooling channels (18 mm wide on 24 mm pitch, Z=[12..198]!)
    for i in range(8):
        z0 = 12.0 + i * 24.0
        ch = _cyl_z(d["r_ch_out"] + 0.5, z0, z0 + 18.0, d["r_hsg_mid"])
        rib_sleeve = rib_sleeve.cut(ch)
    # Axial distribution manifold slots connecting the 8 channels (top-opposite -Y/+X side)
    for ang_deg in (-65.0, 245.0):
        slot = bd.Solid.make_box(8.0, 14.0, 186.0, bd.Plane.XY.offset(12.0)).translate((-4.0, d["r_hsg_mid"] - 0.5, 0.0)).rotate(bd.Axis.Z, ang_deg)
        rib_sleeve = rib_sleeve.cut(slot)
    # Twin O-ring sealing grooves at BOTH ends (Z=[1,4.5],[6.5,10] and [200,203.5],[205.5,209])
    for z0 in (1.0, 6.5, L - 10.0, L - 4.5):
        og = _cyl_z(d["r_ch_out"] + 0.5, z0, z0 + 3.5, d["r_ch_out"] - 2.6)
        rib_sleeve = rib_sleeve.cut(og)
    hsg = hsg.fuse(rib_sleeve)
    # 12x M8 blind tapped holes on BOTH end-flange faces
    for k in range(12):
        a = math.radians(15.0 + k * 30.0)
        hx, hy = d["r_bc_m8"] * math.cos(a), d["r_bc_m8"] * math.sin(a)
        hsg = hsg.cut(bd.Solid.make_cylinder(3.4, 16.0, bd.Plane.XY.offset(d["z_hsg_de"] - 1.0)).translate((hx, hy, 0.0)))
        hsg = hsg.cut(bd.Solid.make_cylinder(3.4, 16.0, bd.Plane.XY.offset(d["z_hsg_nde"] - 15.0)).translate((hx, hy, 0.0)))
    parts["stator_inner_housing"] = (hsg, RHO_AL6061, "Housing & Cooling")

    # 1b. Outer Cooling Jacket Sleeve (Al 6061-T6) + Coolant Inlet/Outlet Port Bosses
    jkt = _cyl_z(d["r_jkt_out"], d["z_jkt_de"], d["z_jkt_nde"], d["r_ch_out"])
    # Inlet boss @ Z=21 mm (-Y, -45 deg), Outlet boss @ Z=189 mm (-Y, -135 deg)
    for z_port, ang_deg in ((21.0, -45.0), (189.0, -135.0)):
        boss = bd.Solid.make_cylinder(15.0, 26.0, bd.Plane.XZ.offset(-d["r_jkt_out"] - 24.0))
        # Rotate cleanly around Z so boss points radially outward along ang_deg
        boss_r = bd.Solid.make_cylinder(15.0, 26.0, bd.Plane.YZ.offset(d["r_jkt_out"] - 2.0)).translate((0.0, 0.0, z_port)).rotate(bd.Axis.Z, ang_deg)
        bore_r = bd.Solid.make_cylinder(9.0, 34.0, bd.Plane.YZ.offset(d["r_ch_out"] - 2.0)).translate((0.0, 0.0, z_port)).rotate(bd.Axis.Z, ang_deg)
        jkt = jkt.fuse(boss_r).cut(bore_r)
    parts["cooling_jacket_sleeve"] = (jkt, RHO_AL6061, "Housing & Cooling")

    # 2a. Drive-End (DE) Bolted End-Bell (Al 6061-T6)
    de_plate = _cyl_z(d["r_flange_bolt"], d["z_de_eb_out"], d["z_de_eb_in"], 40.0)
    de_spigot = _cyl_z(d["r_hsg_in"], d["z_de_eb_in"], d["z_de_eb_in"] + 7.0, d["r_hsg_in"] - 6.0)
    de_brg_boss = _cyl_z(56.0, -70.0, d["z_de_eb_in"], 40.0)
    # Bore lip-seal pocket (Ø55 x 8 mm at Z=[-70,-62]) and 6208 bearing bore (Ø80 x 18 mm -> R=40!)
    # Pilot spigot to gearbox at Z=[-74, -66], R=74..82 mm
    de_gb_spigot = _cyl_z(82.0, -74.0, -60.0, 74.0)
    de_eb = de_plate.fuse(de_spigot).fuse(de_brg_boss).fuse(de_gb_spigot)
    de_eb = de_eb.cut(_cyl_z(27.5, -71.0, -61.5))  # lip seal pocket Ø55 mm
    de_eb = de_eb.cut(_cyl_z(22.0, -63.0, -41.0))  # shaft pass-through Ø44 mm clearance
    de_eb = de_eb.cut(_cyl_z(40.0, -60.0, -41.5))  # 6208 bearing outer race seat Ø80 mm
    # 12x M8 clearance holes
    for k in range(12):
        a = math.radians(15.0 + k * 30.0)
        de_eb = de_eb.cut(bd.Solid.make_cylinder(4.5, 22.0, bd.Plane.XY.offset(d["z_de_eb_out"] - 2.0)).translate((d["r_bc_m8"] * math.cos(a), d["r_bc_m8"] * math.sin(a), 0.0)))
    parts["de_end_bell"] = (de_eb, RHO_AL6061, "End-Bells")

    # 2b. Non-Drive-End (NDE) Bolted End-Bell (Al 6061-T6)
    nde_plate = _cyl_z(d["r_flange_bolt"], d["z_nde_eb_in"], d["z_nde_eb_out"], 34.0)
    nde_spigot = _cyl_z(d["r_hsg_in"], d["z_nde_eb_in"] - 7.0, d["z_nde_eb_in"], d["r_hsg_in"] - 6.0)
    nde_brg_boss = _cyl_z(48.0, d["z_nde_eb_in"], d["z_nde_eb_out"], 34.0)
    nde_eb = nde_plate.fuse(nde_spigot).fuse(nde_brg_boss)
    nde_eb = nde_eb.cut(_cyl_z(34.0, d["z_brg_nde0"] - 0.5, d["z_brg_nde1"] + 3.5))  # 6008 floating bore Ø68 mm
    nde_eb = nde_eb.cut(_cyl_z(24.0, d["z_nde_eb_in"] - 1.0, d["z_nde_eb_out"] + 1.0))  # shaft clearance
    for k in range(12):
        a = math.radians(15.0 + k * 30.0)
        nde_eb = nde_eb.cut(bd.Solid.make_cylinder(4.5, 22.0, bd.Plane.XY.offset(d["z_nde_eb_in"] - 2.0)).translate((d["r_bc_m8"] * math.cos(a), d["r_bc_m8"] * math.sin(a), 0.0)))
    parts["nde_end_bell"] = (nde_eb, RHO_AL6061, "End-Bells")

    # 3. Extended Hollow EN24 Rotor Shaft (full shaft Z=[-114, 312]; active slice [0,210] tracked separately for no double-count!)
    sh = _cyl_z(d["r_spline_nom"], d["z_sh_spline0"], d["z_sh_spline1"])          # solid spline Ø36 mm
    sh = sh.fuse(_cyl_z(20.0, d["z_sh_de_j0"], d["z_sh_de_j1"]))                  # DE Ø40 journal
    sh = sh.fuse(_cyl_z(26.0, d["z_sh_de_sh0"], d["z_sh_de_sh1"]))                # DE locating shoulder Ø52
    sh = sh.fuse(_cyl_z(d["R_sh"], 0.0, L))                                       # rotor core Ø44 shrink seat
    sh = sh.fuse(_cyl_z(26.0, d["z_sh_nde_sh0"], d["z_sh_nde_sh1"]))              # NDE collar Ø52
    sh = sh.fuse(_cyl_z(20.0, d["z_sh_nde_j0"], d["z_sh_nde_j1"]))                # NDE Ø40 journal
    sh = sh.fuse(_cyl_z(16.0, d["z_sh_nde_j1"], d["z_sh_oil_end"]))               # resolver + oil union nose Ø32
    # Resolver 4-lobe target ring (Z=[274, 290])
    sh = sh.fuse(_cyl_z(25.0, d["z_res_t0"], d["z_res_t1"], 16.0))
    # Central Ø14 mm hollow oil bore from Z=-48 mm through Z=+312 mm (DE spline stays solid!)
    sh = sh.cut(_cyl_z(d["r_oil"], d["z_oil_plug_de"], d["z_sh_oil_end"] + 2.0))
    # 6x Ø3.5 mm radial oil-jet feed holes at Z=-18 mm and Z=+228 mm (120 deg apart)
    for zj in (-18.0, L + 18.0):
        for k in range(3):
            a = k * 120.0
            jet = bd.Solid.make_cylinder(1.75, 24.0, bd.Plane.YZ.offset(4.0)).translate((0.0, 0.0, zj)).rotate(bd.Axis.Z, a)
            sh = sh.cut(jet)
    parts["extended_hollow_shaft_en24"] = (sh, RHO_EN24, "Rotor Shaft")

    # 4a/4b. Catalog High-Speed Hybrid Ceramic Bearings (represented as exact envelope rings)
    brg_de = _cyl_z(40.0, d["z_brg_de0"], d["z_brg_de1"], 20.0)
    brg_nde = _cyl_z(34.0, d["z_brg_nde0"], d["z_brg_nde1"], 20.0)
    parts["bearing_de_6208_hyb"] = (brg_de, RHO_SI3N4_BEARING_AVG, "Bearings & Seals")
    parts["bearing_nde_6008_hyb"] = (brg_nde, RHO_SI3N4_BEARING_AVG, "Bearings & Seals")

    # 4c. DE Shaft Lip-Seal (PTFE Ø40 x Ø55 x 8 mm)
    parts["de_lip_seal"] = (_cyl_z(27.5, d["z_seal0"], d["z_seal1"], 20.0), RHO_ELASTOMER, "Bearings & Seals")

    # 5a. NDE VR Resolver Stator Housing / Mount (Al 6061-T6)
    res_h = _cyl_z(52.0, d["z_res_h0"], d["z_res_h1"], 34.0)
    parts["nde_resolver_housing"] = (res_h, RHO_AL6061, "Sensing & Oil Union")

    # 5b. NDE Rotary Oil-Union Interface Body (Al 6061-T6, around Ø32 nose with Ø14 port)
    oil_u = _cyl_z(34.0, d["z_oil_u0"], d["z_oil_u1"], 16.0)
    oil_cap = _cyl_z(34.0, d["z_oil_u1"], d["z_oil_u1"] + 12.0, d["r_oil"])
    parts["nde_rotary_oil_union"] = (oil_u.fuse(oil_cap), RHO_AL6061, "Sensing & Oil Union")

    # 6. Top-Mounted 3-Phase HV Terminal Box (+Y side, Al 6061-T6 + Cu Busbar Studs)
    # Saddle pedestal follows outer jacket OD (R=136.4) up to Y=144.0 mm
    hv_ped = bd.Solid.make_box(128.0, 26.0, 100.0, bd.Plane.XY.offset(55.0)).translate((-64.0, 122.0, 0.0))
    hv_ped = hv_ped.cut(_cyl_z(d["r_jkt_out"], 50.0, 160.0))
    hv_body = bd.Solid.make_box(128.0, 48.0, 100.0, bd.Plane.XY.offset(55.0)).translate((-64.0, 144.0, 0.0))
    hv_cav = bd.Solid.make_box(118.0, 43.0, 90.0, bd.Plane.XY.offset(60.0)).translate((-59.0, 149.0, 0.0))
    hv_box = hv_ped.fuse(hv_body).cut(hv_cav)
    # 3x M25 cable gland bosses on +Z face (Z=155 -> 170)
    for gx in (-34.0, 0.0, 34.0):
        gb = bd.Solid.make_cylinder(15.0, 15.0, bd.Plane.XY.offset(155.0)).translate((gx, 170.0, 0.0))
        gh = bd.Solid.make_cylinder(9.5, 22.0, bd.Plane.XY.offset(151.0)).translate((gx, 170.0, 0.0))
        hv_box = hv_box.fuse(gb).cut(gh)
    parts["hv_terminal_box"] = (hv_box, RHO_AL6061, "HV Terminal Box")

    # HV lid (with O-ring recess lip)
    hv_lid = bd.Solid.make_box(134.0, 6.0, 106.0, bd.Plane.XY.offset(52.0)).translate((-67.0, 192.0, 0.0))
    parts["hv_terminal_lid"] = (hv_lid, RHO_AL6061, "HV Terminal Box")

    # 3x M10 Copper Busbar Studs inside box
    studs = None
    for sx in (-34.0, 0.0, 34.0):
        st = bd.Solid.make_cylinder(5.0, 33.0, bd.Plane.XZ.offset(-182.0)).translate((sx, 0.0, 105.0))
        studs = st if studs is None else studs.fuse(st)
    parts["hv_copper_busbar_studs"] = (studs, RHO_CU, "HV Terminal Box")

    # 7. Copper End-Winding Space-Claim Rings (DE & NDE — already counted in active core 64.911 kg!)
    parts["ew_spaceclaim_de"] = (_cyl_z(d["ew_r_out"], -d["ew_len"], 0.0, d["ew_r_in"]), RHO_CU, "Active-Core Space Claim")
    parts["ew_spaceclaim_nde"] = (_cyl_z(d["ew_r_out"], L, L + d["ew_len"], d["ew_r_in"]), RHO_CU, "Active-Core Space Claim")

    return parts


def _build_active_core_preview(p: V5P2Params) -> Tuple[bd.Solid, bd.Solid]:
    """Quick clean preview of v5.2 rotor & stator core for the 90-deg cutaway STL ONLY."""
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

    rotor = _cyl_z(p.R_ro, 0.0, p.L_stack, p.R_sh)
    cavs = []
    for pole in range(p.poles):
        for mp in build_rotor_pole_parts(p, pole * 45.0):
            cavs.append(bd.extrude(_p2f(mp.cav_poly), amount=p.L_stack + 2.0, dir=(0, 0, 1)).translate((0, 0, -1)))
    rotor = rotor.cut(bd.Compound(children=cavs))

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


def _compute_engineering_checks(p: V5P2Params, em: Dict, d: Dict[str, float]) -> Dict:
    """Exact catalog bearing n*dm, L10h life, and EN24 spline torsional SF."""
    T_pk = em["sweep_6step_5280rpm"]["avg_T_vw_Nm"]   # 381.07 Nm
    P_pk_kW = T_pk * (2 * math.pi * 5280.0 / 60.0) * 1e-3
    rpm_nom = 11700.0
    rpm_ov = 14040.0

    # Bearing n*dm speed factor & ISO 281 L10h (illustrative radial gear-reaction load at 100 kW / 4000 rpm: F_r = 2.8 kN DE, 0.9 kN NDE)
    def _brg_calc(spec, Fr_N):
        dm = 0.5 * (spec["d_mm"] + spec["D_mm"])
        ndm_ov = rpm_ov * dm
        ndm_nom = rpm_nom * dm
        L10_rev = (spec["C_dyn_N"] / max(Fr_N, 1.0)) ** 3.0 * 1e6
        L10h_4k = L10_rev / (60.0 * 4000.0)
        return {
            **spec, "dm_mm": dm, "ndm_11700rpm": ndm_nom, "ndm_14040rpm": ndm_ov,
            "passes_ndm_limit": bool(ndm_ov < spec["ndm_limit_oil_hybrid"]),
            "assumed_cont_Fr_N": Fr_N, "L10h_at_4000rpm_cont": float(L10h_4k),
        }

    brg_de_c = _brg_calc(BEARING_DE, 2800.0)
    brg_nde_c = _brg_calc(BEARING_NDE, 900.0)

    # EN24 DIN 5480 W36x1.5x22 solid spline torsional check at 381.07 Nm peak
    d_root_m = 2.0 * d["r_spline_root"] * 1e-3
    tau_spline_MPa = (16.0 * T_pk / (math.pi * d_root_m ** 3)) * 1e-6
    sf_spline_yield = EN24_TAU_YIELD_MPA / tau_spline_MPa

    # Also hollow shaft active-core section (OD 44 / ID 14 mm) torsional shear check
    ro_m, ri_m = d["R_sh"] * 1e-3, d["r_oil"] * 1e-3
    J_hol = 0.5 * math.pi * (ro_m ** 4 - ri_m ** 4)
    tau_hol_MPa = (T_pk * ro_m / J_hol) * 1e-6
    sf_hol_yield = EN24_TAU_YIELD_MPA / tau_hol_MPa

    return {
        "T_peak_Nm": float(T_pk),
        "P_peak_kW": float(P_pk_kW),
        "bearing_de": brg_de_c,
        "bearing_nde": brg_nde_c,
        "spline_en24": {
            "spec": "DIN 5480 W36x1.5x22 (solid EN24 section, Z=[-114,-74] mm)",
            "d_root_mm": float(2 * d["r_spline_root"]),
            "tau_peak_MPa": float(tau_spline_MPa),
            "tau_yield_EN24_MPa": float(EN24_TAU_YIELD_MPA),
            "sf_yield": float(sf_spline_yield),
            "passes_sf_ge_3": bool(sf_spline_yield >= 3.0),
        },
        "hollow_shaft_active_torsion": {
            "od_id_mm": [44.0, 14.0],
            "tau_peak_MPa": float(tau_hol_MPa),
            "sf_yield": float(sf_hol_yield),
            "passes_sf_ge_3": bool(sf_hol_yield >= 3.0),
        },
    }


def main():
    t0 = time.time()
    p, em, th, cad_v52 = _load_frozen_v5p2()
    d = _build_layout_dims(p)
    print("[v6.0 CAD] Building parametric mechanical packaging around frozen v5.2 active core...", flush=True)
    parts = _build_packaging_solids(d)

    # Mass & volume breakdown (ZERO double-counting of active shaft 2.253 kg & end-windings!)
    vol_mm3 = {}
    mass_kg = {}
    for name, (sol, rho, cat) in parts.items():
        v = float(sol.volume)
        vol_mm3[name] = v
        # Catalog masses override envelope rings for bearings
        if name == "bearing_de_6208_hyb":
            m = BEARING_DE["catalog_mass_kg"]
        elif name == "bearing_nde_6008_hyb":
            m = BEARING_NDE["catalog_mass_kg"]
        else:
            m = v * 1e-9 * rho
        mass_kg[name] = m

    active_core_kg = float(th["mass_breakdown"]["total_active_mass_kg"])       # 64.911 kg
    active_shaft_slice_kg = float(th["mass_breakdown"]["hollow_shaft_active_kg"])  # 2.253 kg (already in active_core_kg!)
    fastener_oring_allowance_kg = 0.420  # 24x M8 SHCS + 4x M12 bolts + 4x EPDM O-rings + HV lid gasket/glands

    pkg_added_kg = (
        sum(m for k, m in mass_kg.items() if k not in ("ew_spaceclaim_de", "ew_spaceclaim_nde", "extended_hollow_shaft_en24"))
        + (mass_kg["extended_hollow_shaft_en24"] - active_shaft_slice_kg)
        + fastener_oring_allowance_kg
    )
    total_dry_mass_kg = active_core_kg + pkg_added_kg
    P_pk_kW = em["sweep_6step_5280rpm"]["avg_T_vw_Nm"] * (2 * math.pi * 5280.0 / 60.0) * 1e-3

    # Pairwise boolean intersection audit across ALL non-mating solids
    names = list(parts.keys())
    max_inter_mm3 = 0.0
    inter_hits = []
    # Quick bounding-box pre-filter before exact OCCT intersection for speed
    bbs = {n: parts[n][0].bounding_box() for n in names}
    checked_pairs = 0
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
            if iv > max_inter_mm3:
                max_inter_mm3 = iv
            if iv > 1e-3:
                inter_hits.append({"pair": [na, nb], "volume_mm3": iv})

    # Exact geometric clearances
    clearances = {
        "rotor_to_stator_airgap_mm": float(p.R_si - p.R_ro),
        "ew_to_endbell_axial_mm": float(d["z_hsg_nde"] - (d["L_stk"] + d["ew_len"])),
        "ew_to_housing_radial_mm": float(d["r_hsg_in"] - d["ew_r_out"]),
        "ew_to_rotor_radial_mm": float(d["ew_r_in"] - d["R_ro"]),
        "housing_inner_wall_mm": float(d["r_hsg_mid"] - d["r_hsg_in"]),
        "cooling_channel_depth_mm": float(d["r_ch_out"] - d["r_hsg_mid"]),
        "jacket_outer_wall_mm": float(d["r_jkt_out"] - d["r_ch_out"]),
        "nde_bearing_axial_float_mm": float(d["z_nde_eb_out"] - d["z_brg_nde1"]),
    }

    eng = _compute_engineering_checks(p, em, d)

    # Export 1: Full v6.0 packaging STEP (excl. end-winding space-claim rings so CAD stays pure mechanical, or include labeled compound!)
    # Include all v6.0 mechanical solids cleanly in exact v5p2_ipmsm.step coordinate frame
    step_solids = [sol for k, (sol, _, _) in parts.items() if not k.startswith("ew_spaceclaim_")]
    step_path = os.path.join(CAD_DIR, "v6p0_mechanical_packaging.step")
    bd.export_step(bd.Compound(children=step_solids), step_path)
    step_mb = os.path.getsize(step_path) / 1048576.0

    # Export 2: Clean 90-deg front cutaway STL (packaging + v5.2 rotor/stator preview, < 15 MB)
    st_prev, ro_prev = _build_active_core_preview(p)
    cut_box = bd.Solid.make_box(220.0, 240.0, 500.0, bd.Plane.XY.offset(-150.0)).translate((0.0, -240.0, 0.0))  # remove +X, -Y quadrant
    cut_sols = [sol.cut(cut_box) for k, (sol, _, _) in parts.items()]
    cut_sols += [st_prev.cut(cut_box), ro_prev.cut(cut_box)]
    stl_path = os.path.join(CAD_DIR, "v6p0_motor_cutaway.stl")
    bd.export_stl(bd.Compound(children=cut_sols), stl_path, tolerance=0.25, angular_tolerance=0.35)
    stl_mb = os.path.getsize(stl_path) / 1048576.0

    report = {
        "release": "v6.0",
        "coordinate_frame": "Exact match to cad/v5p2_ipmsm.step (Z=[0, 210.0] mm active stack, -Z=DE, +Z=NDE)",
        "frozen_v5p2_dims_mm": {
            "D_so": 2 * p.R_so, "D_si": 2 * p.R_si, "D_ro": 2 * p.R_ro,
            "D_sh": 2 * p.R_sh, "D_oil": 2 * p.r_bore, "L_stk": p.L_stack,
        },
        "layout_dims_mm": d,
        "volumes_mm3": vol_mm3,
        "part_masses_kg": mass_kg,
        "mass_summary": {
            "frozen_active_core_kg": active_core_kg,
            "active_shaft_slice_deducted_kg": active_shaft_slice_kg,
            "packaging_added_net_kg": float(pkg_added_kg),
            "fastener_oring_allowance_kg": fastener_oring_allowance_kg,
            "total_packaged_dry_mass_kg": float(total_dry_mass_kg),
            "gravimetric_power_density_kW_per_kg": float(P_pk_kW / total_dry_mass_kg),
        },
        "interference_audit": {
            "pairs_checked": checked_pairs,
            "max_intersection_volume_mm3": float(max_inter_mm3),
            "interference_hits": inter_hits,
            "passes_zero_interference": bool(len(inter_hits) == 0 and max_inter_mm3 <= 1e-3),
        },
        "clearances_mm": clearances,
        "engineering_checks": eng,
        "exports": {
            "packaging_step": "cad/v6p0_mechanical_packaging.step",
            "packaging_step_MB": float(step_mb),
            "passes_step_35MB": bool(step_mb < 35.0),
            "cutaway_stl": "cad/v6p0_motor_cutaway.stl",
            "cutaway_stl_MB": float(stl_mb),
            "passes_stl_15MB": bool(stl_mb < 15.0),
        },
        "runtime_s": float(time.time() - t0),
    }
    rep_path = os.path.join(CAD_DIR, "v6p0_cad_report.json")
    json.dump(report, open(rep_path, "w", encoding="utf-8"), indent=2)

    print(f"[v6.0 CAD DONE in {time.time() - t0:.1f} s]")
    print(f"  Active core: {active_core_kg:.3f} kg | Pkg added (net): {pkg_added_kg:.3f} kg | Total dry mass: {total_dry_mass_kg:.3f} kg ({P_pk_kW / total_dry_mass_kg:.2f} kW/kg)")
    print(f"  Interference: {checked_pairs} pairs checked, max={max_inter_mm3:.6f} mm^3, hits={len(inter_hits)}")
    print(f"  Exports: STEP={step_mb:.2f} MB | Cutaway STL={stl_mb:.2f} MB")
    print(f"  Bearings @ 14,040 rpm: DE 6208-HYB n*dm={eng['bearing_de']['ndm_14040rpm']:,.0f} (L10h={eng['bearing_de']['L10h_at_4000rpm_cont']:,.0f} h) | NDE 6008-HYB n*dm={eng['bearing_nde']['ndm_14040rpm']:,.0f}")
    print(f"  EN24 Spline @ 381.07 Nm: tau={eng['spline_en24']['tau_peak_MPa']:.1f} MPa, SF={eng['spline_en24']['sf_yield']:.2f}")
    if inter_hits:
        for h in inter_hits:
            print("  INTERFERENCE HIT:", h)


if __name__ == "__main__":
    main()
