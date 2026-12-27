"""
generate_v6p0_drawings.py — Production 2D Wire-EDM Lamination DXFs
(from exact v5_geometry.py curves) + Dimensioned 2D Axial Assembly
Cross-Section Blueprint (from cad/v6p0_cad_report.json).

Outputs:
  - cad/drawings/v5p2_stator_lamination_48slot.dxf
  - cad/drawings/v5p2_rotor_lamination_8pole_doubleV.dxf
  - cad/drawings/v6p0_assembly_section.png
"""

from __future__ import annotations

import json
import math
import os
import sys

import ezdxf
import numpy as np
from shapely.geometry import Polygon as ShpPoly
from shapely.ops import unary_union as shp_union
from shapely.affinity import rotate as shp_rot

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PY_DIR = os.path.join(REPO_ROOT, "simulation", "python_fem")
CAD_DIR = os.path.join(REPO_ROOT, "cad")
DRAW_DIR = os.path.join(CAD_DIR, "drawings")
RESULTS_DIR = os.path.join(REPO_ROOT, "docs", "results_json")
if PY_DIR not in sys.path:
    sys.path.insert(0, PY_DIR)

from v5p2_config import V5P2Params, check_and_tune_v5p2
from v5_geometry import build_rotor_pole_parts


def _load_p() -> V5P2Params:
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
    p, _ = check_and_tune_v5p2(p)
    return p


def _new_mm_dxf():
    doc = ezdxf.new("R2010")
    doc.header["$INSUNITS"] = 4  # millimeters
    doc.header["$MEASUREMENT"] = 1  # metric
    return doc


def _add_closed_poly(msp, poly: ShpPoly, layer: str):
    coords = list(poly.exterior.coords)[:-1]
    pts = [(float(x), float(y)) for x, y in coords]
    msp.add_lwpolyline(pts, close=True, dxfattribs={"layer": layer})


def export_stator_dxf(p: V5P2Params, path: str) -> None:
    doc = _new_mm_dxf()
    msp = doc.modelspace()
    doc.layers.add("OUTER_PROFILE", color=7)       # white/black
    doc.layers.add("INNER_BORE_SLOTS", color=5)    # blue (wire-EDM cut)
    doc.layers.add("DATUM_AXES", color=1, linetype="CENTER")
    doc.layers.add("ANNOTATIONS", color=3)

    # Exact stator OD circle
    msp.add_circle((0.0, 0.0), p.R_so, dxfattribs={"layer": "OUTER_PROFILE"})

    # Exact single unified inner bore + 48-slot closed wire-EDM contour!
    R_tt = p.R_si + p.tip_depth
    R_bot = p.R_so - p.yoke
    hop = 0.5 * p.slot_opening
    htw = 0.5 * p.tooth_width
    ah = math.pi / p.Q
    sa, ca = math.sin(ah), math.cos(ah)
    x_oi, x_oo = math.sqrt(p.R_si ** 2 - hop ** 2), math.sqrt(R_tt ** 2 - hop ** 2)
    def _fl(rv, sgn):
        t = math.sqrt(rv * rv - htw * htw)
        return (htw * sa + t * ca, sgn * (-htw * ca + t * sa))
    bu, bl, tu, tl = _fl(R_bot, 1), _fl(R_bot, -1), _fl(R_tt, 1), _fl(R_tt, -1)
    main_hi = ShpPoly(
        [(R_bot * math.cos(a), R_bot * math.sin(a)) for a in np.linspace(math.atan2(bl[1], bl[0]), math.atan2(bu[1], bu[0]), 24)]
        + [(R_tt * math.cos(a), R_tt * math.sin(a)) for a in np.linspace(math.atan2(tu[1], tu[0]), math.atan2(tl[1], tl[0]), 24)]
    )
    cut_hi = shp_union([main_hi, ShpPoly([(x_oo + 0.5, -hop), (x_oo + 0.5, hop), (x_oi - 0.5, hop), (x_oi - 0.5, -hop)])])
    bore_disk = ShpPoly([(p.R_si * math.cos(a), p.R_si * math.sin(a)) for a in np.linspace(0, 2 * math.pi, 360, endpoint=False)])
    slots = [shp_rot(cut_hi, math.degrees((k + 0.5) * 2 * math.pi / p.Q), origin=(0, 0)) for k in range(p.Q)]
    inner_void = shp_union([bore_disk] + slots)
    _add_closed_poly(msp, inner_void, "INNER_BORE_SLOTS")

    # Center datum axes
    lim = p.R_so + 16.0
    msp.add_line((-lim, 0.0), (lim, 0.0), dxfattribs={"layer": "DATUM_AXES"})
    msp.add_line((0.0, -lim), (0.0, lim), dxfattribs={"layer": "DATUM_AXES"})

    # Title block note in mm coordinates
    notes = [
        "v5.2 / v6.0 STATOR LAMINATION — 48 SLOT / 8 POLE (MM, 1:1)",
        f"OD={2*p.R_so:.1f}  BORE={2*p.R_si:.1f}  YOKE={p.yoke:.1f}  SLOT={p.main_slot_depth:.1f}  TIP={p.tip_depth:.1f}  TOOTH={p.tooth_width:.1f}  OPEN={p.slot_opening:.1f} mm",
        "MATERIAL: 0.27 mm Indian HS CRNO (3.0-3.2 wt% Si), k_stk=0.96, L_stack=210.0 mm",
        "TOL: Slot/bore +-0.02 mm (wire-EDM proto) | Concentricity <= 0.03 mm TIR",
    ]
    for i, txt in enumerate(notes):
        msp.add_text(txt, height=4.0 if i == 0 else 2.8, dxfattribs={"layer": "ANNOTATIONS"}).set_placement((-p.R_so, -p.R_so - 14.0 - i * 5.2))
    doc.saveas(path)


def export_rotor_dxf(p: V5P2Params, path: str) -> None:
    doc = _new_mm_dxf()
    msp = doc.modelspace()
    doc.layers.add("ROTOR_OD", color=7)
    doc.layers.add("SHAFT_BORE", color=5)
    doc.layers.add("CAVITIES_WIRE_EDM", color=1)    # red (48 pockets)
    doc.layers.add("MAGNET_REF", color=4)           # cyan (reference only, do NOT cut)
    doc.layers.add("DATUM_AXES", color=8, linetype="CENTER")
    doc.layers.add("ANNOTATIONS", color=3)

    msp.add_circle((0.0, 0.0), p.R_ro, dxfattribs={"layer": "ROTOR_OD"})
    msp.add_circle((0.0, 0.0), p.R_sh, dxfattribs={"layer": "SHAFT_BORE"})

    for pole in range(p.poles):
        for mp in build_rotor_pole_parts(p, pole * 45.0):
            _add_closed_poly(msp, mp.cav_poly, "CAVITIES_WIRE_EDM")
            _add_closed_poly(msp, mp.mag_poly, "MAGNET_REF")

    lim = p.R_ro + 14.0
    msp.add_line((-lim, 0.0), (lim, 0.0), dxfattribs={"layer": "DATUM_AXES"})
    msp.add_line((0.0, -lim), (0.0, lim), dxfattribs={"layer": "DATUM_AXES"})

    notes = [
        "v5.2 / v6.0 ROTOR LAMINATION — 8 POLE SPLIT-RIB DOUBLE-V (MM, 1:1, SOLID HUB)",
        f"OD={2*p.R_ro:.1f}  SHAFT_BORE={2*p.R_sh:.1f}  d_rib={p.rib_d1:.1f}/{p.rib_d2:.1f}  inter_rib={p.rib_inter1:.1f}  bridge={p.bridge1:.1f}  r_fillet={p.pocket_fillet:.1f} mm",
        "CLEARANCE: 0.40 mm total (0.20 mm/side) | L1_inter_relief=0.25 mm | 2-STEP SKEW: 2x 105.0 mm clocked 3.75 deg",
        "MATERIAL: 0.27 mm Indian HS CRNO >= 550 MPa yield, k_stk=0.96 | ZERO HUB HOLES | DO NOT CUT 'MAGNET_REF' LAYER",
    ]
    for i, txt in enumerate(notes):
        msp.add_text(txt, height=3.5 if i == 0 else 2.5, dxfattribs={"layer": "ANNOTATIONS"}).set_placement((-p.R_ro - 4.0, -p.R_ro - 12.0 - i * 4.5))
    doc.saveas(path)


def export_assembly_section_png(path: str) -> None:
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    rep = json.load(open(os.path.join(CAD_DIR, "v6p0_cad_report.json"), encoding="utf-8"))
    d = rep["layout_dims_mm"]
    ms = rep["mass_summary"]
    eng = rep["engineering_checks"]
    L = d["L_stk"]

    fig, ax = plt.subplots(figsize=(13.6, 6.8), dpi=170)

    def sym_rect(z0, z1, r0, r1, fc, ec="#0f172a", lw=0.7, hatch=None, alpha=1.0, lbl=None, only_top=False):
        kw = dict(fc=fc, ec=ec, lw=lw, hatch=hatch, alpha=alpha)
        ax.add_patch(Rectangle((z0, r0), z1 - z0, r1 - r0, label=lbl, **kw))
        if not only_top:
            ax.add_patch(Rectangle((z0, -r1), z1 - z0, r1 - r0, **kw))

    # Active core (stator, rotor, magnets ref band)
    sym_rect(0.0, L, d["R_si"], d["R_so"], "#64748b", hatch="///", alpha=0.88, lbl="Stator Core (CRNO, 232.8 OD)")
    sym_rect(0.0, L, d["R_sh"], d["R_ro"], "#94a3b8", hatch="\\\\\\", alpha=0.92, lbl="Rotor Core (Solid Hub, 152.0 OD)")
    sym_rect(0.0, L, 47.0, 69.0, "#dc2626", ec="#7f1d1d", lw=0.4, alpha=0.55, lbl="Magnet Zone (48× Zero Dy/Tb)")

    # End-winding space-claim rings (Cu)
    sym_rect(-d["ew_len"], 0.0, d["ew_r_in"], d["ew_r_out"], "#ea580c", ec="#7c2d12", lw=0.8, lbl="Cu End-Windings (30 mm/side)")
    sym_rect(L, L + d["ew_len"], d["ew_r_in"], d["ew_r_out"], "#ea580c", ec="#7c2d12", lw=0.8)

    # Inner stator housing + cooling jacket + 8 water-glycol channels
    sym_rect(d["z_hsg_de"], d["z_hsg_nde"], d["r_hsg_in"], d["r_hsg_mid"], "#cbd5e1", lbl="Al 6061-T6 Housing & End-Bells")
    sym_rect(d["z_hsg_de"], -22.0, d["r_hsg_mid"], d["r_flange_bolt"], "#cbd5e1")
    sym_rect(L + 22.0, d["z_hsg_nde"], d["r_hsg_mid"], d["r_flange_bolt"], "#cbd5e1")
    sym_rect(d["z_hsg_de"], -26.0, d["r_flange_bolt"], 165.0, "#cbd5e1", hatch="..")  # 4-pt flange ears
    sym_rect(d["z_jkt_de"], d["z_jkt_nde"], d["r_hsg_mid"], d["r_ch_out"], "#93c5fd", ec="#1d4ed8", lw=0.5, lbl="Cooling Channels (8× 18×6 mm)")
    # Solid Al lands between channels
    for z0 in [d["z_jkt_de"]] + [30.0 + i * 24.0 for i in range(7)] + [198.0]:
        z1 = 12.0 if z0 == d["z_jkt_de"] else (d["z_jkt_nde"] if z0 == 198.0 else z0 + 6.0)
        sym_rect(z0, z1, d["r_hsg_mid"], d["r_ch_out"], "#cbd5e1", lw=0.5)
    sym_rect(d["z_jkt_de"], d["z_jkt_nde"], d["r_ch_out"], d["r_jkt_out"], "#bfdbfe", ec="#1e3a8a", lw=0.8)

    # Twin O-ring markers (4x red dots each side)
    for zo in (2.75, 8.25, L - 8.25, L - 2.75):
        ax.plot([zo, zo], [d["r_ch_out"] - 1.2, -(d["r_ch_out"] - 1.2)], "o", color="#dc2626", ms=3.2, zorder=8)

    # DE & NDE End-bells
    sym_rect(d["z_de_eb_out"], d["z_de_eb_in"], 40.0, d["r_flange_bolt"], "#e2e8f0")
    sym_rect(d["z_de_eb_in"], d["z_de_eb_in"] + 7.0, d["r_hsg_in"] - 6.0, d["r_hsg_in"], "#e2e8f0")
    sym_rect(-70.0, d["z_de_eb_in"], 27.5, 56.0, "#e2e8f0")
    sym_rect(-74.0, -60.0, 74.0, 82.0, "#e2e8f0")  # gearbox pilot spigot
    sym_rect(d["z_nde_eb_in"], d["z_nde_eb_out"], 34.0, d["r_flange_bolt"], "#e2e8f0")
    sym_rect(d["z_nde_eb_in"] - 7.0, d["z_nde_eb_in"], d["r_hsg_in"] - 6.0, d["r_hsg_in"], "#e2e8f0")

    # Bearings + DE lip seal + NDE resolver + oil union
    sym_rect(d["z_brg_de0"], d["z_brg_de1"], 20.0, 40.0, "#facc15", ec="#854d0e", lw=1.0, lbl="Hybrid Bearings (DE 6208 / NDE 6008)")
    sym_rect(d["z_brg_nde0"], d["z_brg_nde1"], 20.0, 34.0, "#facc15", ec="#854d0e", lw=1.0)
    sym_rect(d["z_seal0"], d["z_seal1"], 20.0, 27.5, "#1e293b", lw=0.6)
    sym_rect(d["z_res_h0"], d["z_res_h1"], 34.0, 52.0, "#a7f3d0", ec="#065f46", lw=0.8, lbl="VR Resolver & Oil-Union Mount")
    sym_rect(d["z_oil_u0"], d["z_oil_u1"] + 12.0, 16.0, 34.0, "#99f6e4", ec="#0f766e", lw=0.8)

    # Extended hollow EN24 shaft + solid spline + oil bore
    sym_rect(d["z_sh_spline0"], d["z_sh_spline1"], 0.0, d["r_spline_nom"], "#475569", ec="#0f172a", lbl="EN24 Shaft (Ø14 Oil Bore / Ø36 Spline)")
    sym_rect(d["z_sh_de_j0"], d["z_oil_plug_de"], 0.0, 20.0, "#475569")
    sym_rect(d["z_oil_plug_de"], d["z_sh_de_sh0"], d["r_oil"], 20.0, "#475569")
    sym_rect(d["z_sh_de_sh0"], 0.0, d["r_oil"], 26.0, "#475569")
    sym_rect(0.0, L, d["r_oil"], d["R_sh"], "#475569")
    sym_rect(L, d["z_sh_nde_sh1"], d["r_oil"], 26.0, "#475569")
    sym_rect(d["z_sh_nde_sh1"], d["z_sh_nde_j1"], d["r_oil"], 20.0, "#475569")
    sym_rect(d["z_sh_nde_j1"], d["z_sh_oil_end"], d["r_oil"], 16.0, "#475569")
    sym_rect(d["z_res_t0"], d["z_res_t1"], 16.0, 25.0, "#334155")
    # Highlight central Ø14 oil bore in light blue
    ax.add_patch(Rectangle((d["z_oil_plug_de"], -d["r_oil"]), d["z_sh_oil_end"] + 14.0 - d["z_oil_plug_de"], 2 * d["r_oil"], fc="#e0f2fe", ec="none", zorder=2))

    # Top HV Terminal Box (+Y only!)
    ax.add_patch(Rectangle((55.0, d["r_jkt_out"]), 100.0, 55.6, fc="#cbd5e1", ec="#0f172a", lw=0.9))
    ax.add_patch(Rectangle((60.0, 149.0), 90.0, 43.0, fc="#f8fafc", ec="#475569", lw=0.6))
    for sx in (105.0,):
        ax.add_patch(Rectangle((sx - 5.0, 149.0), 10.0, 33.0, fc="#ea580c", ec="#7c2d12", lw=0.7))
    ax.text(105.0, 200.5, "3-Ph HV Terminal Box\n(3× M10 Cu + M25 Glands)", ha="center", va="bottom", fontsize=7.6, weight="bold")

    # Centerline & dimension arrows
    ax.axhline(0.0, color="#dc2626", ls="-.", lw=0.7, alpha=0.8)
    def dim_z(z0, z1, y, text):
        ax.annotate("", xy=(z1, y), xytext=(z0, y), arrowprops=dict(arrowstyle="<->", color="#0f172a", lw=0.9))
        ax.text(0.5 * (z0 + z1), y + (3.2 if y >= 0 else -3.5), text, ha="center", va="bottom" if y >= 0 else "top", fontsize=7.3, weight="bold")
    dim_z(0.0, L, -152.0, "L_stk = 210.0 mm")
    dim_z(d["z_hsg_de"], d["z_hsg_nde"], -176.0, "Housing = 294.0 mm")
    dim_z(d["z_sh_spline0"], d["z_sh_oil_end"], -200.0, "EN24 Shaft = 426.0 mm (DE Spline W36×1.5×22 → NDE Oil Union)")
    # Radial OD callout clearly to the right of NDE oil union
    ax.annotate("", xy=(336.0, d["r_jkt_out"]), xytext=(336.0, -d["r_jkt_out"]), arrowprops=dict(arrowstyle="<->", color="#1e3a8a", lw=1.0))
    ax.text(342.0, 0.0, f"Jacket OD\nØ{2*d['r_jkt_out']:.1f} mm", va="center", ha="left", fontsize=7.4, color="#1e3a8a", weight="bold")
    ax.text(d["z_sh_spline0"] + 20, -34.0, "DE Output\n(Solid Spline)", ha="center", va="top", fontsize=7.0, color="#0f172a")
    ax.text(d["z_res_h0"] + 24, 62.0, "NDE Resolver &\nRotary Oil Union", ha="center", va="bottom", fontsize=7.0, color="#065f46")

    # Summary spec box positioned cleanly BELOW dimension arrows
    box = (
        f"v6.0 Packaged Dry Mass: {ms['total_packaged_dry_mass_kg']:.2f} kg "
        f"(Active: {ms['frozen_active_core_kg']:.2f} kg | Pkg net: {ms['packaging_added_net_kg']:.2f} kg)  |  "
        f"Power Density (210.7 kW pk): {ms['gravimetric_power_density_kW_per_kg']:.2f} kW/kg\n"
        f"Interference Audit: {rep['interference_audit']['max_intersection_volume_mm3']:.3f} mm³ (0 hits / {rep['interference_audit']['pairs_checked']} pairs)  |  "
        f"DE 6208-HYB n·dm={eng['bearing_de']['ndm_14040rpm']:,.0f}  |  NDE 6008-HYB n·dm={eng['bearing_nde']['ndm_14040rpm']:,.0f}  |  "
        f"EN24 Spline SF={eng['spline_en24']['sf_yield']:.1f} @ 381.1 Nm"
    )
    ax.text(0.5, 0.015, box, transform=ax.transAxes, va="bottom", ha="center", fontsize=7.3, family="monospace",
            bbox=dict(boxstyle="round,pad=0.35", fc="#f8fafc", ec="#64748b", alpha=0.96))

    ax.set_xlim(-142.0, 412.0); ax.set_ylim(-268.0, 232.0); ax.set_aspect("equal")
    ax.set_xlabel("Axial Position Z (mm) — DE (−Z) to NDE (+Z)"); ax.set_ylabel("Radius R (mm)")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), fontsize=6.9, ncol=4, framealpha=0.95)
    ax.grid(True, alpha=0.22)
    fig.suptitle("v6.0 Full Mechanical Packaging — Axial Cross-Section Blueprint (Frozen v5.2 Active Core)", fontsize=11.0, weight="bold", y=0.975)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.935])
    fig.savefig(path, dpi=170)
    plt.close(fig)


def main():
    os.makedirs(DRAW_DIR, exist_ok=True)
    p = _load_p()
    st_dxf = os.path.join(DRAW_DIR, "v5p2_stator_lamination_48slot.dxf")
    ro_dxf = os.path.join(DRAW_DIR, "v5p2_rotor_lamination_8pole_doubleV.dxf")
    sec_png = os.path.join(DRAW_DIR, "v6p0_assembly_section.png")
    export_stator_dxf(p, st_dxf)
    export_rotor_dxf(p, ro_dxf)
    export_assembly_section_png(sec_png)
    for fp in (st_dxf, ro_dxf, sec_png):
        print(f"  Wrote {fp} ({os.path.getsize(fp):,} bytes)")


if __name__ == "__main__":
    main()
