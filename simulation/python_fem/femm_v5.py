"""
femm_v5.py — Independent FEMM 4.2 cross-verification model for the
v5 210 kW / 380 Nm HREE-Free Indian IPMSM.

Builds an exact, sliver-free 1-pole (45 deg) anti-periodic sector in [0, 45] deg:
  - Stator slots 0..5 lie strictly inside [0, 45] deg (sector rays 0 & 45 deg
    cut cleanly along tooth centerlines — ZERO clipped slots!).
  - Rotor pole d-axis sits at +22.5 deg (q-axes at 0 & 45 deg — ZERO clipped
    magnets or cavities!).
  - Exact synchronized 40-point CRNO 0.27 mm B-H curve + 150 C NdPrFeB magnet
    properties + 1000.0 mm reference depth scaling (scaled by L_stack / 1000.0).
  - Native FEMM 4.2 anti-periodic boundary pairs (bdryformat = 5) on matched
    radial segments at theta = 0 deg and theta = 45 deg.

Execution modes:
  - `--dry-run`: writes Lua script & dry-run JSON without launching FEMM.
  - `--solve`: executes genuine FEMM 4.2 via `femm.exe -lua-script=... -windowhide`.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import time
from typing import Dict, List, Tuple

import numpy as np

from v5_common import V5Params, CRNOMaterial, build_winding_layout
from v5_geometry import check_and_tune_geometry, build_stator_slot, build_rotor_pole_parts
from v5_em_solver import dq_to_abc, abc_to_dq


def _lua_lit(val) -> str:
    if isinstance(val, str):
        return '"' + val.replace("\\", "\\\\").replace('"', '\\"') + '"'
    if isinstance(val, bool):
        return "1" if val else "0"
    if isinstance(val, int):
        return str(val)
    return f"{float(val):.10g}"


def _rot(pt: Tuple[float, float], ang_rad: float) -> Tuple[float, float]:
    c, s = math.cos(ang_rad), math.sin(ang_rad)
    return (pt[0] * c - pt[1] * s, pt[0] * s + pt[1] * c)


def _emit_poly_lua(lines: List[str], poly, label_name: str, group_id: int, mag_dir_deg: float = 0.0,
                   mesh_size: float = 0.0, simplify_tol: float = 0.06) -> None:
    p_s = poly.simplify(simplify_tol, preserve_topology=True)
    coords = list(p_s.exterior.coords)[:-1]
    pts = [(float(x), float(y)) for x, y in coords]
    clean = [pts[0]]
    for q in pts[1:]:
        if math.hypot(q[0] - clean[-1][0], q[1] - clean[-1][1]) > 0.02:
            clean.append(q)
    if math.hypot(clean[0][0] - clean[-1][0], clean[0][1] - clean[-1][1]) <= 0.02:
        clean.pop()
    n = len(clean)
    for x, y in clean:
        lines.append(f"mi_addnode({x:.5f}, {y:.5f})")
    for i in range(n):
        x0, y0 = clean[i]
        x1, y1 = clean[(i + 1) % n]
        lines.append(f"mi_addsegment({x0:.5f}, {y0:.5f}, {x1:.5f}, {y1:.5f})")
    rpt = p_s.representative_point()
    automesh = 0 if mesh_size > 0 else 1
    lines.append(f"mi_addblocklabel({rpt.x:.5f}, {rpt.y:.5f})")
    lines.append(f"mi_selectlabel({rpt.x:.5f}, {rpt.y:.5f})")
    lines.append(f"mi_setblockprop({_lua_lit(label_name)}, {automesh}, {mesh_size:.3f}, \"\", {mag_dir_deg:.6f}, {group_id}, 0)")
    lines.append("mi_clearselected()")


def generate_femm_lua_1pole(
    p: V5Params,
    out_dir: str,
    cases: List[Tuple[str, float, float]],
    theta_e_rad: float,
    T_mag_C: float = 150.0,
) -> Tuple[str, str]:
    """Generate sliver-free 1-pole [0, 45] deg anti-periodic FEMM 4.2 Lua script."""
    crno = CRNOMaterial()
    bh_pairs = crno.export_femm_bh_pairs(n_pts=40)
    winding = build_winding_layout(p)

    fem_file = os.path.join(out_dir, "v5_ipmsm.fem").replace("\\", "/")
    lua_file = os.path.join(out_dir, "v5_femm_run.lua")
    out_txt = os.path.join(out_dir, "_femm_v5_raw.txt").replace("\\", "/")

    # Remove duplicate r_mid arc (not needed by mo_getb) -> single clean airgap [R_ro, R_si]!
    r_mid = 0.5 * (p.R_ro + p.R_si)
    radii = [p.r_bore, p.R_sh, p.R_ro, p.R_si, p.R_so]
    a45 = math.radians(45.0)

    L: List[str] = [
        "-- Auto-generated 1-pole (45 deg) anti-periodic FEMM 4.2 cross-check",
        "-- Reference depth = 1000.0 mm (full-machine torque = 8 * T_1000 * L_stack/1000)",
        "newdocument(0)",
        "mi_probdef(0, \"millimeters\", \"planar\", 1e-8, 1000.0, 30, 0)",
        "mi_addmaterial(\"Air\", 1, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0)",
        f"mi_addmaterial(\"Copper_Slot\", 1, 1, 0, 0, 0, 0, 0, {p.fill:.6f}, 0, 0, 0)",
        f"mi_addmaterial(\"CRNO_0p27\", 1, 1, 0, 0, 0, 0, 0, {p.k_stk:.6f}, 0, 0, 0)",
    ]
    for b_val, h_val in bh_pairs:
        L.append(f"mi_addbhpoint(\"CRNO_0p27\", {b_val:.8f}, {h_val:.4f})")

    hc_mag = p.Br(T_mag_C) / (4.0e-7 * math.pi * p.recoil_mu_r)
    L.append(f"mi_addmaterial(\"NdPrFeB_150C\", {p.recoil_mu_r:.6f}, {p.recoil_mu_r:.6f}, {hc_mag:.4f}, 0, 0, 0, 0, 1, 0, 0, 0)")
    L.append("mi_addboundprop(\"A_zero\", 0, 0, 0, 0, 0, 0, 0, 0, 0)")
    L.append("mi_addcircprop(\"PhaseA\", 0, 1)")
    L.append("mi_addcircprop(\"PhaseB\", 0, 1)")
    L.append("mi_addcircprop(\"PhaseC\", 0, 1)")

    # Anti-periodic boundary props (bdryformat=5) for each of the 5 radial strips!
    for i in range(len(radii) - 1):
        L.append(f"mi_addboundprop(\"AP{i}\", 0, 0, 0, 0, 0, 0, 0, 0, 5)")

    # Radial nodes & anti-periodic boundary segments at 0 deg and 45 deg
    # (full 12-digit precision + explicit elementsize/automesh=0 per FEMM AP rule!)
    ap_esz = [3.0, 2.5, 0.50, 3.0]
    for r in radii:
        L.append(f"mi_addnode({r:.12f}, 0)")
        p45 = _rot((r, 0.0), a45)
        L.append(f"mi_addnode({p45[0]:.12f}, {p45[1]:.12f})")

    for i in range(len(radii) - 1):
        r0, r1 = radii[i], radii[i + 1]
        rm = 0.5 * (r0 + r1)
        esz = ap_esz[i]
        # 0 deg ray
        L.append(f"mi_addsegment({r0:.12f}, 0, {r1:.12f}, 0)")
        L.append(f"mi_selectsegment({rm:.12f}, 0)")
        L.append(f"mi_setsegmentprop(\"AP{i}\", {esz:.3f}, 0, 0, 0)")
        L.append("mi_clearselected()")
        # 45 deg ray
        pa, pb = _rot((r0, 0.0), a45), _rot((r1, 0.0), a45)
        pm = _rot((rm, 0.0), a45)
        L.append(f"mi_addsegment({pa[0]:.12f}, {pa[1]:.12f}, {pb[0]:.12f}, {pb[1]:.12f})")
        L.append(f"mi_selectsegment({pm[0]:.12f}, {pm[1]:.12f})")
        L.append(f"mi_setsegmentprop(\"AP{i}\", {esz:.3f}, 0, 0, 0)")
        L.append("mi_clearselected()")

    # Circular arcs for r_bore, R_sh, R_ro, R_so (skip R_si — drawn cleanly via slot openings + tooth tips!)
    for r, bc, sd in [(p.r_bore, "", 5.0), (p.R_sh, "", 4.0), (p.R_ro, "", 1.5), (p.R_so, "A_zero", 3.0)]:
        p45 = _rot((r, 0.0), a45)
        L.append(f"mi_addarc({r:.12f}, 0, {p45[0]:.12f}, {p45[1]:.12f}, 45, {sd:.2f})")
        if bc:
            pm = _rot((r, 0.0), 0.5 * a45)
            L.append(f"mi_selectarcsegment({pm[0]:.12f}, {pm[1]:.12f})")
            L.append(f"mi_setarcsegmentprop({sd:.2f}, {_lua_lit(bc)}, 0, 0)")
            L.append("mi_clearselected()")

    # 6 Stator slots (k=0..5) strictly inside [0, 45] deg with exact shared R_si arcs!
    R_tip_top = p.R_si + p.tip_depth
    R_bot = p.R_so - p.yoke
    half_tw = 0.5 * p.tooth_width
    half_op = 0.5 * p.slot_opening
    alpha_s = 2.0 * math.pi / p.Q
    a_half = 0.5 * alpha_s
    sin_a, cos_a = math.sin(a_half), math.cos(a_half)

    def _flank_loc(r: float, sgn: float):
        t = math.sqrt(r * r - half_tw * half_tw)
        return (half_tw * sin_a + t * cos_a, sgn * (-half_tw * cos_a + t * sin_a))

    s0_ref = build_stator_slot(p, 0)
    R_split = max(math.hypot(x, y) for x, y in s0_ref.top_layer_poly.exterior.coords)
    x_oi = math.sqrt(p.R_si ** 2 - half_op ** 2)
    x_oo = math.sqrt(R_tip_top ** 2 - half_op ** 2)
    p_oi_l0, p_oi_u0 = (x_oi, -half_op), (x_oi, +half_op)
    p_oo_l0, p_oo_u0 = (x_oo, -half_op), (x_oo, +half_op)
    p_tl0, p_tu0 = _flank_loc(R_tip_top, -1.0), _flank_loc(R_tip_top, +1.0)
    p_ml0, p_mu0 = _flank_loc(R_split, -1.0), _flank_loc(R_split, +1.0)
    p_bl0, p_bu0 = _flank_loc(R_bot, -1.0), _flank_loc(R_bot, +1.0)

    def _seg(a, b):
        L.append(f"mi_addsegment({a[0]:.12f}, {a[1]:.12f}, {b[0]:.12f}, {b[1]:.12f})")

    def _arc(a, b, sd=1.5):
        da = math.degrees(math.atan2(b[1], b[0]) - math.atan2(a[1], a[0])) % 360.0
        L.append(f"mi_addarc({a[0]:.12f}, {a[1]:.12f}, {b[0]:.12f}, {b[1]:.12f}, {da:.8f}, {sd:.2f})")

    def _lbl(pt, mat, msz, circ, grp, turns):
        L.append(f"mi_addblocklabel({pt[0]:.5f}, {pt[1]:.5f})")
        L.append(f"mi_selectlabel({pt[0]:.5f}, {pt[1]:.5f})")
        L.append(f"mi_setblockprop({_lua_lit(mat)}, 0, {msz:.3f}, {_lua_lit(circ)}, 0, {grp}, {turns})")
        L.append("mi_clearselected()")

    # Pass 1: create ALL slot nodes FIRST (prevents FEMM mi_addarc from snapping to nearest node!)
    slot_pts = []
    for k in range(6):
        th = (k + 0.5) * alpha_s
        pts_k = (
            _rot(p_oi_l0, th), _rot(p_oi_u0, th),
            _rot(p_oo_l0, th), _rot(p_oo_u0, th),
            _rot(p_tl0, th), _rot(p_tu0, th),
            _rot(p_ml0, th), _rot(p_mu0, th),
            _rot(p_bl0, th), _rot(p_bu0, th),
        )
        for pt in pts_k:
            L.append(f"mi_addnode({pt[0]:.12f}, {pt[1]:.12f})")
        slot_pts.append((th, pts_k))

    # Pass 2: connect ALL segments, arcs, and block labels cleanly!
    _arc((p.R_si, 0.0), slot_pts[0][1][0], 1.5)
    for k, (th, pts_k) in enumerate(slot_pts):
        p_oi_l, p_oi_u, p_oo_l, p_oo_u, p_tl, p_tu, p_ml, p_mu, p_bl, p_bu = pts_k
        _seg(p_oi_l, p_oo_l); _seg(p_oi_u, p_oo_u); _arc(p_oi_l, p_oi_u, 1.2)
        _seg(p_oo_l, p_tl); _seg(p_oo_u, p_tu); _arc(p_oo_l, p_oo_u, 1.2)
        _seg(p_tl, p_ml); _seg(p_tu, p_mu)
        _seg(p_ml, p_bl); _seg(p_mu, p_bu)
        _arc(p_ml, p_mu, 1.5); _arc(p_bl, p_bu, 1.5)
        if k < 5:
            _arc(p_oi_u, slot_pts[k + 1][1][0], 1.5)
        else:
            _arc(p_oi_u, _rot((p.R_si, 0.0), a45), 1.5)
        ph_t, s_t = winding["top_layer"][k]
        ph_b, s_b = winding["bot_layer"][k]
        _lbl(_rot((0.5 * (p.R_si + R_tip_top), 0.0), th), "Air", 1.0, "", 11, 0)
        _lbl(_rot((0.5 * (R_tip_top + R_split), 0.0), th), "Copper_Slot", 2.5, f"Phase{ph_t}", 10, int(s_t * p.N_coil))
        _lbl(_rot((0.5 * (R_split + R_bot), 0.0), th), "Copper_Slot", 2.5, f"Phase{ph_b}", 10, int(s_b * p.N_coil))

    # Rotor pole centered at +22.5 deg (ZERO intersection with 0 & 45 deg boundaries!)
    # Place each cavity "Air" label strictly inside the >=1.5 mm outer end air-pocket relief
    # (NEVER at cav_poly.representative_point(), which lies inside the magnet!)
    for mp in build_rotor_pole_parts(p, 22.5):
        p_cav = mp.cav_poly.simplify(0.06, preserve_topology=True)
        c_coords = list(p_cav.exterior.coords)[:-1]
        c_clean = [c_coords[0]]
        for q in c_coords[1:]:
            if math.hypot(q[0] - c_clean[-1][0], q[1] - c_clean[-1][1]) > 0.02:
                c_clean.append(q)
        if math.hypot(c_clean[0][0] - c_clean[-1][0], c_clean[0][1] - c_clean[-1][1]) <= 0.02:
            c_clean.pop()
        for x, y in c_clean:
            L.append(f"mi_addnode({x:.6f}, {y:.6f})")
        for i in range(len(c_clean)):
            x0, y0 = c_clean[i]
            x1, y1 = c_clean[(i + 1) % len(c_clean)]
            L.append(f"mi_addsegment({x0:.6f}, {y0:.6f}, {x1:.6f}, {y1:.6f})")
        # Safe point inside the air relief pocket: cav_poly.difference(mag_poly).representative_point()!
        air_gap_poly = mp.cav_poly.difference(mp.mag_poly.buffer(0.05))
        if air_gap_poly.geom_type == "MultiPolygon":
            air_gap_poly = max(air_gap_poly.geoms, key=lambda g: g.area)
        rpt_air = air_gap_poly.representative_point()
        L.append(f"mi_addblocklabel({rpt_air.x:.6f}, {rpt_air.y:.6f})")
        L.append(f"mi_selectlabel({rpt_air.x:.6f}, {rpt_air.y:.6f})")
        L.append("mi_setblockprop(\"Air\", 0, 1.200, \"\", 0, 20, 0)")
        L.append("mi_clearselected()")

        nx, ny = mp.n_vec
        mdir = math.degrees(math.atan2(ny, nx))
        _emit_poly_lua(L, mp.mag_poly, "NdPrFeB_150C", 21, mdir, 1.2, simplify_tol=0.02)

    # Core & airgap block labels (all safely inside [0, 45] deg!)
    _lbl(_rot((0.5 * (p.r_bore + p.R_sh), 0.0), math.radians(22.5)), "CRNO_0p27", 2.5, "", 2, 0)
    _lbl(_rot((70.0, 0.0), math.radians(2.5)), "CRNO_0p27", 1.8, "", 2, 0)
    _lbl(_rot((0.5 * (p.R_ro + p.R_si), 0.0), math.radians(22.5)), "Air", 0.45, "", 3, 0)
    _lbl(_rot((p.R_so - 0.5 * p.yoke, 0.0), math.radians(22.5)), "CRNO_0p27", 2.5, "", 4, 0)

    L.append("mi_smartmesh(0)")
    L.append(f"mi_saveas({_lua_lit(fem_file)})")
    L.append(f"fout = openfile({_lua_lit(out_txt)}, \"w\")")

    for label, id_A, iq_A in cases:
        ia, ib, ic = dq_to_abc(id_A, iq_A, theta_e_rad)
        L.extend([
            f"mi_modifycircprop(\"PhaseA\", 1, {ia / p.paths:.8f})",
            f"mi_modifycircprop(\"PhaseB\", 1, {ib / p.paths:.8f})",
            f"mi_modifycircprop(\"PhaseC\", 1, {ic / p.paths:.8f})",
            "mi_createmesh()",
            f"mi_saveas({_lua_lit(fem_file)})",
            "mi_analyze(1)",
            "mi_loadsolution()",
            "mo_groupselectblock(2)",
            "mo_groupselectblock(20)",
            "mo_groupselectblock(21)",
            "T1000_1p = mo_blockintegral(22)",
            "mo_clearblock()",
            "iA, vA, psiA = mo_getcircuitproperties(\"PhaseA\")",
            "iB, vB, psiB = mo_getcircuitproperties(\"PhaseB\")",
            "iC, vC, psiC = mo_getcircuitproperties(\"PhaseC\")",
            "bmax = 0",
            "bsum = 0",
            "npts = 91",
            "for k = 0, npts - 1 do",
            "  ang = (45.0 * k / (npts - 1)) * 3.141592653589793 / 180.0",
            f"  bx, by = mo_getb({r_mid:.4f} * cos(ang), {r_mid:.4f} * sin(ang))",
            "  bm = sqrt(bx*bx + by*by)",
            "  if bm > bmax then bmax = bm end",
            "  bsum = bsum + bm",
            "end",
            "bmean = bsum / npts",
            f"write(fout, format(\"%s %.12g %.12g %.12g %.12g %.12g %.12g\\n\", {_lua_lit(label)}, T1000_1p, psiA, psiB, psiC, bmax, bmean))",
            "mo_close()",
        ])
    L.extend(["closefile(fout)", "quit()"])
    with open(lua_file, "w", encoding="utf-8") as f:
        f.write("\n".join(L) + "\n")
    return lua_file, out_txt


def build_and_optionally_solve_femm(
    p: V5Params,
    out_dir: str = ".",
    do_solve: bool = False,
    i_dq_5280: Tuple[float, float] = (-600.0, 600.0),
    theta_d0_mech_deg: float = -18.748,
    T_mag_C: float = 150.0,
    femm_root: str = os.environ.get("FEMM_BIN", r"C:\femm42\bin"),
) -> Dict:
    p, geom_rep = check_and_tune_geometry(p)
    # In this 1-pole mesh, rotor d-axis is at +22.5 deg mech (equivalent to rotor_angle_mech_deg = 22.5!)
    theta_e_rad = p.p * math.radians(22.5 - theta_d0_mech_deg)
    cases = [
        ("open_circuit_150C", 0.0, 0.0),
        ("load_5280rpm", float(i_dq_5280[0]), float(i_dq_5280[1])),
    ]
    lua_file, out_txt = generate_femm_lua_1pole(p, out_dir, cases, theta_e_rad, T_mag_C=T_mag_C)

    summary = {
        "mode": "solve" if do_solve else "dry_run",
        "solver_backend": "FEMM 4.2 native Lua CLI (1-pole 45 deg anti-periodic, 1000 mm depth)",
        "lua_script": lua_file,
        "reference_depth_mm": 1000.0,
        "stack_scale_factor": float(p.L_stack / 1000.0),
        "L_stack_mm": float(p.L_stack),
        "Q_slots": p.Q,
        "poles": p.poles,
        "magnets_total": p.poles * 6,
        "N_coil": p.N_coil,
        "paths": p.paths,
        "N_series": p.N_series,
        "T_mag_C": float(T_mag_C),
        "Br_T": float(p.Br(T_mag_C)),
        "Hcj_kAm": float(p.Hcj(T_mag_C) / 1e3),
        "geometry_gates_pass": bool(geom_rep["all_gates_pass"]),
        "status": "NOT RUN" if not do_solve else "PENDING",
    }

    if not do_solve:
        with open(os.path.join(out_dir, "femm_v5_dryrun.json"), "w", encoding="utf-8") as f:
            json.dump(summary, f, indent=2)
        return summary

    femm_exe = os.path.join(femm_root, "femm.exe")
    if not os.path.exists(femm_exe):
        summary["status"] = "NOT RUN — FEMM 4.2 binary not found"
        with open(os.path.join(out_dir, "femm_v5_results.json"), "w", encoding="utf-8") as f:
            json.dump(summary, f, indent=2)
        return summary

    if os.path.exists(out_txt):
        os.remove(out_txt)
    t0 = time.time()
    proc = subprocess.run([femm_exe, f"-lua-script={lua_file}", "-windowhide"], cwd=out_dir, capture_output=True, text=True, timeout=180)
    if not os.path.exists(out_txt) or os.path.getsize(out_txt) == 0:
        summary["status"] = f"FAILED (rc={proc.returncode})"
        with open(os.path.join(out_dir, "femm_v5_results.json"), "w", encoding="utf-8") as f:
            json.dump(summary, f, indent=2)
        return summary

    scale = p.L_stack / 1000.0
    case_map = {c[0]: (c[1], c[2]) for c in cases}
    with open(out_txt, "r", encoding="utf-8") as f:
        rows = [ln.strip().split() for ln in f if ln.strip()]

    for parts in rows:
        lbl = parts[0]
        T1000_1p = float(parts[1])
        # Note: 1-pole has 2 coils/phase; 1 parallel path spans 2 poles -> multiply psi by (poles / paths) = 2!
        psi_mult = (p.poles / p.paths) * scale
        psi_a = float(parts[2]) * psi_mult
        psi_b = float(parts[3]) * psi_mult
        psi_c = float(parts[4]) * psi_mult
        bmax = float(parts[5])
        bmean = float(parts[6])
        psi_d, psi_q = abc_to_dq(psi_a, psi_b, psi_c, theta_e_rad)
        id_A, iq_A = case_map[lbl]
        T_scaled = T1000_1p * p.poles * scale
        T_dq = 1.5 * p.p * (psi_d * iq_A - psi_q * id_A)
        summary[lbl] = {
            "id_A": id_A,
            "iq_A": iq_A,
            "T_1000mm_1pole_Nm": T1000_1p,
            "T_1000mm_Nm": T1000_1p * p.poles,
            "T_scaled_Nm": T_scaled,
            "T_dq_scaled_Nm": T_dq,
            "psi_abc_scaled_Wb": [psi_a, psi_b, psi_c],
            "psi_d_scaled_Wb": psi_d,
            "psi_q_scaled_Wb": psi_q,
            "B_gap_peak_T": bmax,
            "B_gap_mean_T": bmean,
        }

    summary["status"] = "SOLVED"
    summary["fem_file"] = os.path.join(out_dir, "v5_ipmsm.fem")
    summary["runtime_s"] = float(time.time() - t0)
    if os.path.exists(out_txt):
        os.remove(out_txt)
    with open(os.path.join(out_dir, "femm_v5_results.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    return summary


def main():
    ap = argparse.ArgumentParser(description="FEMM 4.2 v5 IPMSM 1-pole cross-verification")
    grp = ap.add_mutually_exclusive_group()
    grp.add_argument("--dry-run", action="store_true")
    grp.add_argument("--solve", action="store_true")
    ap.add_argument("--out-dir", default=".")
    ap.add_argument("--id", type=float, default=None)
    ap.add_argument("--iq", type=float, default=None)
    args = ap.parse_args()

    em_path = os.path.join(args.out_dir, "v5_em_results.json")
    if os.path.exists(em_path):
        with open(em_path, "r", encoding="utf-8") as f:
            em = json.load(f)
        vk = set(V5Params.__dataclass_fields__.keys())
        p = V5Params(**{k: v for k, v in em["params"].items() if k in vk})
        op = em["operating_points"]["5280rpm_210kW_400V"]
        i_dq = (args.id if args.id is not None else op["id_A"], args.iq if args.iq is not None else op["iq_A"])
        th_d0 = em["d_axis_alignment"]["theta_d0_mech_deg"]
    else:
        p = V5Params()
        i_dq = (args.id if args.id is not None else -600.0, args.iq if args.iq is not None else 600.0)
        th_d0 = -18.748

    res = build_and_optionally_solve_femm(p, out_dir=args.out_dir, do_solve=bool(args.solve), i_dq_5280=i_dq, theta_d0_mech_deg=th_d0)
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
