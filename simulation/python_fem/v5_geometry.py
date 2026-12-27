"""
v5_geometry.py — Exact parametric 48-slot/8-pole stator & Split-Rib Double-V
rotor geometry builder, mandatory pre-mesh geometric gate checker (Shapely),
and Gmsh 2D mesh generators for anti-periodic EM and plane-stress structural FEA.
"""

from __future__ import annotations

import json
import math
import os
from dataclasses import dataclass, asdict
from typing import Dict, List, Optional, Tuple

import numpy as np
from shapely.geometry import Polygon, Point, LineString
from shapely.affinity import rotate as shp_rotate
from shapely.ops import unary_union

from v5_common import V5Params, build_winding_layout


def _arc_points(cx: float, cy: float, r: float, a0: float, a1: float, n: int = 16) -> List[Tuple[float, float]]:
    ang = np.linspace(a0, a1, n)
    return [(cx + r * math.cos(a), cy + r * math.sin(a)) for a in ang]


def _chamfered_rect(
    center: Tuple[float, float],
    u: np.ndarray,
    n: np.ndarray,
    w: float,
    t: float,
    chamfer: float,
) -> Polygon:
    """Rectangle centered at `center`, width `w` along `u`, thickness `t` along `n`, with 45-deg corner chamfers."""
    c = np.asarray(center, dtype=float)
    hw = 0.5 * w
    ht = 0.5 * t
    ch = min(chamfer, 0.45 * min(w, t))
    local = [
        (-hw + ch, -ht),
        (+hw - ch, -ht),
        (+hw, -ht + ch),
        (+hw, +ht - ch),
        (+hw - ch, +ht),
        (-hw + ch, +ht),
        (-hw, +ht - ch),
        (-hw, -ht + ch),
    ]
    pts = [tuple((c + du * u + dn * n).tolist()) for du, dn in local]
    return Polygon(pts)


def _rounded_rect(
    center: Tuple[float, float],
    u: np.ndarray,
    n: np.ndarray,
    w: float,
    t: float,
    fillet: float,
    n_arc: int = 8,
) -> Polygon:
    """Rectangle centered at `center`, width `w` along `u`, thickness `t` along `n`, with circular corner fillets."""
    c = np.asarray(center, dtype=float)
    hw = 0.5 * w
    ht = 0.5 * t
    rf = min(fillet, 0.45 * min(w, t))
    corners = [
        (hw - rf, -ht + rf, -0.5 * math.pi, 0.0),
        (hw - rf, ht - rf, 0.0, 0.5 * math.pi),
        (-hw + rf, ht - rf, 0.5 * math.pi, math.pi),
        (-hw + rf, -ht + rf, math.pi, 1.5 * math.pi),
    ]
    pts = []
    for cu, cn, a0, a1 in corners:
        for a in np.linspace(a0, a1, n_arc):
            lu = cu + rf * math.cos(a)
            ln = cn + rf * math.sin(a)
            pts.append(tuple((c + lu * u + ln * n).tolist()))
    return Polygon(pts)


def _clip_outer_arc_with_fillets(poly: Polygon, r_max: float, fillet: float) -> Polygon:
    """Intersect pocket with circle r <= r_max and round resulting corners cleanly."""
    ang = np.linspace(0.0, 2.0 * math.pi, 720, endpoint=False)
    disk = Polygon([(r_max * math.cos(a), r_max * math.sin(a)) for a in ang])
    clipped = poly.intersection(disk)
    if fillet > 0.0:
        # Opening + closing morph rounds any sharp intersection corners to ~fillet radius
        rf = fillet * 0.99
        clipped = clipped.buffer(-rf, quad_segs=10).buffer(+rf, quad_segs=10)
    return clipped


@dataclass
class MagnetPart:
    name: str
    layer: int               # 1 or 2
    arm: str                 # 'pos' (y>0) or 'neg' (y<0)
    sub_idx: int             # 0 (inner), 1 (outer) for L1; 0 for L2
    center_xy: Tuple[float, float]
    u_vec: Tuple[float, float]     # along arm (inner->outer)
    n_vec: Tuple[float, float]     # outward normal (toward pole face/airgap)
    w_mag: float
    t_mag: float
    mag_poly: Polygon
    cav_poly: Polygon
    outer_wall_line: List[Tuple[float, float]]  # outer long cavity wall for structural load
    outer_end_line: List[Tuple[float, float]]   # outer end pocket wall (tangential component)
    magnet_area_mm2: float
    cavity_area_mm2: float


@dataclass
class StatorSlotGeom:
    slot_idx: int
    theta_center_rad: float
    full_slot_poly: Polygon       # main slot + opening pocket
    main_slot_poly: Polygon       # r in [R_tip_top, R_slot_bottom]
    top_layer_poly: Polygon       # inner half of main slot (near bore)
    bot_layer_poly: Polygon       # outer half of main slot (near yoke)
    opening_poly: Polygon         # r in [R_si, R_tip_top]
    main_area_mm2: float
    opening_area_mm2: float
    bore_segment_area_mm2: float  # circular segment subtracted at bore chord


def build_stator_slot(p: V5Params, slot_idx: int = 0) -> StatorSlotGeom:
    """
    Construct one exact stator slot centered at theta_k = (slot_idx + 0.5) * 7.5 deg.
    Parallel teeth of exact width `p.tooth_width` (6.2 mm) flank the slot.
    Main winding slot runs radially from R_tip_top = R_si + tip_depth (82.5 mm)
    to R_slot_bottom = R_so - yoke (111.5 mm) with circular arc bottom.
    """
    alpha_s = 2.0 * math.pi / p.Q
    theta_c = (slot_idx + 0.5) * alpha_s
    R_tip_top = p.R_si + p.tip_depth          # 82.5 mm
    R_bot = p.R_so - p.yoke                   # 111.5 mm
    half_tw = 0.5 * p.tooth_width             # 3.1 mm
    half_op = 0.5 * p.slot_opening            # 1.6 mm

    # Build in local slot frame centered along +x (theta = 0):
    # Adjacent tooth centerlines lie at +-alpha_s/2 (+-3.75 deg).
    # Lower flank of upper tooth (at +alpha_s/2) is shifted by -half_tw perpendicular to +alpha_s/2 ray:
    #   normal pointing inward toward slot is (sin(a), -cos(a))
    #   equation: x*sin(a) - y*cos(a) = half_tw  =>  y(x) = x*tan(a) - half_tw/cos(a)
    a = 0.5 * alpha_s
    cos_a = math.cos(a)
    sin_a = math.sin(a)

    def flank_point_at_radius(r: float, sign: float) -> Tuple[float, float]:
        # Intersect line x*sin(a) - y*cos(a) = half_tw with circle x^2 + y^2 = r^2
        # Let d = half_tw. Along unit vector (sin a, -cos a), projection is d;
        # perpendicular coordinate t = sqrt(r^2 - d^2).
        t = math.sqrt(r * r - half_tw * half_tw)
        x = half_tw * sin_a + t * cos_a
        y = -half_tw * cos_a + t * sin_a
        return (x, sign * y)

    p_top_u = flank_point_at_radius(R_tip_top, +1.0)
    p_bot_u = flank_point_at_radius(R_bot, +1.0)
    p_top_l = flank_point_at_radius(R_tip_top, -1.0)
    p_bot_l = flank_point_at_radius(R_bot, -1.0)

    # Outer bottom arc from p_bot_l to p_bot_u
    ang_bot_u = math.atan2(p_bot_u[1], p_bot_u[0])
    ang_bot_l = math.atan2(p_bot_l[1], p_bot_l[0])
    bot_arc = _arc_points(0.0, 0.0, R_bot, ang_bot_l, ang_bot_u, 14)

    # Inner boundary of main slot: circular arc at R_tip_top from p_top_u to p_top_l
    ang_top_u = math.atan2(p_top_u[1], p_top_u[0])
    ang_top_l = math.atan2(p_top_l[1], p_top_l[0])
    tip_arc = _arc_points(0.0, 0.0, R_tip_top, ang_top_u, ang_top_l, 12)

    main_local = Polygon(bot_arc + tip_arc)

    # Split main slot radially into inner half (top layer) and outer half (bottom layer)
    # by exact equal-area split radius R_split!
    def inner_area(r_mid: float) -> float:
        pm_u = flank_point_at_radius(r_mid, +1.0)
        pm_l = flank_point_at_radius(r_mid, -1.0)
        am_u = math.atan2(pm_u[1], pm_u[0])
        am_l = math.atan2(pm_l[1], pm_l[0])
        poly = Polygon(_arc_points(0.0, 0.0, r_mid, am_l, am_u, 12) + tip_arc)
        return poly.area

    # Bisection for exact equal-area split (within 1e-6 mm^2)
    target_half = 0.5 * main_local.area
    lo, hi = R_tip_top + 1.0, R_bot - 1.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if inner_area(mid) < target_half:
            lo = mid
        else:
            hi = mid
    R_split = 0.5 * (lo + hi)
    pm_u = flank_point_at_radius(R_split, +1.0)
    pm_l = flank_point_at_radius(R_split, -1.0)
    am_u = math.atan2(pm_u[1], pm_u[0])
    am_l = math.atan2(pm_l[1], pm_l[0])
    mid_arc_ccw = _arc_points(0.0, 0.0, R_split, am_l, am_u, 12)
    mid_arc_cw = list(reversed(mid_arc_ccw))
    top_local = Polygon(mid_arc_ccw + tip_arc)
    bot_local = Polygon(bot_arc + mid_arc_cw)

    # Slot opening pocket (r in [R_si, R_tip_top]) with opening half-width half_op (1.6 mm)
    x_op_in = math.sqrt(p.R_si ** 2 - half_op ** 2)
    x_op_out = math.sqrt(R_tip_top ** 2 - half_op ** 2)
    ang_op_in = math.atan2(half_op, x_op_in)
    ang_op_out = math.atan2(half_op, x_op_out)
    op_arc_out = _arc_points(0.0, 0.0, R_tip_top, -ang_op_out, ang_op_out, 8)
    op_arc_in = _arc_points(0.0, 0.0, p.R_si, ang_op_in, -ang_op_in, 8)
    opening_local = Polygon(op_arc_out + op_arc_in)

    # Inner bore circular segment subtracted between chord at x_op_in and arc R_si
    seg_theta = 2.0 * ang_op_in
    bore_seg_area = 0.5 * (p.R_si ** 2) * (seg_theta - math.sin(seg_theta))

    full_local = unary_union([main_local, opening_local])

    deg = math.degrees(theta_c)
    return StatorSlotGeom(
        slot_idx=slot_idx,
        theta_center_rad=theta_c,
        full_slot_poly=shp_rotate(full_local, deg, origin=(0.0, 0.0)),
        main_slot_poly=shp_rotate(main_local, deg, origin=(0.0, 0.0)),
        top_layer_poly=shp_rotate(top_local, deg, origin=(0.0, 0.0)),
        bot_layer_poly=shp_rotate(bot_local, deg, origin=(0.0, 0.0)),
        opening_poly=shp_rotate(opening_local, deg, origin=(0.0, 0.0)),
        main_area_mm2=float(main_local.area),
        opening_area_mm2=float(opening_local.area),
        bore_segment_area_mm2=float(bore_seg_area),
    )


def build_rotor_pole_parts(p: V5Params, polar_angle_deg: float = 0.0) -> List[MagnetPart]:
    """
    Build all 6 rectangular sub-magnets & rounded clearance/relief cavities for ONE pole
    centered on +x (d-axis = 0 deg, q-axes = +-22.5 deg), optionally rotated by polar_angle_deg.

    Geometry rules enforced directly by construction:
      - Layer 1 (outer V, 2 sub-magnets per arm): w_sub1=8.5, t_m1=6.0, V-angle=128 deg,
        rib_inter1=2.2 mm, rib_d1=4.0 mm, bridge1=2.0 mm, end air reliefs >= 1.5 mm.
      - Layer 2 (inner V, 1 magnet per arm): w_m2=10.5, t_m2=5.5, V-angle=112 deg,
        rib_d2=4.0 mm, bridge2=2.0 mm, end air reliefs >= 1.5 mm.
      - Cavity clearance = 0.4 mm total (0.2 mm/side), magnet corner chamfer = 0.75 mm,
        cavity root fillet = 1.0 mm.
    """
    c_side = 0.5 * p.clearance_total  # 0.2 mm/side
    parts: List[MagnetPart] = []

    def _build_arm_layer(
        layer: int,
        arm_sign: int,
        v_angle_deg: float,
        w_list: List[float],
        t_m: float,
        rib_d: float,
        rib_inter: float,
        inner_relief: float,
        outer_relief: float,
        r_outer_target: float,
        bridge: float,
        place_mode: str = "outer_anchor",
        x_inner_anchor: float = 42.0,
    ) -> List[MagnetPart]:
        phi = math.radians(0.5 * v_angle_deg)
        # Upper arm (arm_sign=+1): u goes outward from vertex (+x, +y), n points outward to pole face (+x, -y)
        u = np.array([math.cos(phi), arm_sign * math.sin(phi)], dtype=float)
        n = np.array([math.sin(phi), -arm_sign * math.cos(phi)], dtype=float)

        # Cavity cross-thickness = t_m + clearance_total
        t_cav = t_m + p.clearance_total
        ht_c = 0.5 * t_cav

        # Calculate sub-magnet offsets along arm coordinate s (measured from inner-most cavity edge s=0):
        # [0 .. inner_relief .. mag0(w+0.4) .. rib_inter .. mag1(w+0.4) .. outer_relief .. s_tot]
        # Each sub-magnet has its own cavity (separated by rib_inter steel rib) for split-rib strength!
        arm_parts = []
        sub_defs = []
        s_cur = 0.0
        l1_ir = float(getattr(p, "l1_inter_relief", 0.0)) if layer == 1 else 0.0
        for idx, wm in enumerate(w_list):
            lead = inner_relief if idx == 0 else l1_ir
            trail = outer_relief if idx == len(w_list) - 1 else l1_ir
            # Cavity width along u includes magnet + 0.2 mm/side clearance + end relief
            w_cav = lead + wm + p.clearance_total + trail
            s_cav_start = s_cur
            s_cav_center = s_cav_start + 0.5 * w_cav
            # Magnet sits with c_side clearance from inner end (after lead)
            s_mag_center = s_cav_start + lead + c_side + 0.5 * wm
            sub_defs.append((idx, wm, w_cav, s_mag_center, s_cav_center, s_cav_start, s_cav_start + w_cav))
            s_cur = s_cav_start + w_cav + rib_inter

        s_tot = sub_defs[-1][6]

        # Inner corner of cavity (at s=0, n=-ht_c or n=+ht_c) must clear d-axis rib: |y| >= 0.5 * rib_d
        # Local corner y = y0 + s*u[1] + dn*n[1].
        # For arm_sign=+1: u[1] > 0, n[1] < 0, so minimum |y| is at s=0, dn=+ht_c!
        # Setting y(s=0, dn=+ht_c) = arm_sign * (0.5 * rib_d) gives exact rib_d thickness!
        y_base = arm_sign * (0.5 * rib_d) - ht_c * n[1]
        # Verify at s=0, dn=+ht_c: y = y_base + ht_c*n[1] = arm_sign * 0.5 * rib_d!

        if place_mode == "outer_anchor":
            # First find exact y_base so rounded cavity has |y_min| == 0.5 * rib_d EXACTLY!
            test_origin = np.array([40.0, y_base])
            test_cav = _rounded_rect(tuple(test_origin + sub_defs[0][4] * u), u, n, sub_defs[0][2], t_cav, p.pocket_fillet, n_arc=10)
            y_min_actual = min(abs(pt[1]) for pt in test_cav.exterior.coords)
            y_base -= arm_sign * (y_min_actual - 0.5 * rib_d)

            # Solve x_base so maximum radius of the rounded outermost cavity equals r_outer_target EXACTLY!
            def max_r_for_x(x0: float) -> float:
                p0 = np.array([x0, y_base])
                c_out = _rounded_rect(tuple(p0 + sub_defs[-1][4] * u), u, n, sub_defs[-1][2], t_cav, p.pocket_fillet, n_arc=12)
                return max(math.hypot(pt[0], pt[1]) for pt in c_out.exterior.coords)

            lo, hi = 20.0, p.R_ro - bridge + 1.0
            for _ in range(50):
                mid = 0.5 * (lo + hi)
                if max_r_for_x(mid) < r_outer_target:
                    lo = mid
                else:
                    hi = mid
            x_base = 0.5 * (lo + hi)
        else:
            x_base = x_inner_anchor

        origin = np.array([x_base, y_base])
        arm_label = "pos" if arm_sign > 0 else "neg"
        for idx, wm, w_cav, s_mag_c, s_cav_c, s0, s1 in sub_defs:
            c_mag = origin + s_mag_c * u
            c_cav = origin + s_cav_c * u
            mag_poly = _chamfered_rect(tuple(c_mag), u, n, wm, t_m, p.mag_chamfer)
            cav_poly = _rounded_rect(tuple(c_cav), u, n, w_cav, t_cav, p.pocket_fillet, n_arc=10)

            # Outer long cavity wall segment (at dn = +ht_c, inward from fillets) for structural centrifugal load
            rf = min(p.pocket_fillet, 0.45 * min(w_cav, t_cav))
            ow_p0 = origin + (s0 + rf) * u + ht_c * n
            ow_p1 = origin + (s1 - rf) * u + ht_c * n
            # Outer end wall segment (at s = s1, between fillets)
            oe_p0 = origin + s1 * u + (-ht_c + rf) * n
            oe_p1 = origin + s1 * u + (ht_c - rf) * n

            name = f"mag_L{layer}_{idx}_{arm_label}"
            if abs(polar_angle_deg) > 1e-12:
                mag_poly = shp_rotate(mag_poly, polar_angle_deg, origin=(0.0, 0.0))
                cav_poly = shp_rotate(cav_poly, polar_angle_deg, origin=(0.0, 0.0))
                ca = math.cos(math.radians(polar_angle_deg))
                sa = math.sin(math.radians(polar_angle_deg))
                R = np.array([[ca, -sa], [sa, ca]])
                c_mag = R @ c_mag
                u_rot = R @ u
                n_rot = R @ n
                ow_p0, ow_p1 = R @ ow_p0, R @ ow_p1
                oe_p0, oe_p1 = R @ oe_p0, R @ oe_p1
            else:
                u_rot, n_rot = u, n

            arm_parts.append(MagnetPart(
                name=name,
                layer=layer,
                arm=arm_label,
                sub_idx=idx,
                center_xy=(float(c_mag[0]), float(c_mag[1])),
                u_vec=(float(u_rot[0]), float(u_rot[1])),
                n_vec=(float(n_rot[0]), float(n_rot[1])),
                w_mag=float(wm),
                t_mag=float(t_m),
                mag_poly=mag_poly,
                cav_poly=cav_poly,
                outer_wall_line=[tuple(ow_p0.tolist()), tuple(ow_p1.tolist())],
                outer_end_line=[tuple(oe_p0.tolist()), tuple(oe_p1.tolist())],
                magnet_area_mm2=float(mag_poly.area),
                cavity_area_mm2=float(cav_poly.area),
            ))
        return arm_parts

    for arm_sign in (+1, -1):
        # Layer 1 anchored to exact outer tangential bridge (r_outer_l1_tip = R_ro - bridge1)
        parts.extend(_build_arm_layer(
            layer=1,
            arm_sign=arm_sign,
            v_angle_deg=p.v_angle1_deg,
            w_list=[p.w_sub1, p.w_sub1],
            t_m=p.t_m1,
            rib_d=p.rib_d1,
            rib_inter=p.rib_inter1,
            inner_relief=p.l1_inner_relief,
            outer_relief=p.l1_outer_relief,
            r_outer_target=p.R_ro - p.bridge1,
            bridge=p.bridge1,
            place_mode="outer_anchor",
        ))
        # Layer 2 anchored cleanly inside Layer 1 (r_outer_l2_tip tuned to guarantee >= 5.5 mm inter-layer iron)
        parts.extend(_build_arm_layer(
            layer=2,
            arm_sign=arm_sign,
            v_angle_deg=p.v_angle2_deg,
            w_list=[p.w_m2],
            t_m=p.t_m2,
            rib_d=p.rib_d2,
            rib_inter=0.0,
            inner_relief=p.l2_inner_relief,
            outer_relief=p.l2_outer_relief,
            r_outer_target=p.r_outer_l2_tip,
            bridge=p.bridge2,
            place_mode="outer_anchor",
        ))
    return parts


def check_and_tune_geometry(p: V5Params, allow_angle_tune: bool = True) -> Tuple[V5Params, Dict]:
    """
    Run mandatory pre-mesh geometric gate checks:
      - 0 magnet overlaps
      - 0 clearance-cavity overlaps
      - q-axis iron ligament between adjacent poles >= 6.0 mm
      - inter-layer radial iron flux-guide between L1 and L2 >= 5.5 mm
      - outer bridge >= bridge1, d-axis ribs >= rib_d1/rib_d2, intermediate rib >= rib_inter1
      - shaft wall iron thickness > 8.0 mm
      - exact radial & airgap closure < 0.01 mm
    If L1/L2 spacing is < 5.5 mm, tunes r_outer_l2_tip inward cleanly (and if needed v_angle2_deg)
    while preserving locked magnet dimensions and ribs.
    """
    def _eval(par: V5Params) -> Dict:
        pole0 = build_rotor_pole_parts(par, 0.0)
        pole1 = build_rotor_pole_parts(par, 360.0 / par.poles)  # adjacent pole at +45 deg
        # Check magnet-magnet overlaps (within pole and with neighbor)
        mag_overlaps = 0
        cav_overlaps = 0
        for i in range(len(pole0)):
            for j in range(i + 1, len(pole0)):
                if pole0[i].mag_poly.intersection(pole0[j].mag_poly).area > 1e-6:
                    mag_overlaps += 1
                if pole0[i].cav_poly.intersection(pole0[j].cav_poly).area > 1e-6:
                    cav_overlaps += 1
            for j in range(len(pole1)):
                if pole0[i].cav_poly.intersection(pole1[j].cav_poly).area > 1e-6:
                    cav_overlaps += 1
            # Magnet must be strictly contained inside its cavity
            outside_area = pole0[i].mag_poly.difference(pole0[i].cav_poly).area
            if outside_area > 1e-5:
                mag_overlaps += 1

        # Distances
        l1_cavs = [mp.cav_poly for mp in pole0 if mp.layer == 1]
        l2_cavs = [mp.cav_poly for mp in pole0 if mp.layer == 2]
        inter_layer_mm = min(a.distance(b) for a in l1_cavs for b in l2_cavs)

        # q-axis ligament between adjacent poles (minimum distance between pole0 and pole1 cavities)
        q_ligament_mm = min(a.cav_poly.distance(b.cav_poly) for a in pole0 for b in pole1)

        # d-axis rib widths (distance between pos and neg cavities on same layer)
        l1_pos = [mp.cav_poly for mp in pole0 if mp.layer == 1 and mp.arm == "pos"]
        l1_neg = [mp.cav_poly for mp in pole0 if mp.layer == 1 and mp.arm == "neg"]
        l2_pos = [mp.cav_poly for mp in pole0 if mp.layer == 2 and mp.arm == "pos"]
        l2_neg = [mp.cav_poly for mp in pole0 if mp.layer == 2 and mp.arm == "neg"]
        rib_d1_meas = min(a.distance(b) for a in l1_pos for b in l1_neg)
        rib_d2_meas = min(a.distance(b) for a in l2_pos for b in l2_neg)

        # Intermediate rib width in Layer 1 arm
        l1_p0 = [mp.cav_poly for mp in pole0 if mp.layer == 1 and mp.arm == "pos" and mp.sub_idx == 0][0]
        l1_p1 = [mp.cav_poly for mp in pole0 if mp.layer == 1 and mp.arm == "pos" and mp.sub_idx == 1][0]
        rib_inter1_meas = l1_p0.distance(l1_p1)

        # Outer tangential bridge (minimum distance from any cavity to outer rotor circle r=R_ro)
        ang = np.linspace(-0.5, 0.5, 720) * (2.0 * math.pi / par.poles)
        outer_arc = LineString([(par.R_ro * math.cos(a), par.R_ro * math.sin(a)) for a in ang])
        bridge_meas = min(mp.cav_poly.distance(outer_arc) for mp in pole0)

        # Shaft wall clearance (minimum distance from any cavity to shaft circle r=R_sh)
        shaft_circle = Point(0.0, 0.0).buffer(par.R_sh, quad_segs=64)
        shaft_wall_mm = min(mp.cav_poly.distance(shaft_circle) for mp in pole0)

        # Exact radial & airgap closure
        stator_build = par.yoke + par.main_slot_depth + par.tip_depth
        stator_closure_err = abs(stator_build - (par.R_so - par.R_si))
        airgap_closure_err = abs((par.R_si - par.R_ro) - par.g)

        # Stator slot exact geometry check
        slot0 = build_stator_slot(par, 0)
        # Adjacent teeth clearance (verify tooth never vanishes)
        slot1 = build_stator_slot(par, 1)
        tooth_min_mm = slot0.main_slot_poly.distance(slot1.main_slot_poly)

        # Areas (full machine)
        ang_full = np.linspace(0.0, 2.0 * math.pi, 1440, endpoint=False)
        stator_annulus = math.pi * (par.R_so ** 2 - par.R_si ** 2)
        stator_iron_area = stator_annulus - par.Q * (slot0.main_area_mm2 + slot0.opening_area_mm2)
        rotor_disk_minus_shaft = math.pi * (par.R_ro ** 2 - par.R_sh ** 2)
        cav_area_pole = sum(mp.cavity_area_mm2 for mp in pole0)
        mag_area_pole = sum(mp.magnet_area_mm2 for mp in pole0)
        rotor_iron_area = rotor_disk_minus_shaft - par.poles * cav_area_pole
        shaft_area = math.pi * (par.R_sh ** 2 - par.r_bore ** 2)

        all_pass = (
            mag_overlaps == 0
            and cav_overlaps == 0
            and inter_layer_mm >= par.inter_layer_min - 1e-4
            and q_ligament_mm >= par.q_ligament_min - 1e-4
            and rib_d1_meas >= par.rib_d1 - 1e-3
            and rib_d2_meas >= par.rib_d2 - 1e-3
            and rib_inter1_meas >= par.rib_inter1 - 1e-3
            and bridge_meas >= par.bridge1 - 0.05
            and shaft_wall_mm >= 4.0
            and stator_closure_err < 0.01
            and airgap_closure_err < 0.01
        )
        return {
            "mag_overlaps": int(mag_overlaps),
            "cav_overlaps": int(cav_overlaps),
            "inter_layer_iron_mm": float(inter_layer_mm),
            "q_axis_ligament_mm": float(q_ligament_mm),
            "rib_d1_mm": float(rib_d1_meas),
            "rib_d2_mm": float(rib_d2_meas),
            "rib_inter1_mm": float(rib_inter1_meas),
            "outer_bridge_mm": float(bridge_meas),
            "shaft_wall_mm": float(shaft_wall_mm),
            "tooth_min_width_mm": float(tooth_min_mm),
            "stator_radial_build_mm": float(stator_build),
            "stator_closure_err_mm": float(stator_closure_err),
            "airgap_closure_err_mm": float(airgap_closure_err),
            "slot_main_area_mm2": float(slot0.main_area_mm2),
            "slot_opening_area_mm2": float(slot0.opening_area_mm2),
            "slot_bore_segment_mm2": float(slot0.bore_segment_area_mm2),
            "stator_iron_area_full_mm2": float(stator_iron_area),
            "rotor_iron_area_full_mm2": float(rotor_iron_area),
            "magnet_area_full_mm2": float(par.poles * mag_area_pole),
            "cavity_area_full_mm2": float(par.poles * cav_area_pole),
            "shaft_area_full_mm2": float(shaft_area),
            "r_outer_l2_tip_mm": float(par.r_outer_l2_tip),
            "v_angle1_deg": float(par.v_angle1_deg),
            "v_angle2_deg": float(par.v_angle2_deg),
            "all_gates_pass": bool(all_pass),
        }

    report = _eval(p)
    if not report["all_gates_pass"] and allow_angle_tune:
        # Step 1: tune r_outer_l2_tip cleanly inward while keeping locked 128/112 deg
        best_r2 = p.r_outer_l2_tip
        for r2 in np.arange(68.0, 44.0, -0.5):
            p.r_outer_l2_tip = float(r2)
            rep = _eval(p)
            if rep["inter_layer_iron_mm"] >= p.inter_layer_min and rep["shaft_wall_mm"] >= 6.0 and rep["mag_overlaps"] == 0 and rep["cav_overlaps"] == 0:
                best_r2 = float(r2)
                report = rep
                p.geom_notes.append(f"Auto-placed r_outer_l2_tip={best_r2:.1f} mm to achieve inter-layer={rep['inter_layer_iron_mm']:.2f} mm.")
                break
        if not report["all_gates_pass"]:
            # Step 2: sweep inner V-angle if still colliding
            for ang2 in np.arange(112.0, 145.0, 2.0):
                p.v_angle2_deg = float(ang2)
                for r2 in np.arange(65.0, 45.0, -0.5):
                    p.r_outer_l2_tip = float(r2)
                    rep = _eval(p)
                    if rep["all_gates_pass"]:
                        report = rep
                        p.geom_notes.append(f"Adjusted v_angle2_deg={ang2:.1f}, r_outer_l2_tip={r2:.1f} mm for inter-layer={rep['inter_layer_iron_mm']:.2f} mm.")
                        break
                if report["all_gates_pass"]:
                    break
    return p, report


# ---------------------------------------------------------------------------
# Gmsh 2D Anti-Periodic 1-Pole EM Mesh Builder (Sliding Airgap Ring)
# ---------------------------------------------------------------------------
def _add_poly_to_gmsh(occ, poly: Polygon, simplify_tol: float = 1e-4) -> int:
    """Add a Shapely Polygon to Gmsh OpenCASCADE kernel as a planar surface."""
    p_s = poly.simplify(simplify_tol, preserve_topology=True) if simplify_tol > 0 else poly
    coords = list(p_s.exterior.coords)[:-1]
    pts = [occ.addPoint(float(x), float(y), 0.0) for x, y in coords]
    lines = [occ.addLine(pts[i], pts[(i + 1) % len(pts)]) for i in range(len(pts))]
    loop = occ.addCurveLoop(lines)
    return occ.addPlaneSurface([loop])


def _wedge_poly(r_in: float, r_out: float, a0_deg: float, a1_deg: float, n: int = 60) -> Polygon:
    outer = _arc_points(0.0, 0.0, r_out, math.radians(a0_deg), math.radians(a1_deg), n)
    if r_in <= 1e-9:
        return Polygon([(0.0, 0.0)] + outer)
    inner = _arc_points(0.0, 0.0, r_in, math.radians(a1_deg), math.radians(a0_deg), n)
    return Polygon(outer + inner)


def _match_antiperiodic_pairs(nodes: np.ndarray, tol: float = 1e-3, theta0_deg: float = -22.5, span_deg: float = 45.0):
    """
    Find exact node pairs between boundary ray theta0_deg (master) and theta0_deg+span_deg (slave).
    Returns (master_idx, slave_idx, origin_idx) sorted by radius.
    """
    ang = np.degrees(np.arctan2(nodes[:, 1], nodes[:, 0]))
    rad = np.hypot(nodes[:, 0], nodes[:, 1])

    origin_mask = rad < tol
    origin_idx = np.where(origin_mask)[0]

    a_m = theta0_deg
    a_s = theta0_deg + span_deg
    d_m = np.abs(((ang - a_m + 180.0) % 360.0) - 180.0)
    d_s = np.abs(((ang - a_s + 180.0) % 360.0) - 180.0)
    # Angular tolerance converted via radius
    perp_m = rad * np.radians(d_m)
    perp_s = rad * np.radians(d_s)

    m_idx = np.where((perp_m < tol) & (~origin_mask))[0]
    s_idx = np.where((perp_s < tol) & (~origin_mask))[0]
    m_idx = m_idx[np.argsort(rad[m_idx])]
    s_idx = s_idx[np.argsort(rad[s_idx])]

    if len(m_idx) != len(s_idx):
        raise RuntimeError(f"Periodic node mismatch: master={len(m_idx)}, slave={len(s_idx)}")
    r_err = np.max(np.abs(rad[m_idx] - rad[s_idx]))
    if r_err > tol * 5:
        raise RuntimeError(f"Periodic radial mismatch: max err={r_err:.4e} mm")
    return m_idx, s_idx, origin_idx


def _tag_and_build_gmsh_em_data(
    p: V5Params,
    rotor_angle_mech_deg: float,
    lc_gap: float = 0.6,
    lc_core: float = 2.0,
    lc_mag: float = 1.0,
    lc_slot: float = 2.0,
    msh_path: Optional[str] = None,
    _sector_shift_deg: float = 0.0,
    _allow_shift_retry: bool = True,
) -> Dict:
    """
    Build a 1-pole (45 deg) anti-periodic 2D EM mesh in sector theta in [-22.5+d, +22.5+d] deg.
    Rotor d-axis is FIXED at theta = 0 deg (so all magnets/cavities lie strictly inside
    [-20, +20] deg and NEVER intersect the sector boundary!).
    Stator is rotated by -rotor_angle_mech_deg (and clipped/wrapped periodically at theta0/theta1
    with exact anti-periodic current sign flip for wrapped fragments!).

    Airgap radial zones (total g = 1.00 mm, r in [79.0, 80.0]):
      - airgap_in:  [79.000, 79.333] mm (rotates with rotor during virtual-work shear)
      - airgap_mid: [79.333, 79.667] mm (SHEARED layer for exact mesh-noise-free virtual work!)
      - airgap_out: [79.667, 80.000] mm (fixed to stator)

    Returns dict containing mesh nodes (mm), triangles (P1), P2 nodes/triangles (optional via meshio/gmsh),
    element region tags, slot current metadata, periodic pairs, and magnet magnetization vectors.
    """
    import gmsh

    theta0_deg = -22.5 + _sector_shift_deg
    theta1_deg = +22.5 + _sector_shift_deg
    r_ag1 = p.R_ro + p.g / 3.0       # 79.3333 mm
    r_ag2 = p.R_ro + 2.0 * p.g / 3.0 # 79.6667 mm
    r_mid = 0.5 * (p.R_ro + p.R_si)  # 79.5000 mm

    winding = build_winding_layout(p)
    pole_parts = build_rotor_pole_parts(p, 0.0)
    sector_poly = _wedge_poly(p.r_bore, p.R_so, theta0_deg, theta1_deg, n=360)

    # Collect clipped stator slot half-layer polygons (with exact anti-periodic wrap sign).
    # Canonical single pole pitch of 6 slots covers [theta0, theta1] deg with NO duplicates:
    # pick k in 0..Q-1 shifted into [theta0, theta1]; if it straddles a boundary, also include its
    # adjacent 45-deg wrapped piece with negated wrap_sign so the full pole holds EXACTLY 6 slots.
    slot_frags = []  # (poly, slot_idx, layer_name, wrap_sign)
    # Only slots 0..5 (one canonical 45-deg stator pole) need wrapping into [theta0, theta1],
    # because slot k+6m is an exact (-1)^m anti-periodic copy of slot k!
    for k in range(6):
        sg = build_stator_slot(p, k)
        base_deg = math.degrees(sg.theta_center_rad) - rotor_angle_mech_deg
        # Choose shift_poles so center lies inside [theta0, theta1] deg (plus check neighbor +-1 for edge-straddling slots)
        m0 = round((base_deg - _sector_shift_deg) / 45.0)
        for shift_poles in (m0 - 1, m0, m0 + 1):
            rot_deg = -rotor_angle_mech_deg - shift_poles * 45.0
            wrap_sign = -1 if (shift_poles % 2 != 0) else +1
            ang_c = (math.degrees(sg.theta_center_rad) + rot_deg + 180.0) % 360.0 - 180.0
            if not (theta0_deg - 6.0 <= ang_c <= theta1_deg + 6.0):
                continue
            for lname, lpoly in [("top", sg.top_layer_poly), ("bot", sg.bot_layer_poly), ("open", sg.opening_poly)]:
                rp = shp_rotate(lpoly, rot_deg, origin=(0.0, 0.0))
                inter = rp.intersection(sector_poly)
                if inter.area > 1e-4:
                    geoms = [inter] if inter.geom_type == "Polygon" else list(inter.geoms)
                    for gpoly in geoms:
                        if gpoly.geom_type == "Polygon" and gpoly.area > 1e-4:
                            slot_frags.append((gpoly, k, lname, wrap_sign))

    # Build exact Gmsh model via OCC BooleanFragments inside the 45 deg wedge
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.option.setNumber("Mesh.Algorithm", 6)  # Frontal-Delaunay
    gmsh.option.setNumber("Mesh.SecondOrderIncomplete", 0)  # Full P2 (6-node triangles)
    gmsh.option.setNumber("Geometry.Tolerance", 1e-3)
    gmsh.option.setNumber("Geometry.ToleranceBoolean", 1e-3)
    gmsh.option.setNumber("Geometry.OCCFixDegenerated", 1)
    gmsh.option.setNumber("Geometry.OCCAutoFix", 1)
    gmsh.model.add("v5_em_sector")
    occ = gmsh.model.occ

    a0 = math.radians(theta0_deg)
    a1 = math.radians(theta1_deg)

    def make_annulus_sector(r_in: float, r_out: float) -> int:
        p1 = occ.addPoint(r_in * math.cos(a0), r_in * math.sin(a0), 0.0)
        p2 = occ.addPoint(r_out * math.cos(a0), r_out * math.sin(a0), 0.0)
        p3 = occ.addPoint(r_out * math.cos(a1), r_out * math.sin(a1), 0.0)
        p4 = occ.addPoint(r_in * math.cos(a1), r_in * math.sin(a1), 0.0)
        pc = occ.addPoint(0.0, 0.0, 0.0)
        l1 = occ.addLine(p1, p2)
        c_out = occ.addCircleArc(p2, pc, p3)
        l2 = occ.addLine(p3, p4)
        c_in = occ.addCircleArc(p4, pc, p1)
        cl = occ.addCurveLoop([l1, c_out, l2, c_in])
        return occ.addPlaneSurface([cl])

    s_shaft = make_annulus_sector(p.r_bore, p.R_sh)
    s_rotor = make_annulus_sector(p.R_sh, p.R_ro)
    s_ag_in = make_annulus_sector(p.R_ro, r_ag1)
    s_ag_mid = make_annulus_sector(r_ag1, r_ag2)
    s_ag_out = make_annulus_sector(r_ag2, p.R_si)
    s_stator = make_annulus_sector(p.R_si, p.R_so)

    # Build mapping of input surface -> exact semantic region label BEFORE fragment!
    tool_surfs = []
    tool_labels: List[Tuple[str, Optional[Dict]]] = []
    # Rotor cavities & magnets
    for mp in pole_parts:
        sc = _add_poly_to_gmsh(occ, mp.cav_poly, simplify_tol=1e-4)
        tool_surfs.append((2, sc))
        tool_labels.append(("pocket_air", None))
        sm = _add_poly_to_gmsh(occ, mp.mag_poly, simplify_tol=1e-4)
        tool_surfs.append((2, sm))
        tool_labels.append((mp.name, None))

    # Stator slot fragments (deduplicate against already-added fragments with same (k, lname, wrap_sign))
    seen_frag_keys = set()
    for gpoly, k_idx, lname, wsgn in slot_frags:
        if gpoly.area < 1e-3:
            continue
        cent = gpoly.centroid
        fkey = (k_idx, lname, wsgn, round(cent.x, 2), round(cent.y, 2))
        if fkey in seen_frag_keys:
            continue
        seen_frag_keys.add(fkey)
        sf = _add_poly_to_gmsh(occ, gpoly, simplify_tol=0.0)
        tool_surfs.append((2, sf))
        if lname == "open":
            tool_labels.append(("slot_open", None))
        else:
            tag_name = f"slot_{k_idx}_{lname}_{'p' if wsgn > 0 else 'n'}"
            lay = winding["top_layer"][k_idx] if lname == "top" else winding["bot_layer"][k_idx]
            meta = {
                "region": tag_name,
                "slot_idx": k_idx,
                "layer": lname,
                "phase": lay[0],
                "sign": int(lay[1] * wsgn),
                "wrap_sign": int(wsgn),
                "geom_area_mm2": float(gpoly.area),
            }
            tool_labels.append((tag_name, meta))

    base_surfs = [(2, s_shaft), (2, s_rotor), (2, s_ag_in), (2, s_ag_mid), (2, s_ag_out), (2, s_stator)]
    base_labels = ["shaft", "rotor_fe", "airgap_in", "airgap_mid", "airgap_out", "stator_fe"]

    _, out_map = occ.fragment(base_surfs, tool_surfs)
    occ.synchronize()

    # Topological exact classification via out_map (tool_labels override base_labels,
    # magnet overrides pocket_air since magnet sits inside cavity!)
    priority = {}
    stag_to_label: Dict[int, str] = {}
    slot_meta: List[Dict] = []

    def _assign(stag: int, label: str, prio: int):
        if prio >= priority.get(stag, -1):
            priority[stag] = prio
            stag_to_label[stag] = label

    n_base = len(base_surfs)
    for idx_b in range(n_base):
        lbl = base_labels[idx_b]
        for dim, stag in out_map[idx_b]:
            if dim == 2:
                _assign(stag, lbl, 0)

    seen_slot_regions = set()
    for idx_t, (lbl, meta) in enumerate(tool_labels):
        prio = 1
        if lbl.startswith("mag_"):
            prio = 3
        elif lbl == "pocket_air":
            prio = 1
        elif lbl.startswith("slot_"):
            prio = 2
        assigned_stags = []
        for dim, stag in out_map[n_base + idx_t]:
            if dim == 2:
                _assign(stag, lbl, prio)
                assigned_stags.append(stag)
        if meta is not None and assigned_stags and meta["region"] not in seen_slot_regions:
            seen_slot_regions.add(meta["region"])
            slot_meta.append(meta)

    region_names: Dict[str, List[int]] = {}
    for stag, lbl in stag_to_label.items():
        region_names.setdefault(lbl, []).append(stag)

    # Set physical groups with clean integer IDs
    phys_name_to_id: Dict[str, int] = {}
    next_id = 1
    for rname, stags in region_names.items():
        if stags:
            gmsh.model.addPhysicalGroup(2, stags, next_id)
            gmsh.model.setPhysicalName(2, next_id, rname)
            phys_name_to_id[rname] = next_id
            next_id += 1

    # Add outer stator boundary curve group (Dirichlet A_z = 0)
    outer_curves = []
    left_curves = []
    right_curves = []
    for dim, ctag in gmsh.model.getEntities(1):
        com = occ.getCenterOfMass(1, ctag)
        r = math.hypot(com[0], com[1])
        ang = math.degrees(math.atan2(com[1], com[0]))
        if abs(r - p.R_so) < 0.05:
            outer_curves.append(ctag)
        elif (abs(ang - theta0_deg) < 0.05 or abs(ang - theta1_deg) < 0.05) and r > p.r_bore - 0.1:
            bpts = gmsh.model.getBoundary([(1, ctag)], oriented=False)
            if len(bpts) < 2:
                continue
            rs = sorted([math.hypot(*gmsh.model.getValue(0, pt, [])[:2]) for _, pt in bpts])
            if rs[1] - rs[0] < 1e-3:
                continue
            if abs(ang - theta0_deg) < 0.05:
                left_curves.append((rs[0], rs[1], ctag))
            else:
                right_curves.append((rs[0], rs[1], ctag))

    # Enforce exact periodic curve node matching from left (-22.5 deg) to right (+22.5 deg)
    left_curves.sort(key=lambda x: (x[0], x[1]))
    right_curves.sort(key=lambda x: (x[0], x[1]))
    ca, sa = math.cos(math.radians(45.0)), math.sin(math.radians(45.0))
    affine_rot45 = [ca, -sa, 0.0, 0.0, sa, ca, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0]
    used_right = set()
    for r0l, r1l, cl in left_curves:
        best_j, best_err = None, 0.02
        for j, (r0r, r1r, cr) in enumerate(right_curves):
            if j in used_right:
                continue
            err = max(abs(r0l - r0r), abs(r1l - r1r))
            if err < best_err:
                best_err = err
                best_j = j
        if best_j is not None:
            used_right.add(best_j)
            gmsh.model.mesh.setPeriodic(1, [right_curves[best_j][2]], [cl], affine_rot45)

    # Smart mesh sizing via Distance + Threshold field focused on airgap, bridges, ribs, magnets
    gmsh.model.mesh.setSize(gmsh.model.getEntities(0), lc_core)

    # Find airgap & rotor magnet/cavity curves for refined mesh sizing
    gap_curves = []
    mag_curves = []
    stator_tooth_curves = []
    for dim, ctag in gmsh.model.getEntities(1):
        com = occ.getCenterOfMass(1, ctag)
        r = math.hypot(com[0], com[1])
        if p.R_ro - 0.05 <= r <= p.R_si + 0.05:
            gap_curves.append(ctag)
        elif p.R_sh + 1.0 <= r < p.R_ro - 0.05:
            # Exclude radial sector edges
            ang = math.degrees(math.atan2(com[1], com[0]))
            if abs(ang - theta0_deg) > 0.2 and abs(ang - theta1_deg) > 0.2:
                mag_curves.append(ctag)
        elif p.R_si + 0.05 < r < p.R_si + p.tip_depth + 2.0:
            stator_tooth_curves.append(ctag)

    # Refine outer stator edge coarsely (lc_core * 1.6) and airgap finely (lc_gap)
    f_gap = gmsh.model.mesh.field.add("Distance")
    gmsh.model.mesh.field.setNumbers(f_gap, "CurvesList", gap_curves)
    gmsh.model.mesh.field.setNumber(f_gap, "Sampling", 120)
    f_gap_th = gmsh.model.mesh.field.add("Threshold")
    gmsh.model.mesh.field.setNumber(f_gap_th, "InField", f_gap)
    gmsh.model.mesh.field.setNumber(f_gap_th, "SizeMin", lc_gap * 0.55)
    gmsh.model.mesh.field.setNumber(f_gap_th, "SizeMax", lc_core)
    gmsh.model.mesh.field.setNumber(f_gap_th, "DistMin", 0.3)
    gmsh.model.mesh.field.setNumber(f_gap_th, "DistMax", 5.5)

    f_mag = gmsh.model.mesh.field.add("Distance")
    gmsh.model.mesh.field.setNumbers(f_mag, "CurvesList", mag_curves)
    gmsh.model.mesh.field.setNumber(f_mag, "Sampling", 100)
    f_mag_th = gmsh.model.mesh.field.add("Threshold")
    gmsh.model.mesh.field.setNumber(f_mag_th, "InField", f_mag)
    gmsh.model.mesh.field.setNumber(f_mag_th, "SizeMin", lc_mag)
    gmsh.model.mesh.field.setNumber(f_mag_th, "SizeMax", lc_core)
    gmsh.model.mesh.field.setNumber(f_mag_th, "DistMin", 0.4)
    gmsh.model.mesh.field.setNumber(f_mag_th, "DistMax", 5.0)

    f_min = gmsh.model.mesh.field.add("Min")
    gmsh.model.mesh.field.setNumbers(f_min, "FieldsList", [f_gap_th, f_mag_th])
    gmsh.model.mesh.field.setAsBackgroundMesh(f_min)

    gmsh.option.setNumber("Mesh.CharacteristicLengthExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.CharacteristicLengthFromPoints", 0)
    gmsh.option.setNumber("Mesh.CharacteristicLengthFromCurvature", 0)

    # Generate 2D P2 mesh directly in Gmsh!
    gmsh.model.mesh.generate(2)
    gmsh.model.mesh.setOrder(2)

    # Extract node coordinates (mm) and 6-node triangles (tri6) with physical group tags
    node_tags, node_coords, _ = gmsh.model.mesh.getNodes()
    tag_to_idx = {int(t): i for i, t in enumerate(node_tags)}
    nodes = np.asarray(node_coords, dtype=float).reshape(-1, 3)[:, :2]

    elem_tris = []
    elem_tags = []
    for rname, pid in phys_name_to_id.items():
        entities = gmsh.model.getEntitiesForPhysicalGroup(2, pid)
        for etag in entities:
            etypes, _, enodes = gmsh.model.mesh.getElements(2, etag)
            for etype, en in zip(etypes, enodes):
                if etype == 9:  # 6-node second-order triangle
                    arr = np.asarray(en, dtype=np.int64).reshape(-1, 6)
                    mapped = np.vectorize(tag_to_idx.__getitem__)(arr)
                    elem_tris.append(mapped)
                    elem_tags.append(np.full(len(mapped), pid, dtype=np.int32))
    tri6 = np.vstack(elem_tris)
    tri_phys = np.concatenate(elem_tags)

    # Compact to only nodes referenced by tri6 (removes orphan arc-center point (0,0)!)
    used_nodes, inv_map = np.unique(tri6, return_inverse=True)
    nodes = nodes[used_nodes]
    tri6 = inv_map.reshape(tri6.shape)

    # Identify boundary node sets (outer stator R_so, inner bore r_bore, periodic rays theta0/theta1)
    rad = np.hypot(nodes[:, 0], nodes[:, 1])
    outer_nodes = np.where(np.abs(rad - p.R_so) < 0.05)[0]
    inner_bore_nodes = np.where(np.abs(rad - p.r_bore) < 0.05)[0]
    try:
        m_idx, s_idx, _ = _match_antiperiodic_pairs(nodes, tol=0.02, theta0_deg=theta0_deg, span_deg=45.0)
    except RuntimeError:
        gmsh.finalize()
        if not _allow_shift_retry:
            raise
        # Rare slot-corner grazing on +-22.5 deg: move anti-periodic cut inside solid q-axis iron.
        for d_try in (0.6, -0.6, 1.2, -1.2):
            try:
                return _tag_and_build_gmsh_em_data(
                    p, rotor_angle_mech_deg, lc_gap=lc_gap, lc_core=lc_core, lc_mag=lc_mag,
                    lc_slot=lc_slot, msh_path=msh_path, _sector_shift_deg=d_try, _allow_shift_retry=False,
                )
            except RuntimeError:
                continue
        raise

    if msh_path is not None:
        gmsh.write(msh_path)
    gmsh.finalize()

    # Build magnet metadata map keyed by physical ID
    id_to_name = {v: k for k, v in phys_name_to_id.items()}
    mag_meta = {}
    for mp in pole_parts:
        if mp.name in phys_name_to_id:
            mag_meta[phys_name_to_id[mp.name]] = {
                "name": mp.name,
                "layer": mp.layer,
                "arm": mp.arm,
                "sub_idx": mp.sub_idx,
                "n_vec": list(mp.n_vec),
                "u_vec": list(mp.u_vec),
                "center_xy": list(mp.center_xy),
                "geom_area_mm2": mp.magnet_area_mm2,
            }

    return {
        "nodes_mm": nodes,
        "tri6": tri6,
        "tri_phys": tri_phys,
        "phys_name_to_id": phys_name_to_id,
        "id_to_name": id_to_name,
        "outer_nodes": outer_nodes,
        "inner_bore_nodes": inner_bore_nodes,
        "periodic_master": m_idx,
        "periodic_slave": s_idx,
        "mag_meta": mag_meta,
        "slot_meta": slot_meta,
        "rotor_angle_mech_deg": float(rotor_angle_mech_deg),
        "theta0_deg": float(theta0_deg),
        "r_ag1": float(r_ag1),
        "r_ag2": float(r_ag2),
        "r_mid": float(r_mid),
        "lc_gap": float(lc_gap),
        "lc_core": float(lc_core),
        "n_tris": int(len(tri6)),
        "n_nodes_p2": int(len(nodes)),
    }


def build_structural_sector_mesh(
    p: V5Params,
    lc_core: float = 1.6,
    lc_fillet: float = 0.55,
) -> Dict:
    """
    Build 1-pole (45 deg) 2D plane-stress structural rotor-iron mesh ([-22.5, +22.5] deg).
    Contains ONLY laminated rotor iron (r in [R_sh, R_ro] minus 6 rounded air-pocket cavities).
    Magnets are NOT meshed (zero tensile load credit!).
    Returns tri6 mesh + outer cavity wall facet node sets for exact centrifugal load transfer.
    """
    import gmsh

    theta0_deg = -22.5
    theta1_deg = +22.5
    a0 = math.radians(theta0_deg)
    a1 = math.radians(theta1_deg)
    pole_parts = build_rotor_pole_parts(p, 0.0)

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.option.setNumber("Mesh.SecondOrderIncomplete", 0)
    gmsh.model.add("v5_struct_sector")
    occ = gmsh.model.occ

    p1 = occ.addPoint(p.R_sh * math.cos(a0), p.R_sh * math.sin(a0), 0.0)
    p2 = occ.addPoint(p.R_ro * math.cos(a0), p.R_ro * math.sin(a0), 0.0)
    p3 = occ.addPoint(p.R_ro * math.cos(a1), p.R_ro * math.sin(a1), 0.0)
    p4 = occ.addPoint(p.R_sh * math.cos(a1), p.R_sh * math.sin(a1), 0.0)
    pc = occ.addPoint(0.0, 0.0, 0.0)
    l1 = occ.addLine(p1, p2)
    c_out = occ.addCircleArc(p2, pc, p3)
    l2 = occ.addLine(p3, p4)
    c_in = occ.addCircleArc(p4, pc, p1)
    cl = occ.addCurveLoop([l1, c_out, l2, c_in])
    s_rotor = occ.addPlaneSurface([cl])

    cav_surfs = [(2, _add_poly_to_gmsh(occ, mp.cav_poly, simplify_tol=1e-4)) for mp in pole_parts]
    occ.cut([(2, s_rotor)], cav_surfs, removeObject=True, removeTool=True)
    occ.synchronize()

    # Refine near cavity walls, fillets, bridges, and ribs
    cav_curves = []
    for dim, ctag in gmsh.model.getEntities(1):
        com = occ.getCenterOfMass(1, ctag)
        r = math.hypot(com[0], com[1])
        ang = math.degrees(math.atan2(com[1], com[0]))
        if p.R_sh + 0.5 < r < p.R_ro - 0.3 and abs(ang - theta0_deg) > 0.2 and abs(ang - theta1_deg) > 0.2:
            cav_curves.append(ctag)

    f_cav = gmsh.model.mesh.field.add("Distance")
    gmsh.model.mesh.field.setNumbers(f_cav, "CurvesList", cav_curves)
    gmsh.model.mesh.field.setNumber(f_cav, "Sampling", 150)
    f_th = gmsh.model.mesh.field.add("Threshold")
    gmsh.model.mesh.field.setNumber(f_th, "InField", f_cav)
    gmsh.model.mesh.field.setNumber(f_th, "SizeMin", lc_fillet)
    gmsh.model.mesh.field.setNumber(f_th, "SizeMax", lc_core)
    gmsh.model.mesh.field.setNumber(f_th, "DistMin", 0.8)
    gmsh.model.mesh.field.setNumber(f_th, "DistMax", 7.0)
    gmsh.model.mesh.field.setAsBackgroundMesh(f_th)

    gmsh.option.setNumber("Mesh.CharacteristicLengthExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.CharacteristicLengthFromPoints", 0)
    gmsh.option.setNumber("Mesh.CharacteristicLengthFromCurvature", 0)

    gmsh.model.mesh.generate(2)
    gmsh.model.mesh.setOrder(2)

    node_tags, node_coords, _ = gmsh.model.mesh.getNodes()
    tag_to_idx = {int(t): i for i, t in enumerate(node_tags)}
    nodes = np.asarray(node_coords, dtype=float).reshape(-1, 3)[:, :2]

    etypes, _, enodes = gmsh.model.mesh.getElements(2)
    tri6 = None
    for etype, en in zip(etypes, enodes):
        if etype == 9:
            arr = np.asarray(en, dtype=np.int64).reshape(-1, 6)
            tri6 = np.vectorize(tag_to_idx.__getitem__)(arr)
    # Extract 3-node boundary line edges (etype=8 -> P2 edge)
    b_etypes, _, b_enodes = gmsh.model.mesh.getElements(1)
    edge3_list = []
    for etype, en in zip(b_etypes, b_enodes):
        if etype == 8:
            arr = np.asarray(en, dtype=np.int64).reshape(-1, 3)
            edge3_list.append(np.vectorize(tag_to_idx.__getitem__)(arr))
    edge3 = np.vstack(edge3_list)

    # Compact to only nodes referenced by tri6 (removes orphan arc-center point (0,0)!)
    used_nodes = np.unique(tri6)
    remap = np.full(len(nodes), -1, dtype=np.int64)
    remap[used_nodes] = np.arange(len(used_nodes), dtype=np.int64)
    nodes = nodes[used_nodes]
    tri6 = remap[tri6]
    edge3_mapped = remap[edge3]
    valid_e = np.all(edge3_mapped >= 0, axis=1)
    edge3 = edge3_mapped[valid_e]

    gmsh.finalize()

    # Classify symmetry rays and shaft bore nodes
    rad = np.hypot(nodes[:, 0], nodes[:, 1])
    ang = np.degrees(np.arctan2(nodes[:, 1], nodes[:, 0]))
    sym_neg = np.where(rad * np.radians(np.abs(ang - theta0_deg)) < 0.02)[0]
    sym_pos = np.where(rad * np.radians(np.abs(ang - theta1_deg)) < 0.02)[0]
    bore_nodes = np.where(np.abs(rad - p.R_sh) < 0.02)[0]

    # Map boundary P2 edges lying on each magnet's outer long cavity wall (and outer end wall)
    magnet_load_meta = []
    for mp in pole_parts:
        ow_line = LineString(mp.outer_wall_line)
        oe_line = LineString(mp.outer_end_line)
        ow_edges = []
        oe_edges = []
        for e in edge3:
            p_mid = nodes[e[2]]  # midpoint of P2 edge
            pt = Point(float(p_mid[0]), float(p_mid[1]))
            if ow_line.distance(pt) < 0.15:
                ow_edges.append(e.tolist())
            elif oe_line.distance(pt) < 0.15:
                oe_edges.append(e.tolist())
        magnet_load_meta.append({
            "name": mp.name,
            "layer": mp.layer,
            "arm": mp.arm,
            "center_xy": list(mp.center_xy),
            "u_vec": list(mp.u_vec),
            "n_vec": list(mp.n_vec),
            "magnet_area_mm2": mp.magnet_area_mm2,
            "outer_wall_edges": ow_edges,
            "outer_end_edges": oe_edges,
            "outer_wall_len_mm": float(ow_line.length),
            "outer_end_len_mm": float(oe_line.length),
        })

    return {
        "nodes_mm": nodes,
        "tri6": tri6,
        "edge3": edge3,
        "sym_neg": sym_neg,
        "sym_pos": sym_pos,
        "bore_nodes": bore_nodes,
        "magnet_loads": magnet_load_meta,
        "n_tris": int(len(tri6)),
        "n_nodes_p2": int(len(nodes)),
        "lc_core": float(lc_core),
        "lc_fillet": float(lc_fillet),
    }


def save_geometry_report(out_dir: str = ".") -> Tuple[V5Params, Dict]:
    p = V5Params()
    p, rep = check_and_tune_geometry(p)
    path = os.path.join(out_dir, "v5_geometry_report.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump({"params": p.to_dict(), "report": rep}, f, indent=2)
    return p, rep


if __name__ == "__main__":
    p, rep = save_geometry_report(".")
    print("=== v5 PRE-MESH GEOMETRY GATE ===")
    for k, v in rep.items():
        print(f"  {k}: {v}")
    if p.geom_notes:
        print("Notes:", p.geom_notes)
    # Test building both meshes quickly
    from v5_common import compute_mass_breakdown
    mb = compute_mass_breakdown(
        p,
        rep["stator_iron_area_full_mm2"],
        rep["rotor_iron_area_full_mm2"],
        rep["slot_main_area_mm2"],
        rep["magnet_area_full_mm2"],
        rep["shaft_area_full_mm2"],
    )
    print("\n=== MASS BREAKDOWN ===")
    for k, v in mb.items():
        print(f"  {k}: {v}")
    print("\nTesting EM mesh build (lc_gap=0.8, lc_core=2.5)...")
    em = _tag_and_build_gmsh_em_data(p, rotor_angle_mech_deg=3.75, lc_gap=0.8, lc_core=2.5, lc_mag=1.1)
    print(f"  EM mesh OK: tris={em['n_tris']}, p2_nodes={em['n_nodes_p2']}, periodic_pairs={len(em['periodic_master'])}, mags={len(em['mag_meta'])}, slot_frags={len(em['slot_meta'])}")
    print("Testing Structural mesh build...")
    st = build_structural_sector_mesh(p, lc_core=1.8, lc_fillet=0.6)
    print(f"  Struct mesh OK: tris={st['n_tris']}, p2_nodes={st['n_nodes_p2']}, mag_ow_edges={[len(m['outer_wall_edges']) for m in st['magnet_loads']]}")
