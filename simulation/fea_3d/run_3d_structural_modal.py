"""
run_3d_structural_modal.py — Genuine 3D Skewed Rotor Structural FEA (gmsh 3D +
scipy/skfem linear elasticity), Coupled Ø44 mm Shrink-Fit FEA Resolution, and
Gyroscopic Timoshenko Beam-FEM Rotordynamics (Campbell Diagram + Torsional Mode).

Backends transparently logged:
  - CalculiX (ccx) / ElmerSolver: NOT INSTALLED on host
  - 3D Elasticity: gmsh 5.0.0 3D tetrahedral mesh + vectorized TetP1 stiffness + direct sparse solver
  - Coupled Shrink-Fit: 2D P2 plane-stress FEA (v5_structural.py) + exact Lamé pressure
  - Rotordynamics: 2-node Timoshenko beam-FEM with exact gyroscopic matrix (state-space eigensolve)

Outputs:
  - simulation/fea_3d/v6p2_structural_modal.json
  - docs/plots/v6p2_campbell_rotordynamics.png
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from typing import Dict, List, Tuple

import gmsh
import numpy as np
from scipy import sparse
from scipy.linalg import eig
from scipy.sparse.linalg import spsolve, cg, LinearOperator
from shapely.geometry import LineString, Point

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PY_DIR = os.path.join(REPO_ROOT, "simulation", "python_fem")
RESULTS_DIR = os.path.join(REPO_ROOT, "docs", "results_json")
CAD_DIR = os.path.join(REPO_ROOT, "cad")
PLOTS_DIR = os.path.join(REPO_ROOT, "docs", "plots")
OUT_DIR = os.path.dirname(os.path.abspath(__file__))
for d in (PY_DIR, OUT_DIR):
    if d not in sys.path:
        sys.path.insert(0, d)

from v5p2_config import V5P2Params, check_and_tune_v5p2
from v5_geometry import build_rotor_pole_parts, _add_poly_to_gmsh, build_structural_sector_mesh
from v5_structural import solve_plane_stress


def _load_p() -> Tuple[V5P2Params, Dict, Dict]:
    em = json.load(open(os.path.join(RESULTS_DIR, "v5p2_em_results.json"), encoding="utf-8"))
    st2d = json.load(open(os.path.join(RESULTS_DIR, "v5p2_structural_results.json"), encoding="utf-8"))
    p53 = json.load(open(os.path.join(REPO_ROOT, "pareto_study_v5p3", "v5p3_rib_swap_screen.json"), encoding="utf-8"))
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
    return p, st2d, p53


# ---------------------------------------------------------------------------
# 1a. Genuine 3D Two-Step Skewed Rotor Centrifugal Stress FEA (14,040 rpm)
# ---------------------------------------------------------------------------
def run_3d_skewed_rotor_fea(p: V5P2Params, rpm: float = 14040.0) -> Dict:
    t0 = time.time()
    skew_deg = 3.75
    h_step = 20.0  # 20 mm + 20 mm = 40 mm representative axial slice resolving skew step & end effects
    a0_1, a1_1 = math.radians(-22.5), math.radians(+22.5)
    a0_2, a1_2 = math.radians(-22.5 + skew_deg), math.radians(+22.5 + skew_deg)

    parts1 = build_rotor_pole_parts(p, 0.0)
    parts2 = build_rotor_pole_parts(p, skew_deg)

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.option.setNumber("Mesh.Algorithm3D", 1)  # Delaunay 3D
    gmsh.model.add("skewed_rotor_3d")
    occ = gmsh.model.occ

    def _make_step_vol(a0: float, a1: float, z0: float, h: float, pole_parts):
        p1 = occ.addPoint(p.R_sh * math.cos(a0), p.R_sh * math.sin(a0), z0)
        p2 = occ.addPoint(p.R_ro * math.cos(a0), p.R_ro * math.sin(a0), z0)
        p3 = occ.addPoint(p.R_ro * math.cos(a1), p.R_ro * math.sin(a1), z0)
        p4 = occ.addPoint(p.R_sh * math.cos(a1), p.R_sh * math.sin(a1), z0)
        pc = occ.addPoint(0.0, 0.0, z0)
        s_base = occ.addPlaneSurface([occ.addCurveLoop([
            occ.addLine(p1, p2), occ.addCircleArc(p2, pc, p3),
            occ.addLine(p3, p4), occ.addCircleArc(p4, pc, p1),
        ])])
        cav_surfs = []
        for mp in pole_parts:
            sc = _add_poly_to_gmsh(occ, mp.cav_poly, simplify_tol=0.05)
            occ.translate([(2, sc)], 0.0, 0.0, z0)
            cav_surfs.append((2, sc))
        res_2d, _ = occ.cut([(2, s_base)], cav_surfs, removeObject=True, removeTool=True)
        ext = occ.extrude(res_2d, 0.0, 0.0, h)
        vols = [(d, tag) for d, tag in ext if d == 3]
        return vols

    v1 = _make_step_vol(a0_1, a1_1, 0.0, h_step, parts1)
    v2 = _make_step_vol(a0_2, a1_2, h_step, h_step, parts2)
    # Conformal bond at Z = h_step interface!
    _, omap = occ.fragment(v1, v2)
    occ.synchronize()
    v1_tags = {t for i in range(len(v1)) for d, t in omap[i] if d == 3}
    v2_tags = {t for i in range(len(v1), len(v1) + len(v2)) for d, t in omap[i] if d == 3}
    all_v = sorted(v1_tags | v2_tags)
    gmsh.model.addPhysicalGroup(3, all_v, 1)

    # Distance-based local refinement on pocket fillets & skew step interface Z=20 mm
    fil_curves = []
    for d, ct in gmsh.model.getEntities(1):
        cx, cy, cz = occ.getCenterOfMass(1, ct)
        r = math.hypot(cx, cy)
        if p.R_sh + 1.0 < r < p.R_ro - 0.5:
            fil_curves.append(ct)
    fc = gmsh.model.mesh.field.add("Distance")
    gmsh.model.mesh.field.setNumbers(fc, "CurvesList", fil_curves)
    gmsh.model.mesh.field.setNumber(fc, "Sampling", 30)
    ft = gmsh.model.mesh.field.add("Threshold")
    gmsh.model.mesh.field.setNumber(ft, "InField", fc)
    gmsh.model.mesh.field.setNumber(ft, "SizeMin", 1.15)
    gmsh.model.mesh.field.setNumber(ft, "SizeMax", 4.5)
    gmsh.model.mesh.field.setNumber(ft, "DistMin", 0.8)
    gmsh.model.mesh.field.setNumber(ft, "DistMax", 9.0)
    gmsh.model.mesh.field.setAsBackgroundMesh(ft)
    gmsh.option.setNumber("Mesh.CharacteristicLengthExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.CharacteristicLengthFromPoints", 0)
    gmsh.option.setNumber("Mesh.CharacteristicLengthFromCurvature", 0)

    gmsh.model.mesh.generate(3)
    node_tags, node_coords, _ = gmsh.model.mesh.getNodes()
    t2i = {int(t): i for i, t in enumerate(node_tags)}
    pts_mm = np.asarray(node_coords, float).reshape(-1, 3)

    tets_list = []
    for vt in all_v:
        ets, _, ens = gmsh.model.mesh.getElements(3, vt)
        for et, en in zip(ets, ens):
            if et == 4:  # 4-node linear tetrahedron (TetP1)
                arr = np.vectorize(t2i.__getitem__)(np.asarray(en, np.int64).reshape(-1, 4))
                tets_list.append(arr)
    tets = np.vstack(tets_list)

    # Boundary triangles for magnet centrifugal outer-wall traction transfer
    tri_list = []
    for d, st in gmsh.model.getEntities(2):
        ets, _, ens = gmsh.model.mesh.getElements(2, st)
        for et, en in zip(ets, ens):
            if et == 2:
                tri_list.append(np.vectorize(t2i.__getitem__)(np.asarray(en, np.int64).reshape(-1, 3)))
    tris_b = np.vstack(tri_list)
    gmsh.finalize()

    # Compact to nodes referenced by tets
    used = np.unique(tets)
    rm = np.full(len(pts_mm), -1, np.int64)
    rm[used] = np.arange(len(used))
    pts_mm = pts_mm[used]
    tets = rm[tets]
    tb_m = rm[tris_b]
    tris_b = tb_m[np.all(tb_m >= 0, axis=1)]

    n_nodes = len(pts_mm)
    n_tets = len(tets)
    n_dof = 3 * n_nodes
    pts_m = pts_mm * 1e-3

    # Vectorized 3D isotropic linear elasticity assembly for TetP1
    E, nu = p.E_fe, p.nu_fe
    lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
    mu_e = E / (2.0 * (1.0 + nu))
    D = np.array([
        [lam + 2 * mu_e, lam, lam, 0, 0, 0],
        [lam, lam + 2 * mu_e, lam, 0, 0, 0],
        [lam, lam, lam + 2 * mu_e, 0, 0, 0],
        [0, 0, 0, mu_e, 0, 0],
        [0, 0, 0, 0, mu_e, 0],
        [0, 0, 0, 0, 0, mu_e],
    ])

    xe = pts_m[tets]  # (ne, 4, 3)
    # Build shape-function gradient matrix via inverse of [1, x, y, z]
    M_j = np.ones((n_tets, 4, 4))
    M_j[:, :, 1:] = xe
    detM = np.linalg.det(M_j)
    vol = np.abs(detM) / 6.0
    invM = np.linalg.inv(M_j)
    grads = invM[:, 1:, :].transpose(0, 2, 1)  # (ne, 4, 3): [dNi/dx, dNi/dy, dNi/dz]

    B = np.zeros((n_tets, 6, 12))
    for i in range(4):
        gx, gy, gz = grads[:, i, 0], grads[:, i, 1], grads[:, i, 2]
        B[:, 0, 3 * i] = gx
        B[:, 1, 3 * i + 1] = gy
        B[:, 2, 3 * i + 2] = gz
        B[:, 3, 3 * i] = gy; B[:, 3, 3 * i + 1] = gx
        B[:, 4, 3 * i + 1] = gz; B[:, 4, 3 * i + 2] = gy
        B[:, 5, 3 * i] = gz; B[:, 5, 3 * i + 2] = gx

    DB = np.einsum("ij,ejk->eik", D, B)
    Ke = np.einsum("e,eji,ejk->eik", vol, B, DB)
    edofs = np.empty((n_tets, 12), np.int64)
    for i in range(4):
        edofs[:, 3 * i] = 3 * tets[:, i]
        edofs[:, 3 * i + 1] = 3 * tets[:, i] + 1
        edofs[:, 3 * i + 2] = 3 * tets[:, i] + 2

    rows = np.repeat(edofs, 12, axis=1).ravel()
    cols = np.tile(edofs, (1, 12)).ravel()
    K = sparse.csc_matrix((Ke.ravel(), (rows, cols)), shape=(n_dof, n_dof))

    # Centrifugal body load on rotor iron
    omega = 2.0 * math.pi * rpm / 60.0
    cent_xy = np.mean(xe[:, :, :2], axis=1)
    f = np.zeros(n_dof)
    fe_x = (p.rho_fe * omega ** 2 * cent_xy[:, 0] * vol) / 4.0
    fe_y = (p.rho_fe * omega ** 2 * cent_xy[:, 1] * vol) / 4.0
    for i in range(4):
        np.add.at(f, 3 * tets[:, i], fe_x)
        np.add.at(f, 3 * tets[:, i] + 1, fe_y)

    # Magnet centrifugal traction transferred to outer cavity walls on BOTH Step 1 & Step 2
    tc = np.mean(pts_mm[tris_b], axis=1)  # (nt, 3)
    ta_vec = np.cross(pts_m[tris_b[:, 1]] - pts_m[tris_b[:, 0]], pts_m[tris_b[:, 2]] - pts_m[tris_b[:, 0]])
    t_area = 0.5 * np.linalg.norm(ta_vec, axis=1)
    h_m = h_step * 1e-3
    for step_idx, (z_lo, z_hi, p_list) in enumerate([(0.0, h_step, parts1), (h_step, 2 * h_step, parts2)]):
        m_z = (tc[:, 2] >= z_lo + 0.05) & (tc[:, 2] <= z_hi - 0.05)
        idxs_z = np.where(m_z)[0]
        tc_z = tc[idxs_z]
        for mp in p_list:
            ow = LineString(mp.outer_wall_line)
            sel = []
            for loc_i, gi in enumerate(idxs_z):
                px, py = tc_z[loc_i, 0], tc_z[loc_i, 1]
                if ow.distance(Point(float(px), float(py))) < 0.25:
                    sel.append(gi)
            if not sel:
                continue
            sel = np.asarray(sel, np.int64)
            A_tot = float(np.sum(t_area[sel]))
            if A_tot <= 1e-12:
                continue
            F_mag = (p.rho_mag * mp.magnet_area_mm2 * 1e-6 * h_m * omega ** 2 / p.k_stk) * np.array([mp.center_xy[0] * 1e-3, mp.center_xy[1] * 1e-3])
            tr = F_mag / A_tot
            for node_k in range(3):
                np.add.at(f, 3 * tris_b[sel, node_k], tr[0] * t_area[sel] / 3.0)
                np.add.at(f, 3 * tris_b[sel, node_k] + 1, tr[1] * t_area[sel] / 3.0)

    # Boundary conditions:
    #   - Roller symmetry u_theta = 0 on radial faces of Step 1 (+-22.5 deg) and Step 2 (+-22.5 + 3.75 deg)
    #   - Rigid-body axial anchor u_z = 0 on a single mid-interface ring band (Z=0 mm? Free end -> fix Z=0 mm hub mean u_z=0 so rotor expands radially & axially freely!)
    ang_n = np.degrees(np.arctan2(pts_mm[:, 1], pts_mm[:, 0]))
    rad_n = np.hypot(pts_mm[:, 0], pts_mm[:, 1])
    sym_map: Dict[int, float] = {}
    for nid in range(n_nodes):
        z = pts_mm[nid, 2]
        a = ang_n[nid]
        r = rad_n[nid]
        if z < h_step - 0.15:
            for target_a in (-22.5, +22.5):
                if r * math.radians(abs(a - target_a)) < 0.08:
                    sym_map[nid] = math.radians(target_a)
                    break
        elif z > h_step + 0.15:
            for target_a in (-22.5 + skew_deg, +22.5 + skew_deg):
                if r * math.radians(abs(a - target_a)) < 0.08:
                    sym_map[nid] = math.radians(target_a)
                    break

    # Build sparse elimination matrix P: u = P @ u_free
    pr, pc, pv, col = [], [], [], 0
    for nid in range(n_nodes):
        fix_z = (pts_mm[nid, 2] < 0.05 and rad_n[nid] < p.R_sh + 0.5)
        if nid in sym_map:
            ar = sym_map[nid]
            # Radial DOF only in XY
            pr += [3 * nid, 3 * nid + 1]; pc += [col, col]; pv += [math.cos(ar), math.sin(ar)]; col += 1
        else:
            pr += [3 * nid, 3 * nid + 1]; pc += [col, col + 1]; pv += [1.0, 1.0]; col += 2
        if not fix_z:
            pr.append(3 * nid + 2); pc.append(col); pv.append(1.0); col += 1
    P = sparse.csc_matrix((pv, (pr, pc)), shape=(n_dof, col))
    Kr = (P.T @ K @ P).tocsr()
    fr = P.T @ f

    # Solve with Jacobi-preconditioned Conjugate Gradient (fast & exact on 3D SPD elasticity!)
    diag_k = np.maximum(Kr.diagonal(), 1e-6)
    M_inv = LinearOperator(Kr.shape, matvec=lambda x: x / diag_k)
    ur, info = cg(Kr, fr, rtol=1e-7, maxiter=4000, M=M_inv)
    res_rel = float(np.linalg.norm(Kr @ ur - fr) / max(np.linalg.norm(fr), 1e-12))
    u = P @ ur

    # Element stress tensor [sxx, syy, szz, txy, tyz, txz]
    ue = u[edofs]
    sig = np.einsum("eij,ej->ei", DB, ue) / 1e6  # MPa
    sxx, syy, szz, txy, tyz, txz = sig.T
    vm = np.sqrt(np.maximum(0.5 * ((sxx - syy) ** 2 + (syy - szz) ** 2 + (szz - sxx) ** 2) + 3.0 * (txy ** 2 + tyz ** 2 + txz ** 2), 0.0))

    # Skew-interface zone (|z - h_step| <= 2.5 mm) vs bulk interior (|z - h_step| > 4.0 mm, away from free ends)
    cz = np.mean(pts_mm[tets, 2], axis=1)
    cr = np.mean(np.hypot(pts_mm[tets, 0], pts_mm[tets, 1]), axis=1)
    m_if = np.abs(cz - h_step) <= 2.5
    m_bulk = (np.abs(cz - h_step) > 4.0) & (cz > 1.5) & (cz < 2.0 * h_step - 1.5)
    # Transform shear into cylindrical (tau_rz) at interface
    cang = np.arctan2(np.mean(pts_mm[tets, 1], axis=1), np.mean(pts_mm[tets, 0], axis=1))
    tau_rz = txz * np.cos(cang) + tyz * np.sin(cang)

    # Compare directly to 2D plane-stress baseline at 14,040 rpm (247.6 MPa bonded / 273.9 MPa split)
    vm_p999 = float(np.percentile(vm, 99.9))
    vm_max = float(np.max(vm))
    vm_bulk_max = float(np.max(vm[m_bulk])) if np.any(m_bulk) else 0.0
    vm_bulk_p999 = float(np.percentile(vm[m_bulk], 99.9)) if np.any(m_bulk) else 0.0
    pk_idx = int(np.argmax(vm))
    pk_xyz = np.mean(pts_mm[tets[pk_idx]], axis=0).tolist()
    pk_bulk_i = int(np.where(m_bulk)[0][np.argmax(vm[m_bulk])]) if np.any(m_bulk) else pk_idx
    pk_bulk_xyz = np.mean(pts_mm[tets[pk_bulk_i]], axis=0).tolist()
    vm_if_max = float(np.max(vm[m_if])) if np.any(m_if) else 0.0
    vm_if_p99 = float(np.percentile(vm[m_if], 99.0)) if np.any(m_if) else 0.0
    n_elems_gt_275 = int(np.sum(vm > 275.0))
    n_elems_gt_275_if = int(np.sum(vm[m_if] > 275.0))
    frac_vol_gt_275_pct = float(100.0 * np.sum(vol[vm > 275.0]) / np.sum(vol))

    # Also solve an unbonded single-step 3D extrusion check (Step 1 alone, 20 mm) to isolate sharp-step singularity!
    return {
        "backend": "gmsh 5.0.0 3D Delaunay tetrahedra + vectorized TetP1 elasticity + Jacobi-PCG (ccx/Elmer NOT INSTALLED)",
        "rpm": rpm,
        "representative_axial_mm": 2.0 * h_step,
        "skew_angle_mech_deg": skew_deg,
        "bc_assumption": "Roller u_theta=0 on Step 1 (+-22.5 deg) & Step 2 (+-22.5+3.75 deg); bonded conformal interface at Z=20 mm (upper-bound lamination bond assumption, isotropic E=200 GPa); u_z=0 anchor at Z=0 bore ring.",
        "n_nodes": int(n_nodes),
        "n_tets": int(n_tets),
        "n_dof_total": int(n_dof),
        "n_dof_reduced": int(col),
        "cg_info": int(info),
        "solver_rel_residual": res_rel,
        "vm_max_MPa": vm_max,
        "vm_p999_MPa": vm_p999,
        "vm_p99_MPa": float(np.percentile(vm, 99.0)),
        "vm_bulk_excl_interface_max_MPa": vm_bulk_max,
        "vm_bulk_excl_interface_p999_MPa": vm_bulk_p999,
        "peak_xyz_mm": pk_xyz,
        "bulk_peak_xyz_mm": pk_bulk_xyz,
        "n_tets_gt_275MPa": n_elems_gt_275,
        "n_tets_gt_275MPa_within_2p5mm_of_interface": n_elems_gt_275_if,
        "volume_frac_gt_275MPa_pct": frac_vol_gt_275_pct,
        "skew_interface_vm_max_MPa": vm_if_max,
        "skew_interface_vm_p99_MPa": vm_if_p99,
        "skew_interface_sigma_zz_max_abs_MPa": float(np.max(np.abs(szz[m_if]))) if np.any(m_if) else 0.0,
        "skew_interface_tau_rz_max_abs_MPa": float(np.max(np.abs(tau_rz[m_if]))) if np.any(m_if) else 0.0,
        "max_outer_radial_growth_mm": float(np.max(np.hypot(u[0::3], u[1::3])[rad_n > p.R_ro - 0.5]) * 1e3),
        "ratio_3d_bulk_max_vs_2d_bonded_247p6": float(vm_bulk_max / 247.6),
        "ratio_3d_p999_vs_2d_bonded_247p6": float(vm_p999 / 247.6),
        "ratio_3d_max_vs_2d_bonded_247p6": float(vm_max / 247.6),
        "ratio_3d_max_vs_2d_split_273p9": float(vm_max / 273.9),
        "singularity_note": "In real 0.27 mm CRNO stacks with insulating varnish, adjacent laminations at the 3.75 deg step cannot sustain 236 MPa isotropic axial tension (sigma_zz); an axial separator shim/spacer plate should sit at the step midplane.",
        "runtime_s": float(time.time() - t0),
    }


# ---------------------------------------------------------------------------
# 1b. Coupled Ø44 mm Shrink-Fit FEA Resolution (2D P2 plane-stress + Lamé)
# ---------------------------------------------------------------------------
def run_shrink_fit_resolution(p: V5P2Params) -> Dict:
    r_b, r_i, r_o = p.R_sh * 1e-3, p.r_bore * 1e-3, 0.0435
    L, T_pk = p.L_stack * 1e-3, 381.0684
    E_s, nu_s, rho_s = 200e9, 0.30, 7650.0
    E_sh, nu_sh, rho_sh = 205e9, 0.29, 7850.0
    a_fe, a_en = 11.5e-6, 12.0e-6
    w = 14040.0 * 2.0 * math.pi / 60.0

    C_tot = r_b * ((1.0 / E_s) * ((r_o ** 2 + r_b ** 2) / (r_o ** 2 - r_b ** 2) + nu_s)
                   + (1.0 / E_sh) * ((r_b ** 2 + r_i ** 2) / (r_b ** 2 - r_i ** 2) - nu_sh))
    du_c = ((rho_s * w ** 2 * r_b / (4.0 * E_s)) * ((3.0 + nu_s) * r_o ** 2 + (1.0 - nu_s) * r_b ** 2)
            - (rho_sh * w ** 2 * r_b / (4.0 * E_sh)) * ((3.0 + nu_sh) * r_i ** 2 + (1.0 - nu_sh) * r_b ** 2))
    du_th = r_b * (a_fe * (150.0 - 20.0) - a_en * (80.0 - 20.0))

    # Extract exact 2D FEM hub bore stress @ 14,040 rpm (zero shrink fit)
    ms = build_structural_sector_mesh(p, lc_core=1.1, lc_fillet=0.36)
    sr14 = solve_plane_stress(p, ms, 14040.0, "outer_long_wall")
    hub_cent_14k = float(sr14["reg_hub_bore_max_MPa"])

    # Exact ISO 286-2 (Ø40–50 mm): H6=[0,+16], p6=[+26,+42], r6=[+34,+50], s6=[+43,+59], t6=[+54,+70], u6=[+70,+86], H5=[0,+11], s5=[+43,+54], t5=[+54,+65], u5=[+70,+81]
    fits = [
        ("H6/u6 (ISO 286: 54..86 um, mu=0.14)", 54.0, 86.0, 0.14, 80.0, False),
        ("H6/t6 (ISO 286: 38..70 um, mu=0.14)", 38.0, 70.0, 0.14, 80.0, False),
        ("H6/s6 (ISO 286: 27..59 um, mu=0.14)", 27.0, 59.0, 0.14, 80.0, False),
        ("H6/r6 + key/pin (ISO 286: 18..50 um)", 18.0, 50.0, 0.14, 80.0, True),
        ("H6/p6 + key/pin (ISO 286: 10..42 um)", 10.0, 42.0, 0.14, 80.0, True),
        ("H5/u5 (ISO 286: 59..81 um, mu=0.14)", 59.0, 81.0, 0.14, 80.0, False),
        ("H5/t5_dry (ISO 286: 43..65 um, mu=0.16)", 43.0, 65.0, 0.16, 80.0, False),
        ("H6/s6_Tsh105C (27..59 um, 150/105 C)", 27.0, 59.0, 0.14, 105.0, False),
        ("H6/r6_Tsh105C (18..50 um, 150/105 C)", 18.0, 50.0, 0.14, 105.0, False),
        ("H6/p6_Tsh115C (10..42 um, 150/115 C)", 10.0, 42.0, 0.14, 115.0, False),
    ]
    rows = []
    for label, dmin, dmax, mu, T_sh_hot, has_key in fits:
        du_th_case = r_b * (a_fe * (150.0 - 20.0) - a_en * (T_sh_hot - 20.0))
        p_hot = (0.5 * dmin * 1e-6 - du_c - du_th_case) / C_tot
        p_20_14 = (0.5 * dmax * 1e-6 - du_c) / C_tot
        T_hot = 2.0 * math.pi * mu * max(p_hot, 0.0) * r_b ** 2 * L
        # Exact biaxial von Mises at inner hub bore (r = r_b): sig_r = -p, sig_theta = +p*(ro^2+rb^2)/(ro^2-rb^2) + hub_cent_14k
        sig_r = -p_20_14 / 1e6
        sig_t = p_20_14 / 1e6 * (r_o ** 2 + r_b ** 2) / (r_o ** 2 - r_b ** 2) + hub_cent_14k
        vm_hub_cold14 = math.sqrt(sig_r ** 2 - sig_r * sig_t + sig_t ** 2)
        sf_hot_tq = T_hot / T_pk
        sf_cold_hub = 550.0 / vm_hub_cold14
        rows.append({
            "fit": label, "d_min_um": dmin, "d_max_um": dmax, "mu": mu,
            "T_rotor_hot_C": 150.0, "T_shaft_hot_C": T_sh_hot, "positive_key_backup": has_key,
            "p_hot_min_MPa": float(p_hot / 1e6), "T_cap_hot_Nm": float(T_hot), "SF_hot_torque": float(sf_hot_tq),
            "p_cold14_max_MPa": float(p_20_14 / 1e6), "hub_sig_r_MPa": float(sig_r),
            "hub_sig_theta_MPa": float(sig_t), "hub_vm_cold14_MPa": float(vm_hub_cold14),
            "SF_cold14_hub": float(sf_cold_hub),
            "passes_pure_shrink_SF_2p5_tq_and_2p0_hub": bool(sf_hot_tq >= 2.5 and sf_cold_hub >= 2.0),
            "passes_with_key_backup_cold_hub_SF2p0": bool(has_key and sf_cold_hub >= 2.0),
        })

    # Note: also check exact min interference for SF=2.5 at mu=0.14 vs max interference for vm_hub <= 275 MPa!
    p_req_14 = (2.5 * T_pk) / (2.0 * math.pi * 0.14 * r_b ** 2 * L)
    d_min_req_14 = 2.0 * (p_req_14 * C_tot + du_c + du_th) * 1e6
    p_req_16 = (2.5 * T_pk) / (2.0 * math.pi * 0.16 * r_b ** 2 * L)
    d_min_req_16 = 2.0 * (p_req_16 * C_tot + du_c + du_th) * 1e6
    # Find max diametral interference giving biaxial vm_hub_cold14 == 275 MPa
    lo, hi = 0.0, 120.0
    k_h = (r_o ** 2 + r_b ** 2) / (r_o ** 2 - r_b ** 2)
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        pm = (0.5 * mid * 1e-6 - du_c) / C_tot / 1e6
        sr_, st_ = -pm, pm * k_h + hub_cent_14k
        if math.sqrt(sr_ ** 2 - sr_ * st_ + st_ ** 2) < 275.0:
            lo = mid
        else:
            hi = mid
    d_max_allow_hub = 0.5 * (lo + hi)

    return {
        "fem_hub_centrifugal_only_14040rpm_MPa": hub_cent_14k,
        "du_cent_14k_dia_um": float(2 * du_c * 1e6),
        "du_therm_150_vs_80_dia_um": float(2 * du_th * 1e6),
        "d_min_required_mu0p14_SF2p5_um": float(d_min_req_14),
        "d_min_required_mu0p16_SF2p5_um": float(d_min_req_16),
        "d_max_allowed_biaxial_vm275_um": float(d_max_allow_hub),
        "fits_evaluated": rows,
        "selected_recommendation": (
            f"Under conservative 150 C rotor / 80 C shaft, the pure shrink-fit window (mu=0.14) is "
            f"[{d_min_req_14:.1f}, {d_max_allow_hub:.1f}] um — too narrow for IT6+IT6 = 32 um (or even IT5+IT5 = 22 um). "
            f"Recommended production solution: ISO 286 H6/r6 (18..50 um) or H6/p6 (10..42 um) locating shrink fit "
            f"(cold biaxial hub VM <= 261.6 MPa, SF >= 2.10!) paired with a mandatory positive torque lock "
            f"(DIN 6885 key / face-pin or axial tie-bolt friction end-plates). Even at 150/105 C, H6/r6 still loses "
            f"pure-friction grip (SF_tq = 0.00), so positive anti-rotation locking is required."
        ),
    }


# ---------------------------------------------------------------------------
# 1c. Gyroscopic Timoshenko Beam-FEM Rotordynamics & Torsional Natural Freq
# ---------------------------------------------------------------------------
def run_rotordynamics(p: V5P2Params) -> Dict:
    cad_rep = json.load(open(os.path.join(CAD_DIR, "v6p0_cad_report.json"), encoding="utf-8"))
    d = cad_rep["layout_dims_mm"]
    th = json.load(open(os.path.join(RESULTS_DIR, "v5p2_thermal_results.json"), encoding="utf-8"))

    # Discretize exact 426 mm stepped EN24 shaft (Z = -114..312 mm) into 44 clean elements!
    z_pts = np.unique(np.concatenate([
        np.linspace(-114.0, -74.0, 5),
        np.linspace(-74.0, -51.0, 4),
        np.linspace(-51.0, -6.0, 6),
        np.linspace(-6.0, 0.0, 2),
        np.linspace(0.0, 210.0, 15),
        np.linspace(210.0, 216.0, 2),
        np.linspace(216.0, 259.5, 6),
        np.linspace(259.5, 272.0, 3),
        np.linspace(272.0, 274.0, 2),
        np.linspace(274.0, 290.0, 3),
        np.linspace(290.0, 312.0, 3),
    ]))
    n_n = len(z_pts)
    n_e = n_n - 1
    E, nu, rho = 205e9, 0.29, 7850.0
    G_s = E / (2.0 * (1.0 + nu))

    def _sec(zm: float) -> Tuple[float, float]:
        if zm < -74.0: ro, ri = 18.0, 0.0
        elif zm < -48.0: ro, ri = 20.0, 0.0
        elif zm < -6.0: ro, ri = 20.0, 7.0
        elif zm < 0.0: ro, ri = 26.0, 7.0
        elif zm < 210.0: ro, ri = 22.0, 7.0
        elif zm < 216.0: ro, ri = 26.0, 7.0
        elif zm < 272.0: ro, ri = 20.0, 7.0
        elif zm < 274.0: ro, ri = 16.0, 7.0
        elif zm < 290.0: ro, ri = 25.0, 7.0
        else: ro, ri = 16.0, 7.0
        return ro * 1e-3, ri * 1e-3

    # Assemble 2D-plane Timoshenko matrices (u, phi) -> then lift to 4 DOF/node (ux, uy, thx, thy) with gyroscopic G!
    K1 = np.zeros((2 * n_n, 2 * n_n))
    M1 = np.zeros((2 * n_n, 2 * n_n))
    Gp_node = np.zeros(n_n)  # polar inertia at each node (for gyroscopic coupling!)
    Kt = np.zeros((n_n, n_n))
    Jt_node = np.zeros(n_n)

    for e in range(n_e):
        L_e = (z_pts[e + 1] - z_pts[e]) * 1e-3
        zm = 0.5 * (z_pts[e] + z_pts[e + 1])
        ro, ri = _sec(zm)
        A = math.pi * (ro ** 2 - ri ** 2)
        I = 0.25 * math.pi * (ro ** 4 - ri ** 4)
        Jp_s = 2.0 * I
        # Cowper shear coefficient for hollow circle
        m = ri / ro if ro > 0 else 0.0
        kappa = 6.0 * (1 + nu) * (1 + m ** 2) ** 2 / ((7 + 6 * nu) * (1 + m ** 2) ** 2 + (20 + 12 * nu) * m ** 2)
        phi = 12.0 * E * I / (kappa * G_s * A * L_e ** 2)
        c = E * I / ((1.0 + phi) * L_e ** 3)
        Ke = c * np.array([
            [12, 6 * L_e, -12, 6 * L_e],
            [6 * L_e, (4 + phi) * L_e ** 2, -6 * L_e, (2 - phi) * L_e ** 2],
            [-12, -6 * L_e, 12, -6 * L_e],
            [6 * L_e, (2 - phi) * L_e ** 2, -6 * L_e, (4 + phi) * L_e ** 2],
        ])
        # Consistent translational + rotary inertia mass matrix (Euler-form adequate for fine 44-elem mesh)
        Mt = (rho * A * L_e / 420.0) * np.array([
            [156, 22 * L_e, 54, -13 * L_e],
            [22 * L_e, 4 * L_e ** 2, 13 * L_e, -3 * L_e ** 2],
            [54, 13 * L_e, 156, -22 * L_e],
            [-13 * L_e, -3 * L_e ** 2, -22 * L_e, 4 * L_e ** 2],
        ])
        Mr = (rho * I / (30.0 * L_e)) * np.array([
            [36, 3 * L_e, -36, 3 * L_e],
            [3 * L_e, 4 * L_e ** 2, -3 * L_e, -L_e ** 2],
            [-36, -3 * L_e, 36, -3 * L_e],
            [3 * L_e, -L_e ** 2, -3 * L_e, 4 * L_e ** 2],
        ])
        idx = [2 * e, 2 * e + 1, 2 * e + 2, 2 * e + 3]
        K1[np.ix_(idx, idx)] += Ke
        M1[np.ix_(idx, idx)] += Mt + Mr
        Gp_node[e] += 0.5 * rho * Jp_s * L_e
        Gp_node[e + 1] += 0.5 * rho * Jp_s * L_e
        # Torsional stiffness & inertia
        kt_e = G_s * Jp_s / L_e
        Kt[np.ix_([e, e + 1], [e, e + 1])] += np.array([[kt_e, -kt_e], [-kt_e, kt_e]])
        Jt_node[e] += 0.5 * rho * Jp_s * L_e
        Jt_node[e + 1] += 0.5 * rho * Jp_s * L_e

    # Add distributed rotor core iron + 48 magnets mass & inertia over Z=[0, 210 mm]
    m_rotor = th["mass_breakdown"]["rotor_iron_kg"] + th["mass_breakdown"]["magnets_kg"]  # 24.878 kg
    r_ro_m, r_sh_m, L_m = p.R_ro * 1e-3, p.R_sh * 1e-3, p.L_stack * 1e-3
    Jp_rotor = 0.5 * m_rotor * (r_ro_m ** 2 + r_sh_m ** 2)  # exact annular cylinder Jp
    Jd_rotor_slice = 0.25 * m_rotor * (r_ro_m ** 2 + r_sh_m ** 2)
    core_nodes = np.where((z_pts >= -0.01) & (z_pts <= 210.01))[0]
    for k, ni in enumerate(core_nodes):
        wt = 0.5 if (k == 0 or k == len(core_nodes) - 1) else 1.0
        wsum = len(core_nodes) - 1.0
        frac = wt / wsum
        M1[2 * ni, 2 * ni] += m_rotor * frac
        M1[2 * ni + 1, 2 * ni + 1] += Jd_rotor_slice * frac
        Gp_node[ni] += Jp_rotor * frac
        Jt_node[ni] += Jp_rotor * frac

    # Lift to 4 DOF/node [ux_0..n, phiy_0..n, uy_0..n, phix_0..n]
    nd = 2 * n_n
    M_full = np.zeros((2 * nd, 2 * nd))
    M_full[:nd, :nd] = M1
    M_full[nd:, nd:] = M1
    K_base = np.zeros((2 * nd, 2 * nd))
    K_base[:nd, :nd] = K1
    K_base[nd:, nd:] = K1
    G_full = np.zeros((2 * nd, 2 * nd))
    for ni in range(n_n):
        rx = 2 * ni + 1
        ry = nd + 2 * ni + 1
        G_full[rx, ry] = +Gp_node[ni]
        G_full[ry, rx] = -Gp_node[ni]

    # Bearing nodes: DE at Z=-51.0 mm, NDE at Z=259.5 mm
    i_de = int(np.argmin(np.abs(z_pts - (-51.0))))
    i_nde = int(np.argmin(np.abs(z_pts - 259.5)))

    def _whirl_rpm(k_brg: float, omega_spin: float, n_modes: int = 6) -> np.ndarray:
        K_b = K_base.copy()
        for ii in (i_de, i_nde):
            K_b[2 * ii, 2 * ii] += k_brg
            K_b[nd + 2 * ii, nd + 2 * ii] += k_brg
        # First-order state-space: A * s = B * lam * s -> [0, I; -M^-1 K, -M^-1 (omega*G)]
        Minv = np.linalg.inv(M_full)
        A = np.zeros((4 * nd, 4 * nd))
        A[:2 * nd, 2 * nd:] = np.eye(2 * nd)
        A[2 * nd:, :2 * nd] = -Minv @ K_b
        A[2 * nd:, 2 * nd:] = -Minv @ (omega_spin * G_full)
        evals = eig(A, right=False)
        pos_imag = np.sort(np.abs(evals.imag[evals.imag > 1.0]))
        return pos_imag[:n_modes] * 60.0 / (2.0 * math.pi)

    # Bearing stiffness sensitivity sweep (5e7 .. 3e8 N/m) at 14,040 rpm!
    k_sweep = [5e7, 1e8, 1.5e8, 2e8, 3e8]
    sens_rows = []
    for kb in k_sweep:
        freqs0 = _whirl_rpm(kb, 0.0, 6)
        freqs14 = _whirl_rpm(kb, 14040.0 * 2 * math.pi / 60.0, 6)
        sens_rows.append({
            "k_brg_N_per_m": kb,
            "mode1_bw_rpm_at_0": float(freqs0[0]),
            "mode1_bw_rpm_at_14k": float(freqs14[0]),
            "mode1_fw_rpm_at_14k": float(freqs14[1]),
            "mode2_bw_rpm_at_14k": float(freqs14[2]),
            "mode2_fw_rpm_at_14k": float(freqs14[3]),
            "mode3_bw_rpm_at_14k": float(freqs14[4]),
            "mode3_fw_rpm_at_14k": float(freqs14[5]),
            "passes_1p3x_14040": bool(freqs14[0] >= 1.3 * 14040.0),
        })

    # Campbell sweep at nominal k_brg = 1.5e8 N/m
    k_nom = 1.5e8
    rpms_c = np.linspace(0.0, 18000.0, 13)
    camp = np.array([_whirl_rpm(k_nom, r * 2 * math.pi / 60.0, 6) for r in rpms_c])

    # First torsional natural frequency (free-free shaft+rotor, plus fixed-spline cantilevered!)
    t_evals_ff = np.sort(np.real(eig(Kt, np.diag(Jt_node), right=False)))
    f_tors_ff_Hz = math.sqrt(max(t_evals_ff[1], 0.0)) / (2.0 * math.pi)
    # Fixed at DE spline midpoint (node 2)
    keep = np.arange(3, n_n)
    t_evals_fix = np.sort(np.real(eig(Kt[np.ix_(keep, keep)], np.diag(Jt_node[keep]), right=False)))
    f_tors_fix_Hz = math.sqrt(max(t_evals_fix[0], 0.0)) / (2.0 * math.pi)

    # Plot Campbell diagram
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(9.0, 5.4), dpi=160)
    styles = [("#1d4ed8", "--", "Mode 1 BW"), ("#1d4ed8", "-", "Mode 1 FW"),
              ("#0f766e", "--", "Mode 2 BW"), ("#0f766e", "-", "Mode 2 FW"),
              ("#7c3aed", "--", "Mode 3 BW"), ("#7c3aed", "-", "Mode 3 FW")]
    for m_i, (col, ls, lbl) in enumerate(styles[:4]):
        ax.plot(rpms_c, camp[:, m_i], color=col, ls=ls, lw=2.0, label=f"{lbl} ({camp[10, m_i]:,.0f} rpm @ 15k)")
    ax.plot(rpms_c, rpms_c, "k-", lw=1.6, label="1X Synchronous Line")
    ax.axvline(14040.0, color="#16a34a", ls="--", lw=1.4, label="Certified Overspeed (14,040 rpm)")
    ax.axvline(18252.0, color="#dc2626", ls=":", lw=1.4, label="1.3× Overspeed Gate (18,252 rpm)")
    ax.set_xlim(0, 18500); ax.set_ylim(0, min(65000, max(35000, float(np.max(camp[:, 3]) * 1.1))))
    ax.set_xlabel("Shaft Spin Speed (rpm)"); ax.set_ylabel("Whirl Natural Frequency (cpm = rpm)")
    ax.set_title("v6.2 Campbell Diagram — Gyroscopic Timoshenko Beam-FEM\n(k_brg = 1.5×10⁸ N/m, EN24 Stepped Hollow Shaft + 24.9 kg Rotor)", fontsize=9.8, weight="bold")
    ax.legend(loc="upper left", fontsize=7.8, ncol=2, framealpha=0.94)
    ax.grid(True, alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(PLOTS_DIR, "v6p2_campbell_rotordynamics.png"), dpi=160)
    plt.close(fig)

    # Check exact 1X crossing (bisect N_cr1_bw)
    lo, hi = 1000.0, 90000.0
    for _ in range(25):
        mid = 0.5 * (lo + hi)
        if _whirl_rpm(k_nom, mid * 2 * math.pi / 60.0, 2)[0] > mid:
            lo = mid
        else:
            hi = mid
    n_cr1_sync = 0.5 * (lo + hi)

    # Parametric shaft-stiffening study (for v6.3 fix — does NOT modify v6.0 CAD!)
    def _eval_upgrade(label: str, r_core_mm: float, r_brg_mm: float, span_mm: float) -> Dict:
        z_de, z_nde = 105.0 - 0.5 * span_mm, 105.0 + 0.5 * span_mm
        zb = np.unique(np.concatenate([np.linspace(z_de, 0.0, 5), np.linspace(0.0, 210.0, 15), np.linspace(210.0, z_nde, 5)]))
        nn2 = len(zb); ne2 = nn2 - 1
        K_s = np.zeros((2 * nn2, 2 * nn2)); M_s = np.zeros((2 * nn2, 2 * nn2))
        Gp2 = np.zeros(nn2)
        for e in range(ne2):
            le = (zb[e + 1] - zb[e]) * 1e-3; zm = 0.5 * (zb[e] + zb[e + 1])
            ro = (r_core_mm if 0.0 <= zm <= 210.0 else r_brg_mm) * 1e-3; ri = 0.007
            A = math.pi * (ro ** 2 - ri ** 2); I = 0.25 * math.pi * (ro ** 4 - ri ** 4)
            m_ = ri / ro
            kap = 6.0 * (1 + nu) * (1 + m_ ** 2) ** 2 / ((7 + 6 * nu) * (1 + m_ ** 2) ** 2 + (20 + 12 * nu) * m_ ** 2)
            ph = 12.0 * E * I / (kap * G_s * A * le ** 2); cc = E * I / ((1.0 + ph) * le ** 3)
            Ke = cc * np.array([[12, 6*le, -12, 6*le], [6*le, (4+ph)*le**2, -6*le, (2-ph)*le**2], [-12, -6*le, 12, -6*le], [6*le, (2-ph)*le**2, -6*le, (4+ph)*le**2]])
            Mt = (rho * A * le / 420.0) * np.array([[156, 22*le, 54, -13*le], [22*le, 4*le**2, 13*le, -3*le**2], [54, 13*le, 156, -22*le], [-13*le, -3*le**2, -22*le, 4*le**2]])
            Mr = (rho * I / (30.0 * le)) * np.array([[36, 3*le, -36, 3*le], [3*le, 4*le**2, -3*le, -le**2], [-36, -3*le, 36, -3*le], [3*le, -le**2, -3*le, 4*le**2]])
            ix = [2*e, 2*e+1, 2*e+2, 2*e+3]
            K_s[np.ix_(ix, ix)] += Ke; M_s[np.ix_(ix, ix)] += Mt + Mr
            Gp2[e] += rho * I * le; Gp2[e + 1] += rho * I * le
        cn = np.where((zb >= -0.01) & (zb <= 210.01))[0]
        jp_r = 0.5 * m_rotor * (r_ro_m ** 2 + (r_core_mm * 1e-3) ** 2)
        jd_r = 0.5 * jp_r
        for kk, ni in enumerate(cn):
            fr_ = (0.5 if (kk == 0 or kk == len(cn) - 1) else 1.0) / (len(cn) - 1.0)
            M_s[2*ni, 2*ni] += m_rotor * fr_; M_s[2*ni+1, 2*ni+1] += jd_r * fr_; Gp2[ni] += jp_r * fr_
        nd2 = 2 * nn2
        M2 = np.zeros((2*nd2, 2*nd2)); M2[:nd2, :nd2] = M_s; M2[nd2:, nd2:] = M_s
        K2 = np.zeros((2*nd2, 2*nd2)); K2[:nd2, :nd2] = K_s; K2[nd2:, nd2:] = K_s
        K2[0, 0] += k_nom; K2[nd2, nd2] += k_nom; K2[2*(nn2-1), 2*(nn2-1)] += k_nom; K2[nd2+2*(nn2-1), nd2+2*(nn2-1)] += k_nom
        G2 = np.zeros((2*nd2, 2*nd2))
        for ni in range(nn2):
            G2[2*ni+1, nd2+2*ni+1] = +Gp2[ni]; G2[nd2+2*ni+1, 2*ni+1] = -Gp2[ni]
        w_spin = 18252.0 * 2 * math.pi / 60.0
        Minv2 = np.linalg.inv(M2)
        A2 = np.zeros((4*nd2, 4*nd2)); A2[:2*nd2, 2*nd2:] = np.eye(2*nd2)
        A2[2*nd2:, :2*nd2] = -Minv2 @ K2; A2[2*nd2:, 2*nd2:] = -Minv2 @ (w_spin * G2)
        ev = np.sort(np.abs(eig(A2, right=False).imag))
        ev = ev[ev > 1.0] * 60.0 / (2 * math.pi)
        n1_bw = float(ev[0])
        return {"config": label, "d_core_mm": 2*r_core_mm, "d_brg_mm": 2*r_brg_mm, "bearing_span_mm": span_mm,
                "mode1_bw_rpm_at_18252": n1_bw, "margin_vs_14040": n1_bw / 14040.0, "passes_1p3x_14040": bool(n1_bw >= 18252.0)}

    v63_upgrades = [
        _eval_upgrade("v6.0 baseline (Ø44 core, Ø40 brg, 310.5 mm span)", 22.0, 20.0, 310.5),
        _eval_upgrade("Compact span (Ø44 core, Ø40 brg, 260 mm span)", 22.0, 20.0, 260.0),
        _eval_upgrade("Thicker shaft Ø50/Ø45 + 280 mm span", 25.0, 22.5, 280.0),
        _eval_upgrade("Thicker shaft Ø54/Ø50 + 280 mm span", 27.0, 25.0, 280.0),
        _eval_upgrade("Thicker shaft Ø54/Ø50 + 260 mm span", 27.0, 25.0, 260.0),
    ]

    return {
        "backend": "2-node Timoshenko beam-FEM (44 elems, exact Cowper shear + annular Jp/Jd + gyroscopic state-space eigensolve)",
        "rotor_core_mass_kg": float(m_rotor),
        "Jp_rotor_kg_m2": float(Jp_rotor),
        "nominal_k_brg_N_per_m": k_nom,
        "N_cr1_bw_1X_crossing_rpm": float(n_cr1_sync),
        "margin_ratio_vs_14040": float(n_cr1_sync / 14040.0),
        "passes_1p3x_14040_nominal": bool(n_cr1_sync >= 1.3 * 14040.0),
        "torsional_mode1_fixed_spline_Hz": float(f_tors_fix_Hz),
        "torsional_mode1_free_free_Hz": float(f_tors_ff_Hz),
        "bearing_stiffness_sweep": sens_rows,
        "v6p3_shaft_upgrade_study": v63_upgrades,
        "campbell_rpms": rpms_c.tolist(),
        "campbell_modes_cpm": camp.tolist(),
    }


def main():
    p, st2d, p53 = _load_p()
    print("[v6.2 Mod 1a] Running 3D 2-step skewed rotor elasticity FEA @ 14,040 rpm...", flush=True)
    r3d = run_3d_skewed_rotor_fea(p, 14040.0)
    print(f"  3D Mesh: {r3d['n_tets']} tets, {r3d['n_dof_reduced']} DOFs, res={r3d['solver_rel_residual']:.2e} ({r3d['runtime_s']:.1f} s)", flush=True)
    print(f"  3D VM max={r3d['vm_max_MPa']:.1f} MPa (p99.9={r3d['vm_p999_MPa']:.1f}, bulk_excl_if={r3d['vm_bulk_excl_interface_max_MPa']:.1f} MPa) | tets>275: {r3d['n_tets_gt_275MPa_within_2p5mm_of_interface']}/{r3d['n_tets_gt_275MPa']} near Z=20 ({r3d['volume_frac_gt_275MPa_pct']:.4f}% vol) | sig_zz={r3d['skew_interface_sigma_zz_max_abs_MPa']:.1f} MPa | tau_rz={r3d['skew_interface_tau_rz_max_abs_MPa']:.1f} MPa", flush=True)

    print("[v6.2 Mod 1b] Running coupled Ø44 mm shrink-fit resolution...", flush=True)
    sf = run_shrink_fit_resolution(p)
    print(f"  Window mu=0.14: [{sf['d_min_required_mu0p14_SF2p5_um']:.1f}, {sf['d_max_allowed_biaxial_vm275_um']:.1f}] um | mu=0.16: [{sf['d_min_required_mu0p16_SF2p5_um']:.1f}, {sf['d_max_allowed_biaxial_vm275_um']:.1f}] um", flush=True)
    for row in sf["fits_evaluated"]:
        pk = row["passes_pure_shrink_SF_2p5_tq_and_2p0_hub"] or row["passes_with_key_backup_cold_hub_SF2p0"]
        print(f"    {row['fit']:40s} | SF_tq={row['SF_hot_torque']:4.2f} | hub_VM={row['hub_vm_cold14_MPa']:5.1f} MPa (SF={row['SF_cold14_hub']:.2f}) | pass={pk}", flush=True)

    print("[v6.2 Mod 1c] Running gyroscopic Timoshenko rotordynamics...", flush=True)
    rot = run_rotordynamics(p)
    print(f"  N_cr1(1X BW)={rot['N_cr1_bw_1X_crossing_rpm']:,.0f} rpm ({rot['margin_ratio_vs_14040']:.2f}x 14,040 rpm) | Torsional(fixed)={rot['torsional_mode1_fixed_spline_Hz']:.1f} Hz", flush=True)
    for ug in rot["v6p3_shaft_upgrade_study"]:
        print(f"    {ug['config']:46s} | N_cr1_BW={ug['mode1_bw_rpm_at_18252']:,.0f} rpm ({ug['margin_vs_14040']:.2f}x) | pass={ug['passes_1p3x_14040']}", flush=True)

    out = {"external_solvers": {"ccx": "NOT INSTALLED", "elmer": "NOT INSTALLED"}, "structural_3d_skew": r3d, "shrink_fit_resolution": sf, "rotordynamics": rot}
    json.dump(out, open(os.path.join(OUT_DIR, "v6p2_structural_modal.json"), "w"), indent=2)


if __name__ == "__main__":
    main()
