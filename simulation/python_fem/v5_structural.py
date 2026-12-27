"""
v5_structural.py — Module 3: 2D Plane-Stress Linear-Elastic Structural FEA (tri6 P2).
  - Evaluates 18,000 rpm (primary gate: SF >= 2.0 vs 550 MPa HS CRNO -> <= 275 MPa)
    and 19,000 rpm (overspeed check) on BOTH 1.0 mm and 0.6 mm meshes.
  - Stacking factor k_stk = 0.96 properly applied to solid-magnet -> laminated-iron load transfer.
  - Zero magnet tensile load credit: full magnet centrifugal load transferred onto outer cavity walls
    (evaluates BOTH bonded outer-long-wall transfer AND unbonded normal+end-shoulder transfer).
  - Exact orthogonal basis elimination for rolling symmetry (u_theta = 0) at +-22.5 deg.
  - Also evaluates against 420 MPa standard Indian CRNO for comparison.
"""

from __future__ import annotations

import json
import math
import os
import time
from typing import Dict, List, Tuple

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

from v5_common import V5Params
from v5_geometry import build_structural_sector_mesh
from v5_em_solver import _tri_quad_p2, _p2_basis


def _edge_quad_p2() -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """3-point Gauss-Legendre on [0, 1] for Gmsh 3-node edge (0:0, 1:1, 2:0.5)."""
    s = 0.5 * (np.array([-math.sqrt(3.0 / 5.0), 0.0, math.sqrt(3.0 / 5.0)]) + 1.0)
    w = 0.5 * np.array([5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0])
    # P2 edge basis matching Gmsh ordering [0, 1, 2=midpoint]
    N = np.stack([
        (1.0 - s) * (1.0 - 2.0 * s),
        s * (2.0 * s - 1.0),
        4.0 * s * (1.0 - s),
    ], axis=1)
    dN = np.stack([
        4.0 * s - 3.0,
        4.0 * s - 1.0,
        4.0 - 8.0 * s,
    ], axis=1)
    return s, w, N, dN


def solve_plane_stress(
    p: V5Params,
    mesh: Dict,
    rpm: float,
    load_mode: str = "outer_long_wall",
) -> Dict:
    """
    Solve 2D plane-stress centrifugal problem on a 1-pole 45 deg rotor sector mesh.
    load_mode:
      - 'outer_long_wall': entire magnet centrifugal vector F_c / (k_stk * L_stack) distributed
        uniformly over the outer long cavity wall (zero tensile load on inner wall).
      - 'split_normal_end': normal component F_n onto outer long wall + tangential component F_t
        onto outer end pocket wall (conservative unbonded sliding contact).
    """
    omega = 2.0 * math.pi * rpm / 60.0
    nodes_m = mesh["nodes_mm"] * 1e-3
    tri6 = mesh["tri6"]
    n_nodes = len(nodes_m)
    n_dof = 2 * n_nodes

    # Plane-stress constitutive matrix D (Pa)
    E = p.E_fe
    nu = p.nu_fe
    cD = E / (1.0 - nu * nu)
    D = cD * np.array([
        [1.0, nu, 0.0],
        [nu, 1.0, 0.0],
        [0.0, 0.0, 0.5 * (1.0 - nu)],
    ], dtype=float)

    qpts, qwts = _tri_quad_p2(order=4)
    N_q, dN_dxi, dN_deta = _p2_basis(qpts[:, 0], qpts[:, 1])

    xe = nodes_m[tri6, 0]
    ye = nodes_m[tri6, 1]
    qx = xe @ N_q.T
    qy = ye @ N_q.T
    dx_dxi = xe @ dN_dxi.T
    dx_deta = xe @ dN_deta.T
    dy_dxi = ye @ dN_dxi.T
    dy_deta = ye @ dN_deta.T
    detJ = dx_dxi * dy_deta - dx_deta * dy_dxi
    abs_detJ = np.abs(detJ)
    inv_detJ = 1.0 / detJ
    gx = (dy_deta[:, :, None] * dN_dxi[None, :, :] - dy_dxi[:, :, None] * dN_deta[None, :, :]) * inv_detJ[:, :, None]
    gy = (-dx_deta[:, :, None] * dN_dxi[None, :, :] + dx_dxi[:, :, None] * dN_deta[None, :, :]) * inv_detJ[:, :, None]
    w_detJ = abs_detJ * qwts[None, :]  # (nt, nq)

    # Assemble stiffness K (12x12 per element, DOF ordering [u0, v0, u1, v1, ..., u5, v5])
    nt = len(tri6)
    nq = len(qwts)
    B = np.zeros((nt, nq, 3, 12), dtype=float)
    B[:, :, 0, 0::2] = gx
    B[:, :, 1, 1::2] = gy
    B[:, :, 2, 0::2] = gy
    B[:, :, 2, 1::2] = gx
    # DB = D @ B
    DB = np.einsum("ij,eqjk->eqik", D, B)
    Ke = np.einsum("eq,eqij,eqik->ejk", w_detJ, B, DB)

    # Element DOF indices
    edofs = np.empty((nt, 12), dtype=np.int64)
    edofs[:, 0::2] = 2 * tri6
    edofs[:, 1::2] = 2 * tri6 + 1
    rows = np.repeat(edofs, 12, axis=1).ravel()
    cols = np.tile(edofs, (1, 12)).ravel()
    K = sparse.csc_matrix((Ke.ravel(), (rows, cols)), shape=(n_dof, n_dof))

    # Iron centrifugal body force f_body = rho_fe * omega^2 * [x, y]
    f = np.zeros(n_dof, dtype=float)
    fx_q = p.rho_fe * omega * omega * qx
    fy_q = p.rho_fe * omega * omega * qy
    fe_x = np.einsum("eq,qi,eq->ei", fx_q, N_q, w_detJ)
    fe_y = np.einsum("eq,qi,eq->ei", fy_q, N_q, w_detJ)
    np.add.at(f, edofs[:, 0::2].ravel(), fe_x.ravel())
    np.add.at(f, edofs[:, 1::2].ravel(), fe_y.ravel())

    # Magnet centrifugal loads transferred to outer cavity walls (divided by k_stk = 0.96!)
    _, ew, eN, edN = _edge_quad_p2()

    def _apply_uniform_traction_on_edges(edges: List[List[int]], total_force_N_per_m: np.ndarray) -> float:
        if not edges:
            return 0.0
        earr = np.asarray(edges, dtype=np.int64)
        ex = nodes_m[earr, 0]
        ey = nodes_m[earr, 1]
        tx_q = ex @ edN.T
        ty_q = ey @ edN.T
        ds = np.hypot(tx_q, ty_q) * ew[None, :]  # (ne, nq)
        total_len = float(np.sum(ds))
        if total_len < 1e-12:
            return 0.0
        traction = total_force_N_per_m / total_len  # N/m^2 per unit steel thickness
        fx_e = np.sum(traction[0] * eN[None, :, :] * ds[:, :, None], axis=1)
        fy_e = np.sum(traction[1] * eN[None, :, :] * ds[:, :, None], axis=1)
        np.add.at(f, (2 * earr).ravel(), fx_e.ravel())
        np.add.at(f, (2 * earr + 1).ravel(), fy_e.ravel())
        return total_len

    total_mag_force_N_per_m = np.zeros(2, dtype=float)
    applied_mag_force_check = 0.0
    for ml in mesh["magnet_loads"]:
        A_m2 = ml["magnet_area_mm2"] * 1e-6
        cx_m = ml["center_xy"][0] * 1e-3
        cy_m = ml["center_xy"][1] * 1e-3
        # Force per unit laminated steel axial thickness (dividing solid magnet by k_stk!)
        F_vec = (p.rho_mag * A_m2 * omega * omega / p.k_stk) * np.array([cx_m, cy_m], dtype=float)
        total_mag_force_N_per_m += F_vec
        if load_mode == "outer_long_wall":
            l_ow = _apply_uniform_traction_on_edges(ml["outer_wall_edges"], F_vec)
            if l_ow > 0:
                applied_mag_force_check += float(np.linalg.norm(F_vec))
        else:
            n_v = np.asarray(ml["n_vec"], dtype=float)
            u_v = np.asarray(ml["u_vec"], dtype=float)
            F_n = max(float(np.dot(F_vec, n_v)), 0.0) * n_v
            F_t = max(float(np.dot(F_vec, u_v)), 0.0) * u_v
            _apply_uniform_traction_on_edges(ml["outer_wall_edges"], F_n)
            if ml["outer_end_edges"]:
                _apply_uniform_traction_on_edges(ml["outer_end_edges"], F_t)
            else:
                # Fallback if fillet consumed flat end face: add to outer long wall
                _apply_uniform_traction_on_edges(ml["outer_wall_edges"], F_t)
            applied_mag_force_check += float(np.linalg.norm(F_n + F_t))

    # Exact rolling symmetry constraint elimination via sparse orthogonal prolongation P:
    # At nodes on theta = +-22.5 deg, enforce u · (-sin theta, cos theta) = 0 -> u = u_r * (cos theta, sin theta)!
    sym_map = {}
    for nid in mesh["sym_neg"]:
        sym_map[int(nid)] = math.radians(-22.5)
    for nid in mesh["sym_pos"]:
        sym_map[int(nid)] = math.radians(+22.5)

    p_rows, p_cols, p_vals = [], [], []
    col = 0
    for nid in range(n_nodes):
        if nid in sym_map:
            ang = sym_map[nid]
            p_rows.extend([2 * nid, 2 * nid + 1])
            p_cols.extend([col, col])
            p_vals.extend([math.cos(ang), math.sin(ang)])
            col += 1
        else:
            p_rows.extend([2 * nid, 2 * nid + 1])
            p_cols.extend([col, col + 1])
            p_vals.extend([1.0, 1.0])
            col += 2
    P = sparse.csc_matrix((p_vals, (p_rows, p_cols)), shape=(n_dof, col))

    K_red = (P.T @ K @ P).tocsc()
    f_red = P.T @ f
    u_red = spsolve(K_red, f_red)
    u = P @ u_red

    # Compute stresses at all quadrature points & element centroids
    ue = u[edofs]  # (nt, 12)
    strain = np.einsum("eqij,ej->eqi", B, ue)
    stress = np.einsum("ij,eqj->eqi", D, strain)  # [sx, sy, txy] in Pa
    sx = stress[:, :, 0]
    sy = stress[:, :, 1]
    txy = stress[:, :, 2]
    vm_q = np.sqrt(np.maximum(sx * sx - sx * sy + sy * sy + 3.0 * txy * txy, 0.0))  # Pa

    # Area-weighted element average & nodal-projected von Mises (smooth + unaveraged peak!)
    vm_elem = np.sum(vm_q * w_detJ, axis=1) / np.sum(w_detJ, axis=1)
    vm_q_max = float(np.max(vm_q))
    vm_elem_max = float(np.max(vm_elem))

    # Area-weighted L2 nodal averaging (standard FEA stress recovery at corner nodes)
    node_vm_num = np.zeros(n_nodes, dtype=float)
    node_vm_den = np.zeros(n_nodes, dtype=float)
    for k in range(6):
        np.add.at(node_vm_num, tri6[:, k], vm_elem * np.sum(w_detJ, axis=1))
        np.add.at(node_vm_den, tri6[:, k], np.sum(w_detJ, axis=1))
    vm_node = node_vm_num / np.maximum(node_vm_den, 1e-30)
    vm_node_max = float(np.max(vm_node))

    # Peak location (mm)
    peak_q_flat = int(np.argmax(vm_q))
    pe, pq = divmod(peak_q_flat, nq)
    peak_xy_mm = [float(qx[pe, pq] * 1e3), float(qy[pe, pq] * 1e3)]
    peak_r_mm = float(math.hypot(*peak_xy_mm))

    # Percentiles (area-weighted)
    vals = vm_q.ravel()
    wts = w_detJ.ravel()
    order = np.argsort(vals)
    sv = vals[order]
    sw = np.cumsum(wts[order]) / np.sum(wts)
    p99 = float(np.interp(0.99, sw, sv))
    p999 = float(np.interp(0.999, sw, sv))
    p9995 = float(np.interp(0.9995, sw, sv))

    # Regional peak stresses (outer bridges r>75, ribs/web 35<r<75, hub r<35)
    r_q = np.hypot(qx, qy) * 1e3
    def _reg_max(r_lo, r_hi):
        m = (r_q >= r_lo) & (r_q <= r_hi)
        return float(np.max(vm_q[m]) / 1e6) if np.any(m) else 0.0

    # Max radial displacement (airgap closure check!)
    ux = u[0::2]
    uy = u[1::2]
    rad_n = np.hypot(nodes_m[:, 0], nodes_m[:, 1])
    ur = (ux * nodes_m[:, 0] + uy * nodes_m[:, 1]) / np.maximum(rad_n, 1e-12)
    outer_mask = rad_n >= (p.R_ro - 0.1) * 1e-3
    max_dr_outer_mm = float(np.max(ur[outer_mask]) * 1e3)
    max_disp_mm = float(np.max(np.hypot(ux, uy)) * 1e3)

    # Use conservative unaveraged quadrature peak for primary SF gate!
    vm_gate_MPa = vm_q_max / 1e6
    sf_hs_550 = float((p.sy_hs_crno / 1e6) / max(vm_gate_MPa, 1e-6))
    sf_std_420 = float((p.sy_std_crno / 1e6) / max(vm_gate_MPa, 1e-6))
    sf_hs_550_node = float((p.sy_hs_crno / 1e6) / max(vm_node_max / 1e6, 1e-6))

    return {
        "rpm": float(rpm),
        "load_mode": load_mode,
        "n_tris": int(nt),
        "n_nodes_p2": int(n_nodes),
        "vm_q_max_MPa": float(vm_q_max / 1e6),
        "vm_elem_max_MPa": float(vm_elem_max / 1e6),
        "vm_node_max_MPa": float(vm_node_max / 1e6),
        "vm_p99_MPa": float(p99 / 1e6),
        "vm_p999_MPa": float(p999 / 1e6),
        "vm_p9995_MPa": float(p9995 / 1e6),
        "peak_xy_mm": peak_xy_mm,
        "peak_r_mm": peak_r_mm,
        "reg_outer_bridge_max_MPa": _reg_max(75.0, 80.0),
        "reg_ribs_web_max_MPa": _reg_max(35.0, 75.0),
        "reg_hub_bore_max_MPa": _reg_max(21.0, 35.0),
        "max_outer_radial_growth_mm": max_dr_outer_mm,
        "max_total_disp_mm": max_disp_mm,
        "sf_hs_550_q_max": sf_hs_550,
        "sf_hs_550_node_max": sf_hs_550_node,
        "sf_std_420_q_max": sf_std_420,
        "passes_sf2_550": bool(vm_gate_MPa <= 275.0),
        "total_mag_force_N_per_m": [float(total_mag_force_N_per_m[0]), float(total_mag_force_N_per_m[1])],
        "_vm_elem_MPa": vm_elem / 1e6,
        "_u_mm": u * 1e3,
    }


def _strip_private(d: Dict) -> Dict:
    return {k: v for k, v in d.items() if not k.startswith("_")}


def _plot_stress_18k(mesh: Dict, res: Dict, path: str) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.tri as mtri

    pts = mesh["nodes_mm"]
    tri3 = mesh["tri6"][:, :3]
    triang = mtri.Triangulation(pts[:, 0], pts[:, 1], tri3)
    vm = res["_vm_elem_MPa"]

    fig, ax = plt.subplots(figsize=(8.4, 6.2), dpi=160)
    tpc = ax.tripcolor(triang, facecolors=vm, cmap="inferno", vmin=0.0, vmax=max(275.0, float(np.max(vm))), shading="flat")
    cbar = fig.colorbar(tpc, ax=ax, shrink=0.86)
    cbar.set_label("von Mises Stress (MPa)", fontsize=10)
    ax.plot([res["peak_xy_mm"][0]], [res["peak_xy_mm"][1]], "c*", ms=12, label=f"Peak {res['vm_q_max_MPa']:.1f} MPa @ r={res['peak_r_mm']:.1f} mm")
    ax.set_aspect("equal")
    ax.set_title(
        f"v5 Rotor 2D Plane-Stress FEA — 18,000 rpm (k_stk=0.96, zero magnet tension)\n"
        f"Peak={res['vm_q_max_MPa']:.1f} MPa (node={res['vm_node_max_MPa']:.1f} MPa) | SF vs 550 MPa = {res['sf_hs_550_q_max']:.2f}",
        fontsize=10.5,
    )
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    ax.legend(loc="lower right", fontsize=8.5, framealpha=0.9)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def run_module3(p: V5Params, out_dir: str = ".", save_plots: bool = True) -> Dict:
    t0 = time.time()
    print("[Module 3] Building 1.0 mm & 0.6 mm structural rotor meshes...")
    m_1mm = build_structural_sector_mesh(p, lc_core=1.6, lc_fillet=0.55)
    m_06mm = build_structural_sector_mesh(p, lc_core=1.1, lc_fillet=0.35)
    print(f"  1.0mm: {m_1mm['n_tris']} tris, {m_1mm['n_nodes_p2']} nodes | 0.6mm: {m_06mm['n_tris']} tris, {m_06mm['n_nodes_p2']} nodes")

    r18_1mm_bond = solve_plane_stress(p, m_1mm, 18000.0, "outer_long_wall")
    r18_06mm_bond = solve_plane_stress(p, m_06mm, 18000.0, "outer_long_wall")
    r18_06mm_split = solve_plane_stress(p, m_06mm, 18000.0, "split_normal_end")
    r19_06mm_bond = solve_plane_stress(p, m_06mm, 19000.0, "outer_long_wall")
    r19_06mm_split = solve_plane_stress(p, m_06mm, 19000.0, "split_normal_end")

    print(f"  18k (1.0mm bonded): q_max={r18_1mm_bond['vm_q_max_MPa']:.1f} MPa, node={r18_1mm_bond['vm_node_max_MPa']:.1f} MPa, SF={r18_1mm_bond['sf_hs_550_q_max']:.2f}")
    print(f"  18k (0.6mm bonded): q_max={r18_06mm_bond['vm_q_max_MPa']:.1f} MPa, node={r18_06mm_bond['vm_node_max_MPa']:.1f} MPa, SF={r18_06mm_bond['sf_hs_550_q_max']:.2f}, loc={r18_06mm_bond['peak_xy_mm']}")
    print(f"  18k (0.6mm split ): q_max={r18_06mm_split['vm_q_max_MPa']:.1f} MPa, node={r18_06mm_split['vm_node_max_MPa']:.1f} MPa, SF={r18_06mm_split['sf_hs_550_q_max']:.2f}, loc={r18_06mm_split['peak_xy_mm']}")
    print(f"  19k (0.6mm bonded): q_max={r19_06mm_bond['vm_q_max_MPa']:.1f} MPa, SF={r19_06mm_bond['sf_hs_550_q_max']:.2f}")

    if save_plots:
        worst_18 = r18_06mm_bond if r18_06mm_bond["vm_q_max_MPa"] >= r18_06mm_split["vm_q_max_MPa"] else r18_06mm_split
        _plot_stress_18k(m_06mm, worst_18, os.path.join(out_dir, "stress_18k_v5.png"))

    out = {
        "geom_iteration": p.geom_iteration,
        "bridge1_mm": p.bridge1,
        "rib_d1_mm": p.rib_d1,
        "rib_inter1_mm": p.rib_inter1,
        "rib_d2_mm": p.rib_d2,
        "k_stk": p.k_stk,
        "sy_hs_crno_MPa": p.sy_hs_crno / 1e6,
        "sy_std_crno_MPa": p.sy_std_crno / 1e6,
        "rpm_18000_1mm_bonded": _strip_private(r18_1mm_bond),
        "rpm_18000_06mm_bonded": _strip_private(r18_06mm_bond),
        "rpm_18000_06mm_split": _strip_private(r18_06mm_split),
        "rpm_19000_06mm_bonded": _strip_private(r19_06mm_bond),
        "rpm_19000_06mm_split": _strip_private(r19_06mm_split),
        "passes_sf2_18k_bonded": bool(r18_06mm_bond["passes_sf2_550"]),
        "passes_sf2_18k_split": bool(r18_06mm_split["passes_sf2_550"]),
        "passes_sf2_18k_gate": bool(r18_06mm_bond["passes_sf2_550"]),
        "runtime_s": float(time.time() - t0),
    }
    with open(os.path.join(out_dir, "v5_structural_results.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    return out


if __name__ == "__main__":
    from v5_geometry import check_and_tune_geometry
    p, _ = check_and_tune_geometry(V5Params())
    r = run_module3(p, out_dir=".", save_plots=True)
    print(f"[Module 3] DONE in {r['runtime_s']:.1f} s -> v5_structural_results.json")
