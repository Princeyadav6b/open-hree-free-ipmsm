"""
v5_em_solver.py — 2D Nonlinear P2 (scikit-fem / custom vectorized tri6)
Magnetostatic FEM Solver with:
  - Exact Newton-Raphson tangent (dnu/dB^2) + energy-minimizing backtracking
  - Exact anti-periodic 1-pole (45 deg) constraint elimination
  - Zero-remesh virtual-work torque (Envelope Theorem on airgap_mid)
  - Exact-arc Maxwell stress tensor torque on r = 79.5 mm
  - Exact power-consistent dq flux linkage & torque reconciliation
  - Rotor d-axis alignment, MTPA/MTPV operating-point optimizer
  - 6-step slot-pitch rotation sweep (7.5 deg mech = 30 deg elec)
  - Element-wise stator teeth/yoke B extraction for Bertotti core loss
"""

from __future__ import annotations

import json
import math
import os
import time
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.optimize import minimize, brentq

from v5_common import (
    MU0,
    V5Params,
    CRNOMaterial,
    build_winding_layout,
    compute_resistance,
)
from v5_geometry import (
    check_and_tune_geometry,
    _tag_and_build_gmsh_em_data,
)


# ---------------------------------------------------------------------------
# High-Accuracy P2 (6-node triangle) Dunavant 7-point & 13-point Quadrature
# ---------------------------------------------------------------------------
def _tri_quad_p2(order: int = 4) -> Tuple[np.ndarray, np.ndarray]:
    """Return reference-triangle quadrature points (xi, eta) and weights summing to 0.5."""
    if order == 4:
        # 6-point degree-4 symmetric rule (exact for P2^2 gradients + nonlinear integrands)
        a1, b1 = 0.091576213509771, 0.816847572980459
        a2, b2 = 0.445948490915965, 0.108103018168070
        w1 = 0.109951743655322 * 0.5
        w2 = 0.223381589678011 * 0.5
        pts = np.array([
            [a1, a1], [b1, a1], [a1, b1],
            [a2, a2], [b2, a2], [a2, b2],
        ], dtype=float)
        wts = np.array([w1, w1, w1, w2, w2, w2], dtype=float)
        return pts, wts
    # 7-point degree-5 rule
    a1 = 0.059715871789770
    b1 = 0.470142064105115
    a2 = 0.797426985353087
    b2 = 0.101286507323456
    w0 = 0.225000000000000 * 0.5
    w1 = 0.132394152788506 * 0.5
    w2 = 0.125939180544827 * 0.5
    pts = np.array([
        [1/3, 1/3],
        [a1, b1], [b1, a1], [b1, b1],
        [a2, b2], [b2, a2], [b2, b2],
    ], dtype=float)
    wts = np.array([w0, w1, w1, w1, w2, w2, w2], dtype=float)
    return pts, wts


def _p2_basis(xi: np.ndarray, eta: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Gmsh tri6 node ordering:
      0:(0,0), 1:(1,0), 2:(0,1), 3:(0.5,0), 4:(0.5,0.5), 5:(0,0.5)
    Returns (N, dN_dxi, dN_deta) each shape (n_q, 6).
    """
    lam = 1.0 - xi - eta
    N = np.stack([
        lam * (2 * lam - 1),
        xi * (2 * xi - 1),
        eta * (2 * eta - 1),
        4 * lam * xi,
        4 * xi * eta,
        4 * eta * lam,
    ], axis=1)
    # dlam/dxi = -1, dlam/deta = -1
    dN_dxi = np.stack([
        -(4 * lam - 1),
        4 * xi - 1,
        np.zeros_like(xi),
        4 * (lam - xi),
        4 * eta,
        -4 * eta,
    ], axis=1)
    dN_deta = np.stack([
        -(4 * lam - 1),
        np.zeros_like(xi),
        4 * eta - 1,
        -4 * xi,
        4 * xi,
        4 * (lam - eta),
    ], axis=1)
    return N, dN_dxi, dN_deta


class EMNonlinearSolver:
    """Vectorized P2 nonlinear 2D magnetostatic solver on a single 1-pole mesh."""

    def __init__(self, p: V5Params, mesh_data: Dict, crno: Optional[CRNOMaterial] = None, T_mag_C: float = 150.0):
        self.p = p
        self.md = mesh_data
        self.crno = crno if crno is not None else CRNOMaterial()
        self.T_mag_C = T_mag_C
        self.Br = p.Br(T_mag_C)
        self.nu_m = 1.0 / (MU0 * p.recoil_mu_r)
        self.nu0 = 1.0 / MU0

        # Pure SI coordinates (meters)
        self.nodes_m = mesh_data["nodes_mm"] * 1e-3
        self.tri6 = mesh_data["tri6"]
        self.tri_phys = mesh_data["tri_phys"]
        self.n_nodes = len(self.nodes_m)
        self.n_tri = len(self.tri6)

        # Element masks by material class
        id2n = mesh_data["id_to_name"]
        n2id = mesh_data["phys_name_to_id"]
        self.iron_mask = np.zeros(self.n_tri, dtype=bool)
        self.stator_fe_mask = np.zeros(self.n_tri, dtype=bool)
        self.rotor_fe_mask = np.zeros(self.n_tri, dtype=bool)
        self.ag_mid_mask = np.zeros(self.n_tri, dtype=bool)
        self.ag_in_mask = np.zeros(self.n_tri, dtype=bool)
        self.mag_mask = np.zeros(self.n_tri, dtype=bool)
        self.shaft_mask = np.zeros(self.n_tri, dtype=bool)

        for pid, rname in id2n.items():
            m = self.tri_phys == pid
            if rname == "stator_fe":
                self.stator_fe_mask |= m
                self.iron_mask |= m
            elif rname == "rotor_fe":
                self.rotor_fe_mask |= m
                self.iron_mask |= m
            elif rname == "shaft":
                # Shaft alloy steel (42CrMo4) is ferromagnetic; model conservatively with CRNO curve
                # (flux here is tiny < 0.1 T anyway due to hollow hub!)
                self.shaft_mask |= m
                self.iron_mask |= m
            elif rname == "airgap_mid":
                self.ag_mid_mask |= m
            elif rname == "airgap_in":
                self.ag_in_mask |= m
            elif pid in mesh_data["mag_meta"]:
                self.mag_mask |= m

        # Precompute P2 quadrature geometry (isoparametric 6-node triangle!)
        qpts, qwts = _tri_quad_p2(order=4)
        self.N_q, self.dN_dxi, self.dN_deta = _p2_basis(qpts[:, 0], qpts[:, 1])
        self.qwts = qwts
        self.n_q = len(qwts)

        self.grad_x, self.grad_y, self.w_detJ, self.q_xy = self._compute_geom(self.nodes_m)
        self.tri_area = np.sum(self.w_detJ, axis=1)  # m^2 per element

        # Also split stator_fe elements into teeth vs yoke for accurate core loss & bulk B gates
        q_r = np.hypot(self.q_xy[:, :, 0], self.q_xy[:, :, 1])
        self.tri_r = np.mean(q_r, axis=1)
        R_bot_m = (p.R_so - p.yoke) * 1e-3
        self.stator_tooth_mask = self.stator_fe_mask & (self.tri_r < R_bot_m)
        self.stator_yoke_mask = self.stator_fe_mask & (self.tri_r >= R_bot_m)

        # Build sparse index arrays for ultra-fast vectorized assembly
        # Each element contributes 6x6 = 36 matrix entries
        ii = np.repeat(self.tri6, 6, axis=1).ravel()
        jj = np.tile(self.tri6, (1, 6)).ravel()
        self.rows = ii
        self.cols = jj

        # Anti-periodic elimination matrix P: A = P @ a_free
        outer_set = set(int(i) for i in mesh_data["outer_nodes"])
        slave_arr = mesh_data["periodic_slave"]
        master_arr = mesh_data["periodic_master"]
        slave_to_master = {}
        for m_i, s_i in zip(master_arr, slave_arr):
            if int(s_i) in outer_set and int(m_i) in outer_set:
                continue
            slave_to_master[int(s_i)] = int(m_i)

        free_idx = [i for i in range(self.n_nodes) if (i not in outer_set and i not in slave_to_master)]
        node_to_free = {n: k for k, n in enumerate(free_idx)}
        self.n_free = len(free_idx)
        p_rows, p_cols, p_vals = [], [], []
        for n, k in node_to_free.items():
            p_rows.append(n)
            p_cols.append(k)
            p_vals.append(1.0)
        for s_n, m_n in slave_to_master.items():
            if m_n in node_to_free:
                p_rows.append(s_n)
                p_cols.append(node_to_free[m_n])
                p_vals.append(-1.0)
        self.P = sparse.csc_matrix((p_vals, (p_rows, p_cols)), shape=(self.n_nodes, self.n_free))
        self.PT = self.P.T.tocsc()

        # Precompute constant PM RHS vector f_pm (only changes with T_mag_C!)
        self.f_pm, self.mag_elem_info = self._build_pm_rhs()

        # Precompute linear unit-current RHS vectors f_A, f_B, f_C (for i_ph = 1 A peak!)
        slot_main_area_m2 = self._get_nominal_half_slot_area_m2()
        self.slot_half_area_m2 = slot_main_area_m2
        self.f_phase, self.phase_slot_weights = self._build_phase_rhs(slot_main_area_m2)

        # Precompute fast point-location data for mid-airgap Maxwell circle
        self._prep_maxwell_arc()

        # Precompute airgap_mid element node list for virtual-work shear
        self.ag_mid_tris = np.where(self.ag_mid_mask)[0]
        self.node_r_mm = np.hypot(mesh_data["nodes_mm"][:, 0], mesh_data["nodes_mm"][:, 1])
        self.r_ag1_mm = mesh_data["r_ag1"]
        self.r_ag2_mm = mesh_data["r_ag2"]
        self.r_mid_mm = mesh_data["r_mid"]

        # Cache last converged solution for super-fast warm-starting!
        self._last_a: Optional[np.ndarray] = None

    def _compute_geom(self, nodes_m: np.ndarray, tri_subset: Optional[np.ndarray] = None):
        tris = self.tri6 if tri_subset is None else self.tri6[tri_subset]
        xe = nodes_m[tris, 0]  # (nt, 6)
        ye = nodes_m[tris, 1]  # (nt, 6)
        # Physical coordinates at quad points: (nt, nq)
        qx = xe @ self.N_q.T
        qy = ye @ self.N_q.T
        q_xy = np.stack([qx, qy], axis=2)

        # Jacobian at quad points: dx/dxi, dx/deta, dy/dxi, dy/deta
        dx_dxi = xe @ self.dN_dxi.T
        dx_deta = xe @ self.dN_deta.T
        dy_dxi = ye @ self.dN_dxi.T
        dy_deta = ye @ self.dN_deta.T
        detJ = dx_dxi * dy_deta - dx_deta * dy_dxi
        abs_detJ = np.abs(detJ)
        inv_detJ = 1.0 / detJ

        # Physical gradients: [dN/dx, dN/dy] = J^{-T} [dN/dxi, dN/deta]
        # Shape: (nt, nq, 6)
        gx = (dy_deta[:, :, None] * self.dN_dxi[None, :, :] - dy_dxi[:, :, None] * self.dN_deta[None, :, :]) * inv_detJ[:, :, None]
        gy = (-dx_deta[:, :, None] * self.dN_dxi[None, :, :] + dx_dxi[:, :, None] * self.dN_deta[None, :, :]) * inv_detJ[:, :, None]
        w_detJ = abs_detJ * self.qwts[None, :]
        return gx, gy, w_detJ, q_xy

    def _build_pm_rhs(self):
        """f_pm_i = int_PM nu_m * (-Br_y * dN_i/dx + Br_x * dN_i/dy) dA."""
        f_pm = np.zeros(self.n_nodes, dtype=float)
        mag_elem_info = []
        for pid, meta in self.md["mag_meta"].items():
            idx = np.where(self.tri_phys == pid)[0]
            if len(idx) == 0:
                continue
            nx, ny = meta["n_vec"]
            brx = self.Br * nx
            bry = self.Br * ny
            # e_z x Br = (-Br_y, +Br_x)
            ex, ey = -bry, brx
            contrib = self.nu_m * (ex * self.grad_x[idx] + ey * self.grad_y[idx]) * self.w_detJ[idx, :, None]
            fe = np.sum(contrib, axis=1)  # (ne, 6)
            np.add.at(f_pm, self.tri6[idx].ravel(), fe.ravel())
            mag_elem_info.append((idx, meta))
        return f_pm, mag_elem_info

    def _get_nominal_half_slot_area_m2(self) -> float:
        # Compute exact unclipped half-slot area from v5_geometry
        from v5_geometry import build_stator_slot
        s0 = build_stator_slot(self.p, 0)
        return 0.5 * s0.main_area_mm2 * 1e-6

    def _build_phase_rhs(self, half_slot_area_m2: float):
        """Unit phase current (i_ph = 1 A) -> RHS vector f_ph and flux linkage integration weights."""
        f_phase = {ph: np.zeros(self.n_nodes, dtype=float) for ph in ("A", "B", "C")}
        phase_slot_weights = {ph: np.zeros(self.n_nodes, dtype=float) for ph in ("A", "B", "C")}
        # Current density per 1 A phase peak: J = sign * N_coil / (paths * half_slot_area_m2)
        j_scale = self.p.N_coil / (self.p.paths * half_slot_area_m2)
        # Flux linkage per path (L_stack * 2 * N_coil / half_slot_area_m2)
        L_m = self.p.L_stack * 1e-3
        psi_scale = 2.0 * self.p.N_coil * L_m / half_slot_area_m2

        n2id = self.md["phys_name_to_id"]
        seen_regions = set()
        for sm in self.md["slot_meta"]:
            rname = sm["region"]
            if rname in seen_regions:
                continue
            seen_regions.add(rname)
            if rname not in n2id:
                continue
            pid = n2id[rname]
            idx = np.where(self.tri_phys == pid)[0]
            if len(idx) == 0:
                continue
            ph = sm["phase"]
            sgn = sm["sign"]
            fe_int = np.sum(self.N_q[None, :, :] * self.w_detJ[idx, :, None], axis=1)  # (ne, 6)
            np.add.at(f_phase[ph], self.tri6[idx].ravel(), (sgn * j_scale * fe_int).ravel())
            np.add.at(phase_slot_weights[ph], self.tri6[idx].ravel(), (sgn * psi_scale * fe_int).ravel())
        return f_phase, phase_slot_weights

    def _prep_maxwell_arc(self, n_arc: int = 720):
        """Precompute exact triangle & reference coordinates for 720-pt mid-airgap circular arc."""
        r_mid_mm = self.md["r_mid"]
        # Use midpoint rule across [theta0_deg, theta0_deg + 45] deg (avoid sitting on periodic ray)
        t0_deg = float(self.md.get("theta0_deg", -22.5))
        ang = np.linspace(t0_deg, t0_deg + 45.0, n_arc, endpoint=False) + (45.0 / (2.0 * n_arc))
        ang_rad = np.radians(ang)
        px = r_mid_mm * 1e-3 * np.cos(ang_rad)
        py = r_mid_mm * 1e-3 * np.sin(ang_rad)

        # Restrict candidate triangles strictly to airgap_mid!
        ag_tris = np.where(self.ag_mid_mask)[0]
        v0 = self.nodes_m[self.tri6[ag_tris, 0]]
        v1 = self.nodes_m[self.tri6[ag_tris, 1]]
        v2 = self.nodes_m[self.tri6[ag_tris, 2]]
        # Fast bounding-box / barycentric lookup
        d10 = v1 - v0
        d20 = v2 - v0
        det = d10[:, 0] * d20[:, 1] - d10[:, 1] * d20[:, 0]

        arc_tri = np.empty(n_arc, dtype=np.int64)
        arc_xi = np.empty(n_arc, dtype=float)
        arc_eta = np.empty(n_arc, dtype=float)

        for k in range(n_arc):
            dx = px[k] - v0[:, 0]
            dy = py[k] - v0[:, 1]
            xi = (dx * d20[:, 1] - dy * d20[:, 0]) / det
            eta = (d10[:, 0] * dy - d10[:, 1] * dx) / det
            lam = 1.0 - xi - eta
            # Pick triangle with largest min barycentric coordinate (handles tiny curved-edge slack)
            score = np.minimum(np.minimum(xi, eta), lam)
            best = int(np.argmax(score))
            t_idx = ag_tris[best]
            arc_tri[k] = t_idx
            # Refine (xi, eta) for curved P2 triangle via 3 Newton steps
            xi_r, eta_r = float(xi[best]), float(eta[best])
            xe = self.nodes_m[self.tri6[t_idx], 0]
            ye = self.nodes_m[self.tri6[t_idx], 1]
            for _ in range(4):
                Nb, dxi, deta = _p2_basis(np.array([xi_r]), np.array([eta_r]))
                fx = float(Nb[0] @ xe - px[k])
                fy = float(Nb[0] @ ye - py[k])
                j11 = float(dxi[0] @ xe)
                j12 = float(deta[0] @ xe)
                j21 = float(dxi[0] @ ye)
                j22 = float(deta[0] @ ye)
                jd = j11 * j22 - j12 * j21
                xi_r -= (j22 * fx - j12 * fy) / jd
                eta_r -= (-j21 * fx + j11 * fy) / jd
            arc_xi[k] = xi_r
            arc_eta[k] = eta_r

        self.arc_ang_rad = ang_rad
        self.arc_dtheta = math.radians(45.0) / n_arc
        self.arc_tri = arc_tri
        # Precompute physical dN/dx, dN/dy at each arc point!
        _, dxi_a, deta_a = _p2_basis(arc_xi, arc_eta)
        xe = self.nodes_m[self.tri6[arc_tri], 0]
        ye = self.nodes_m[self.tri6[arc_tri], 1]
        dx_dxi = np.sum(xe * dxi_a, axis=1)
        dx_deta = np.sum(xe * deta_a, axis=1)
        dy_dxi = np.sum(ye * dxi_a, axis=1)
        dy_deta = np.sum(ye * deta_a, axis=1)
        inv_d = 1.0 / (dx_dxi * dy_deta - dx_deta * dy_dxi)
        self.arc_gx = (dy_deta[:, None] * dxi_a - dy_dxi[:, None] * deta_a) * inv_d[:, None]
        self.arc_gy = (-dx_deta[:, None] * dxi_a + dx_dxi[:, None] * deta_a) * inv_d[:, None]

    def set_magnet_temp(self, T_mag_C: float) -> None:
        self.T_mag_C = T_mag_C
        self.Br = self.p.Br(T_mag_C)
        self.f_pm, self.mag_elem_info = self._build_pm_rhs()

    def _eval_energy_grad_jac(self, A: np.ndarray, f_tot: np.ndarray, need_jac: bool = True):
        """Evaluate total magnetic functional Pi(A), residual R = g - f_tot, and exact Newton Jacobian."""
        Ae = A[self.tri6]  # (nt, 6)
        dAx = np.einsum("e q i, e i -> e q", self.grad_x, Ae)
        dAy = np.einsum("e q i, e i -> e q", self.grad_y, Ae)
        B2 = dAx * dAx + dAy * dAy

        nu = np.full_like(B2, self.nu0)
        dnuds = np.zeros_like(B2)
        wm = 0.5 * self.nu0 * B2

        # PM region (linear recoil permeability)
        if np.any(self.mag_mask):
            nu[self.mag_mask] = self.nu_m
            wm[self.mag_mask] = 0.5 * self.nu_m * B2[self.mag_mask]

        # Nonlinear CRNO iron region
        if np.any(self.iron_mask):
            nu_fe, dnu_fe = self.crno.nu_and_dnu(B2[self.iron_mask])
            nu[self.iron_mask] = nu_fe
            dnuds[self.iron_mask] = dnu_fe
            wm[self.iron_mask] = self.crno.coenergy_density(B2[self.iron_mask])

        Pi = float(np.sum(wm * self.w_detJ) - np.dot(f_tot, A))

        # Residual gradient g_i = int nu * (dAx * gx_i + dAy * gy_i) dA
        coeff_g = nu * self.w_detJ
        ge = np.einsum("eq,eqi->ei", coeff_g * dAx, self.grad_x) + np.einsum("eq,eqi->ei", coeff_g * dAy, self.grad_y)
        R = -f_tot.copy()
        np.add.at(R, self.tri6.ravel(), ge.ravel())

        if not need_jac:
            return Pi, R, None, dAx, dAy

        # Exact tangent stiffness:
        #   K_ij = int nu*(gx_i*gx_j + gy_i*gy_j) + 2*dnuds*(gA·gi)*(gA·gj) dA
        # Linear part
        Ke = (
            np.einsum("eq,eqi,eqj->eij", coeff_g, self.grad_x, self.grad_x)
            + np.einsum("eq,eqi,eqj->eij", coeff_g, self.grad_y, self.grad_y)
        )
        # Nonlinear Newton rank-1 part (ONLY on iron elements where dnuds != 0!)
        fe_idx = np.where(self.iron_mask)[0]
        if len(fe_idx) > 0:
            gdot = dAx[fe_idx, :, None] * self.grad_x[fe_idx] + dAy[fe_idx, :, None] * self.grad_y[fe_idx]
            c2 = 2.0 * dnuds[fe_idx] * self.w_detJ[fe_idx]
            Ke[fe_idx] += np.einsum("eq,eqi,eqj->eij", c2, gdot, gdot)

        J_mat = sparse.csc_matrix((Ke.ravel(), (self.rows, self.cols)), shape=(self.n_nodes, self.n_nodes))
        return Pi, R, J_mat, dAx, dAy

    def solve(
        self,
        i_abc: Tuple[float, float, float],
        tol_rel: float = 1e-9,
        max_iter: int = 30,
        warm_start: bool = True,
    ) -> Dict:
        """Solve nonlinear magnetostatic problem for instantaneous phase currents (i_a, i_b, i_c)."""
        ia, ib, ic = i_abc
        f_tot = self.f_pm + ia * self.f_phase["A"] + ib * self.f_phase["B"] + ic * self.f_phase["C"]
        f_norm = max(float(np.linalg.norm(self.PT @ f_tot)), 1.0)

        if warm_start and self._last_a is not None:
            a_free = self._last_a.copy()
        else:
            a_free = np.zeros(self.n_free, dtype=float)

        A = self.P @ a_free
        Pi, R, J_mat, dAx, dAy = self._eval_energy_grad_jac(A, f_tot, need_jac=True)
        res_rel = float(np.linalg.norm(self.PT @ R)) / f_norm
        iters = 0
        converged = res_rel < tol_rel

        for it in range(1, max_iter + 1):
            if converged:
                break
            J_red = self.PT @ J_mat @ self.P
            R_red = self.PT @ R
            da_free = -spsolve(J_red, R_red)
            slope = float(np.dot(R_red, da_free))
            if slope >= 0.0:
                da_free = -R_red  # Safeguard descent direction

            # Armijo backtracking on exact magnetic energy functional Pi(A)
            alpha = 1.0
            accepted = False
            for _ in range(14):
                a_try = a_free + alpha * da_free
                A_try = self.P @ a_try
                Pi_try, R_try, _, _, _ = self._eval_energy_grad_jac(A_try, f_tot, need_jac=False)
                if Pi_try <= Pi + 1e-4 * alpha * slope or float(np.linalg.norm(self.PT @ R_try)) < float(np.linalg.norm(R_red)):
                    a_free = a_try
                    A = A_try
                    Pi = Pi_try
                    accepted = True
                    break
                alpha *= 0.5
            if not accepted:
                a_free = a_free + alpha * da_free
                A = self.P @ a_free
            Pi, R, J_mat, dAx, dAy = self._eval_energy_grad_jac(A, f_tot, need_jac=True)
            res_rel = float(np.linalg.norm(self.PT @ R)) / f_norm
            iters = it
            if res_rel < tol_rel:
                converged = True
                break

        self._last_a = a_free.copy()

        # Flux linkages (exact power-consistent per-path terminal flux linkage, Wb)
        psi_a = float(np.dot(self.phase_slot_weights["A"], A))
        psi_b = float(np.dot(self.phase_slot_weights["B"], A))
        psi_c = float(np.dot(self.phase_slot_weights["C"], A))

        # Magnetic field B = (dA/dy, -dA/dx) at all element quad points
        Bx = dAy
        By = -dAx
        Bmag = np.hypot(Bx, By)

        # Maxwell stress torque on exact mid-airgap circle r = 79.5 mm
        Ae_arc = A[self.tri6[self.arc_tri]]
        dAx_a = np.sum(self.arc_gx * Ae_arc, axis=1)
        dAy_a = np.sum(self.arc_gy * Ae_arc, axis=1)
        Bx_a = dAy_a
        By_a = -dAx_a
        ca = np.cos(self.arc_ang_rad)
        sa = np.sin(self.arc_ang_rad)
        Br_a = Bx_a * ca + By_a * sa
        Bt_a = -Bx_a * sa + By_a * ca
        r_mid_m = self.r_mid_mm * 1e-3
        L_m = self.p.L_stack * 1e-3
        # Check Maxwell stress sign: positive torque accelerates rotor in +theta (CCW)
        # In rotor-fixed mesh frame, rotor stays fixed and stator rotates by -theta_r.
        # Stress tensor integral on r_mid enclosing rotor gives CCW torque ON rotor directly!
        T_maxwell = float(self.p.poles * (L_m * r_mid_m * r_mid_m / MU0) * np.sum(Br_a * Bt_a) * self.arc_dtheta)

        # Virtual-work torque via Envelope Theorem on airgap_mid ONLY (zero remesh noise!)
        T_vw = self._virtual_work_torque(A, dtheta_deg=0.005)

        # Stator tooth & yoke saturation metrics (area-weighted mean, p95, p99, max)
        def _stats(mask: np.ndarray) -> Dict[str, float]:
            if not np.any(mask):
                return {"mean": 0.0, "p95": 0.0, "p99": 0.0, "max": 0.0}
            vals = Bmag[mask].ravel()
            wts = self.w_detJ[mask].ravel()
            order = np.argsort(vals)
            sv = vals[order]
            sw = np.cumsum(wts[order]) / np.sum(wts)
            return {
                "mean": float(np.sum(vals * wts) / np.sum(wts)),
                "p95": float(np.interp(0.95, sw, sv)),
                "p99": float(np.interp(0.99, sw, sv)),
                "max": float(np.max(vals)),
            }

        return {
            "A": A,
            "a_free": a_free,
            "Bx": Bx,
            "By": By,
            "Bmag": Bmag,
            "psi_abc": (psi_a, psi_b, psi_c),
            "T_maxwell": T_maxwell,
            "T_vw": T_vw,
            "res_rel": res_rel,
            "iters": iters,
            "converged": converged,
            "B_tooth": _stats(self.stator_tooth_mask),
            "B_yoke": _stats(self.stator_yoke_mask),
            "B_rotor_fe": _stats(self.rotor_fe_mask),
            "B_gap_peak": float(np.max(np.hypot(Bx_a, By_a))),
        }

    def _virtual_work_torque(self, A: np.ndarray, dtheta_deg: float = 0.005) -> float:
        """
        Zero-remesh virtual-work torque using Envelope Theorem on airgap_mid:
          When rotor (r <= r_ag1) rotates CCW by +dtheta relative to stator (r >= r_ag2),
          W_co = -Pi increases if torque on rotor is positive (+CCW), so:
            T_vw = -dPi / dtheta = -8 * (W_m_ag(+dtheta) - W_m_ag(-dtheta)) / (2 * dtheta)!
          Wait: check 8x factor -> W_m_ag in 1 pole scaled by p.poles = 8 AND by L_stack!
        """
        dth = math.radians(dtheta_deg)
        ag_t = self.ag_mid_tris
        Ae = A[self.tri6[ag_t]]
        L_m = self.p.L_stack * 1e-3

        def _ag_energy(angle_shift_rad: float) -> float:
            # Linear angular shear across [r_ag1, r_ag2]: rotor side shifts +angle_shift_rad, stator side 0
            s = np.clip((self.r_ag2_mm - self.node_r_mm) / (self.r_ag2_mm - self.r_ag1_mm), 0.0, 1.0)
            dphi = s * angle_shift_rad
            cd = np.cos(dphi)
            sd = np.sin(dphi)
            x = self.nodes_m[:, 0]
            y = self.nodes_m[:, 1]
            nodes_s = np.stack([x * cd - y * sd, x * sd + y * cd], axis=1)
            gx, gy, w_detJ, _ = self._compute_geom(nodes_s, ag_t)
            dAx = np.einsum("eqi,ei->eq", gx, Ae)
            dAy = np.einsum("eqi,ei->eq", gy, Ae)
            return float(np.sum(0.5 * self.nu0 * (dAx * dAx + dAy * dAy) * w_detJ))

        wm_p = _ag_energy(+dth)
        wm_m = _ag_energy(-dth)
        return float(-self.p.poles * L_m * (wm_p - wm_m) / (2.0 * dth))

    def compute_demag_metrics(self, sol: Dict) -> Dict:
        """Compute magnet H_par = H · u_m across all 6 sub-magnets at T_mag_C."""
        Hcj = self.p.Hcj(self.T_mag_C)
        Hcj_knee = self.p.Hcj_knee(self.T_mag_C, 0.90)
        Bx = sol["Bx"]
        By = sol["By"]

        all_Hpar = []
        all_Bpar = []
        all_w = []
        per_mag = {}
        for idx, meta in self.mag_elem_info:
            nx, ny = meta["n_vec"]
            bpar = Bx[idx] * nx + By[idx] * ny
            hpar = (bpar - self.Br) / (MU0 * self.p.recoil_mu_r)
            wts = self.w_detJ[idx]
            all_Hpar.append(hpar.ravel())
            all_Bpar.append(bpar.ravel())
            all_w.append(wts.ravel())
            per_mag[meta["name"]] = {
                "min_Hpar_kAm": float(np.min(hpar) / 1e3),
                "min_Bpar_T": float(np.min(bpar)),
                "demag_frac_100_pct": float(100.0 * np.sum(wts[hpar < -Hcj]) / np.sum(wts)),
                "demag_frac_90_pct": float(100.0 * np.sum(wts[hpar < -Hcj_knee]) / np.sum(wts)),
            }

        hp = np.concatenate(all_Hpar)
        bp = np.concatenate(all_Bpar)
        wt = np.concatenate(all_w)
        order = np.argsort(hp)
        shp = hp[order]
        sbp = bp[order]
        swt = np.cumsum(wt[order]) / np.sum(wt)
        p01_H = float(np.interp(0.01, swt, shp))
        p05_H = float(np.interp(0.05, swt, shp))
        p01_B = float(np.interp(0.01, swt, np.sort(bp)))
        min_H = float(np.min(hp))
        min_B = float(np.min(bp))

        demag_100_pct = float(100.0 * np.sum(wt[hp < -Hcj]) / np.sum(wt))
        demag_90_pct = float(100.0 * np.sum(wt[hp < -Hcj_knee]) / np.sum(wt))

        return {
            "T_mag_C": float(self.T_mag_C),
            "Br_T": float(self.Br),
            "Hcj_kAm": float(Hcj / 1e3),
            "Hcj_knee_90_kAm": float(Hcj_knee / 1e3),
            "min_Hpar_kAm": float(min_H / 1e3),
            "p01_Hpar_kAm": float(p01_H / 1e3),
            "p05_Hpar_kAm": float(p05_H / 1e3),
            "min_Bpar_T": float(min_B),
            "p01_Bpar_T": float(p01_B),
            "margin_min_vs_Hcj_kAm": float((min_H + Hcj) / 1e3),
            "margin_p01_vs_Hcj_kAm": float((p01_H + Hcj) / 1e3),
            "margin_min_vs_knee90_kAm": float((min_H + Hcj_knee) / 1e3),
            "margin_p01_vs_knee90_kAm": float((p01_H + Hcj_knee) / 1e3),
            "demag_area_pct_vs_Hcj": demag_100_pct,
            "demag_area_pct_vs_knee90": demag_90_pct,
            "per_magnet": per_mag,
        }

    def compute_bertotti_core_loss(self, sol: Dict, freq_Hz: float, rotor_ripple_frac: float = 0.10) -> Dict[str, float]:
        """
        Element-wise Bertotti core loss from actual nonlinear FEM B:
          p_fe = 0.015 * f * B^2 + 2.5e-5 * f^2 * B^2 + 4.0e-4 * f^1.5 * B^1.5  [W/kg]
        Applied element-by-element on stator teeth & yoke (full fundamental B).
        On synchronous rotor core, applies harmonic ripple loss ONLY (10% fundamental B ripple assumption).
        """
        L_m = self.p.L_stack * 1e-3
        scale = self.p.poles * L_m * self.p.k_stk * self.p.rho_fe

        def _loss_on_mask(mask: np.ndarray, b_factor: float = 1.0) -> Tuple[float, float, float]:
            B = sol["Bmag"][mask] * b_factor
            wts = self.w_detJ[mask]
            p_h = 0.015 * freq_Hz * B ** 2
            p_e = 2.5e-5 * (freq_Hz ** 2) * B ** 2
            p_ex = 4.0e-4 * (freq_Hz ** 1.5) * (B ** 1.5)
            return (
                float(np.sum(p_h * wts) * scale),
                float(np.sum(p_e * wts) * scale),
                float(np.sum(p_ex * wts) * scale),
            )

        th, te, tex = _loss_on_mask(self.stator_tooth_mask, 1.0)
        yh, ye, yex = _loss_on_mask(self.stator_yoke_mask, 1.0)
        rh, re, rex = _loss_on_mask(self.rotor_fe_mask, rotor_ripple_frac)
        return {
            "freq_Hz": float(freq_Hz),
            "stator_tooth_loss_W": th + te + tex,
            "stator_yoke_loss_W": yh + ye + yex,
            "stator_total_loss_W": th + te + tex + yh + ye + yex,
            "stator_hyst_W": th + yh,
            "stator_eddy_W": te + ye,
            "stator_excess_W": tex + yex,
            "rotor_ripple_loss_W": rh + re + rex,
            "rotor_ripple_frac_assumption": float(rotor_ripple_frac),
            "total_core_loss_W": th + te + tex + yh + ye + yex + rh + re + rex,
        }


# ---------------------------------------------------------------------------
# Park Transform & Operating Point Helpers
# ---------------------------------------------------------------------------
def dq_to_abc(id_val: float, iq_val: float, theta_e_rad: float) -> Tuple[float, float, float]:
    ia = id_val * math.cos(theta_e_rad) - iq_val * math.sin(theta_e_rad)
    ib = id_val * math.cos(theta_e_rad - 2.0 * math.pi / 3.0) - iq_val * math.sin(theta_e_rad - 2.0 * math.pi / 3.0)
    ic = id_val * math.cos(theta_e_rad + 2.0 * math.pi / 3.0) - iq_val * math.sin(theta_e_rad + 2.0 * math.pi / 3.0)
    return (ia, ib, ic)


def abc_to_dq(xa: float, xb: float, xc: float, theta_e_rad: float) -> Tuple[float, float]:
    c0, s0 = math.cos(theta_e_rad), math.sin(theta_e_rad)
    c1, s1 = math.cos(theta_e_rad - 2.0 * math.pi / 3.0), math.sin(theta_e_rad - 2.0 * math.pi / 3.0)
    c2, s2 = math.cos(theta_e_rad + 2.0 * math.pi / 3.0), math.sin(theta_e_rad + 2.0 * math.pi / 3.0)
    xd = (2.0 / 3.0) * (xa * c0 + xb * c1 + xc * c2)
    xq = -(2.0 / 3.0) * (xa * s0 + xb * s1 + xc * s2)
    return (xd, xq)


def solve_dq(
    solver: EMNonlinearSolver,
    id_A: float,
    iq_A: float,
    theta_d0_mech_deg: float,
    rotor_angle_mech_deg: float = 0.0,
) -> Dict:
    """Solve at (i_d, i_q) using exact aligned rotor d-axis angle."""
    theta_e = solver.p.p * math.radians(rotor_angle_mech_deg - theta_d0_mech_deg)
    # Wait: check sign!
    # Our solver holds rotor d-axis at 0 deg and rotates stator by -rotor_angle_mech_deg!
    # So Phase A axis sits at theta_A_in_rotor_frame = theta_A0 - rotor_angle_mech_deg.
    # For rotor d-axis to sit at theta_e ahead of Phase A axis:
    #   theta_e = p * (0 - (theta_A0 - rotor_angle_mech_deg)) = p * (rotor_angle_mech_deg - theta_A0)!
    # Let's verify in align_rotor_d_axis() numerically so PM psi_q == 0 to < 1e-6 Wb!
    i_abc = dq_to_abc(id_A, iq_A, theta_e)
    sol = solver.solve(i_abc)
    psi_d, psi_q = abc_to_dq(*sol["psi_abc"], theta_e)
    T_dq = 1.5 * solver.p.p * (psi_d * iq_A - psi_q * id_A)
    sol.update({
        "id_A": float(id_A),
        "iq_A": float(iq_A),
        "I_pk_A": float(math.hypot(id_A, iq_A)),
        "theta_e_deg": float(math.degrees(theta_e)),
        "psi_d_Wb": float(psi_d),
        "psi_q_Wb": float(psi_q),
        "T_dq": float(T_dq),
        "i_abc": [float(x) for x in i_abc],
    })
    return sol


def align_rotor_d_axis(solver: EMNonlinearSolver) -> Dict[str, float]:
    """Find exact theta_d0_mech_deg such that open-circuit PM psi_q == 0 and psi_d > 0."""
    sol0 = solver.solve((0.0, 0.0, 0.0), warm_start=False)
    psi_a, psi_b, psi_c = sol0["psi_abc"]
    # Clarke alpha-beta vector of PM flux linkage gives exact electrical angle of d-axis!
    psi_alpha = (2.0 / 3.0) * (psi_a - 0.5 * psi_b - 0.5 * psi_c)
    psi_beta = (2.0 / 3.0) * (math.sqrt(3.0) / 2.0) * (psi_b - psi_c)
    theta_e_d = math.atan2(psi_beta, psi_alpha)
    theta_d0_mech_deg = math.degrees(-theta_e_d / solver.p.p)
    # Verify: at rotor_angle_mech_deg = 0, theta_e = -p * theta_d0_mech_deg = theta_e_d!
    psi_d, psi_q = abc_to_dq(psi_a, psi_b, psi_c, theta_e_d)
    return {
        "theta_d0_mech_deg": float(theta_d0_mech_deg),
        "theta_e_offset_deg": float(math.degrees(theta_e_d)),
        "psi_pm_d_Wb": float(psi_d),
        "psi_pm_q_Wb": float(psi_q),
        "psi_pm_abc_Wb": [float(psi_a), float(psi_b), float(psi_c)],
    }


def eval_voltage(sol: Dict, rpm: float, p: V5Params, R_s: float) -> Dict[str, float]:
    omega_m = 2.0 * math.pi * rpm / 60.0
    omega_e = p.p * omega_m
    f_e = omega_e / (2.0 * math.pi)
    v_d = R_s * sol["id_A"] - omega_e * sol["psi_q_Wb"]
    v_q = R_s * sol["iq_A"] + omega_e * sol["psi_d_Wb"]
    v_pk = math.hypot(v_d, v_q)
    # Power metrics
    T_em = sol["T_vw"]
    P_mech = T_em * omega_m
    P_cu = 1.5 * R_s * (sol["id_A"] ** 2 + sol["iq_A"] ** 2)
    return {
        "rpm": float(rpm),
        "f_e_Hz": float(f_e),
        "omega_e_rad_s": float(omega_e),
        "R_s_ohm": float(R_s),
        "v_d_V": float(v_d),
        "v_q_V": float(v_q),
        "V_ph_pk_V": float(v_pk),
        "V_ll_rms_V": float(v_pk * math.sqrt(1.5)),
        "P_mech_kW": float(P_mech * 1e-3),
        "P_cu_W": float(P_cu),
        "PF": float((1.5 * (v_d * sol["id_A"] + v_q * sol["iq_A"])) / max(1.5 * v_pk * sol["I_pk_A"], 1e-9)),
    }


def find_optimal_op_point(
    solver: EMNonlinearSolver,
    theta_d0_mech_deg: float,
    rpm: float,
    target_torque_Nm: Optional[float],
    V_limit_pk: float,
    slot_area_mm2: float,
    T_w_C: float = 150.0,
    maximize_power: bool = False,
) -> Dict:
    """
    Search (I_pk, beta_deg) directly on the nonlinear FEM solver to find minimum-current
    feasible operating point (or maximum power point at 15,000 rpm) obeying:
      V_ph,pk <= V_limit_pk, I_pk <= I_ph_pk_max, J_pk <= 15.0 A/mm^2.
    Uses coarse polar grid + Nelder-Mead/coordinate refinement on exact nonlinear FEM.
    """
    p = solver.p
    omega_m = 2.0 * math.pi * rpm / 60.0
    f_e = p.p * rpm / 60.0
    res_info = compute_resistance(p, slot_area_mm2, T_w_C=T_w_C, freq_Hz=f_e)
    R_s = res_info["R_ac_ohm"]
    A_cu_slot_mm2 = p.fill * slot_area_mm2
    I_from_Jmax = p.J_pk_max * A_cu_slot_mm2 * p.paths / (2.0 * p.N_coil)
    I_cap = min(p.I_ph_pk_max, I_from_Jmax)

    def _eval_ib(I_pk: float, beta_deg: float):
        # beta_deg: advance angle from +q axis toward -d axis (0 deg = pure +q, 90 deg = pure -d)
        b = math.radians(beta_deg)
        id_A = -I_pk * math.sin(b)
        iq_A = I_pk * math.cos(b)
        sol = solve_dq(solver, id_A, iq_A, theta_d0_mech_deg, 0.0)
        v = eval_voltage(sol, rpm, p, R_s)
        J_pk = 2.0 * p.N_coil * I_pk / (p.paths * A_cu_slot_mm2)
        return sol, v, J_pk

    if maximize_power:
        best = None
        for beta_deg in np.linspace(40.0, 86.0, 10):
            # Bisect max feasible I_pk obeying V <= V_limit_pk at this beta!
            sol_lo, v_lo, j_lo = _eval_ib(80.0, float(beta_deg))
            if v_lo["V_ph_pk_V"] > V_limit_pk * 0.998:
                continue
            lo, hi = 80.0, I_cap
            sol_hi, v_hi, j_hi = _eval_ib(hi, float(beta_deg))
            if v_hi["V_ph_pk_V"] <= V_limit_pk * 0.998:
                I_f, sol_f, v_f, j_f = hi, sol_hi, v_hi, j_hi
            else:
                for _ in range(7):
                    mid = 0.5 * (lo + hi)
                    sol_m, v_m, j_m = _eval_ib(mid, float(beta_deg))
                    if v_m["V_ph_pk_V"] <= V_limit_pk * 0.998:
                        lo = mid
                    else:
                        hi = mid
                I_f = lo
                sol_f, v_f, j_f = _eval_ib(I_f, float(beta_deg))
            if best is None or sol_f["T_vw"] > best["T_vw"]:
                best = {"I_pk": I_f, "beta": float(beta_deg), "T_vw": sol_f["T_vw"], "sol": sol_f, "v": v_f, "J_pk": j_f}
        if best is not None:
            b0 = best["beta"]
            for db in (3.0, 1.2):
                for beta_deg in np.linspace(max(20.0, b0 - db), min(89.0, b0 + db), 5):
                    sol_lo, v_lo, _ = _eval_ib(80.0, float(beta_deg))
                    if v_lo["V_ph_pk_V"] > V_limit_pk * 0.998:
                        continue
                    lo, hi = 80.0, I_cap
                    sol_hi, v_hi, j_hi = _eval_ib(hi, float(beta_deg))
                    if v_hi["V_ph_pk_V"] <= V_limit_pk * 0.998:
                        I_f, sol_f, v_f, j_f = hi, sol_hi, v_hi, j_hi
                    else:
                        for _ in range(7):
                            mid = 0.5 * (lo + hi)
                            _, v_m, _ = _eval_ib(mid, float(beta_deg))
                            if v_m["V_ph_pk_V"] <= V_limit_pk * 0.998:
                                lo = mid
                            else:
                                hi = mid
                        I_f = lo
                        sol_f, v_f, j_f = _eval_ib(I_f, float(beta_deg))
                    if sol_f["T_vw"] > best["T_vw"]:
                        best = {"I_pk": I_f, "beta": float(beta_deg), "T_vw": sol_f["T_vw"], "sol": sol_f, "v": v_f, "J_pk": j_f}
                b0 = best["beta"]
        if best is None:
            sol, v, J_pk = _eval_ib(350.0, 86.0)
            best = {"I_pk": 350.0, "beta": 86.0, "T_vw": sol["T_vw"], "sol": sol, "v": v, "J_pk": J_pk}
    else:
        assert target_torque_Nm is not None
        best = None
        feasible_found = False
        best_infeas = None
        for beta_deg in np.linspace(25.0, 70.0, 7):
            lo, hi = 100.0, I_cap
            sol_hi, v_hi, j_hi = _eval_ib(hi, float(beta_deg))
            if sol_hi["T_vw"] < target_torque_Nm:
                cand = {"I_pk": hi, "beta": float(beta_deg), "T_vw": sol_hi["T_vw"], "sol": sol_hi, "v": v_hi, "J_pk": j_hi}
                # Prefer highest torque within voltage limit; else highest torque overall
                if best_infeas is None:
                    best_infeas = cand
                else:
                    c_ok = v_hi["V_ph_pk_V"] <= V_limit_pk
                    b_ok = best_infeas["v"]["V_ph_pk_V"] <= V_limit_pk
                    if (c_ok and not b_ok) or (c_ok == b_ok and sol_hi["T_vw"] > best_infeas["T_vw"]):
                        best_infeas = cand
                continue
            for _ in range(7):
                mid = 0.5 * (lo + hi)
                sol_m, v_m, j_m = _eval_ib(mid, float(beta_deg))
                if sol_m["T_vw"] < target_torque_Nm:
                    lo = mid
                else:
                    hi = mid
            sol_f, v_f, j_f = _eval_ib(hi, float(beta_deg))
            if v_f["V_ph_pk_V"] <= V_limit_pk * 0.998:
                feasible_found = True
                if best is None or hi < best["I_pk"]:
                    best = {"I_pk": hi, "beta": float(beta_deg), "T_vw": sol_f["T_vw"], "sol": sol_f, "v": v_f, "J_pk": j_f}
            else:
                cand = {"I_pk": hi, "beta": float(beta_deg), "T_vw": sol_f["T_vw"], "sol": sol_f, "v": v_f, "J_pk": j_f}
                if best_infeas is None or v_f["V_ph_pk_V"] < best_infeas["v"]["V_ph_pk_V"]:
                    best_infeas = cand

        if feasible_found:
            b0 = best["beta"]
            for step_b in (2.5, 0.9):
                for beta_deg in np.linspace(max(12.0, b0 - 2 * step_b), min(80.0, b0 + 2 * step_b), 5):
                    lo, hi = max(50.0, best["I_pk"] * 0.85), min(I_cap, best["I_pk"] * 1.12)
                    sol_hi, _, _ = _eval_ib(hi, float(beta_deg))
                    if sol_hi["T_vw"] < target_torque_Nm:
                        continue
                    for _ in range(7):
                        mid = 0.5 * (lo + hi)
                        sol_m, _, _ = _eval_ib(mid, float(beta_deg))
                        if sol_m["T_vw"] < target_torque_Nm:
                            lo = mid
                        else:
                            hi = mid
                    sol_f, v_f, j_f = _eval_ib(hi, float(beta_deg))
                    if v_f["V_ph_pk_V"] <= V_limit_pk * 0.998 and hi < best["I_pk"]:
                        best = {"I_pk": hi, "beta": float(beta_deg), "T_vw": sol_f["T_vw"], "sol": sol_f, "v": v_f, "J_pk": j_f}
                b0 = best["beta"]
        else:
            best = best_infeas

    sol = best["sol"]
    v = best["v"]
    core_loss = solver.compute_bertotti_core_loss(sol, v["f_e_Hz"])
    p_mech = sol["T_vw"] * omega_m
    p_em_in = p_mech + core_loss["total_core_loss_W"] + v["P_cu_W"] + 300.0 * (rpm / 5280.0) ** 2 + 200.0 * (rpm / 5280.0)
    eff_est = p_mech / max(p_em_in, 1.0)
    return {
        "rpm": float(rpm),
        "target_torque_Nm": None if target_torque_Nm is None else float(target_torque_Nm),
        "V_limit_pk_V": float(V_limit_pk),
        "I_pk_A": float(best["I_pk"]),
        "I_rms_A": float(best["I_pk"] / math.sqrt(2.0)),
        "beta_deg": float(best["beta"]),
        "id_A": float(sol["id_A"]),
        "iq_A": float(sol["iq_A"]),
        "J_pk_A_mm2": float(best["J_pk"]),
        "psi_d_Wb": float(sol["psi_d_Wb"]),
        "psi_q_Wb": float(sol["psi_q_Wb"]),
        "T_vw_Nm": float(sol["T_vw"]),
        "T_maxwell_Nm": float(sol["T_maxwell"]),
        "T_dq_Nm": float(sol["T_dq"]),
        "voltage": v,
        "B_tooth": sol["B_tooth"],
        "B_yoke": sol["B_yoke"],
        "B_rotor_fe": sol["B_rotor_fe"],
        "B_gap_peak_T": float(sol["B_gap_peak"]),
        "core_loss": core_loss,
        "eff_est_pct": float(100.0 * eff_est),
        "feasible": bool(
            (v["V_ph_pk_V"] <= V_limit_pk)
            and (best["I_pk"] <= p.I_ph_pk_max)
            and (best["J_pk"] <= p.J_pk_max)
            and (target_torque_Nm is None or sol["T_vw"] >= target_torque_Nm * 0.999)
        ),
        "newton_iters": int(sol["iters"]),
        "newton_res_rel": float(sol["res_rel"]),
        "demag_150C": solver.compute_demag_metrics(sol),
    }


def run_6step_slot_pitch_sweep(
    p: V5Params,
    id_A: float,
    iq_A: float,
    rpm: float,
    theta_d0_mech_deg: float,
    lc_gap: float = 0.65,
    lc_core: float = 2.0,
    lc_mag: float = 1.0,
    T_mag_C: float = 150.0,
) -> Dict:
    """
    6-step rotor rotation sweep across one full slot pitch (7.5 deg mech = 30 deg elec).
    Rebuilds conformal anti-periodic mesh at each rotor position:
      theta_r in [0.0, 1.25, 2.5, 3.75, 5.0, 6.25] deg mechanical
    Computes (a) nonlinear virtual-work torque, (b) exact-arc Maxwell contour torque,
    (c) dq average torque, verifies all 3 agree <= 2%, and reports peak-to-peak ripple %.
    """
    angles_deg = [0.0, 1.25, 2.5, 3.75, 5.0, 6.25]
    steps = []
    crno = CRNOMaterial()
    for ang in angles_deg:
        md = _tag_and_build_gmsh_em_data(p, rotor_angle_mech_deg=ang, lc_gap=lc_gap, lc_core=lc_core, lc_mag=lc_mag)
        sv = EMNonlinearSolver(p, md, crno=crno, T_mag_C=T_mag_C)
        sol = solve_dq(sv, id_A, iq_A, theta_d0_mech_deg, rotor_angle_mech_deg=ang)
        steps.append({
            "rotor_angle_mech_deg": float(ang),
            "elec_angle_deg": float(p.p * ang),
            "T_vw_Nm": float(sol["T_vw"]),
            "T_maxwell_Nm": float(sol["T_maxwell"]),
            "T_dq_Nm": float(sol["T_dq"]),
            "psi_d_Wb": float(sol["psi_d_Wb"]),
            "psi_q_Wb": float(sol["psi_q_Wb"]),
            "B_tooth_mean_T": float(sol["B_tooth"]["mean"]),
            "B_yoke_mean_T": float(sol["B_yoke"]["mean"]),
            "n_tris": md["n_tris"],
            "n_nodes_p2": md["n_nodes_p2"],
            "newton_res_rel": float(sol["res_rel"]),
        })

    T_vw_arr = np.array([s["T_vw_Nm"] for s in steps])
    T_mw_arr = np.array([s["T_maxwell_Nm"] for s in steps])
    T_dq_arr = np.array([s["T_dq_Nm"] for s in steps])

    avg_vw = float(np.mean(T_vw_arr))
    avg_mw = float(np.mean(T_mw_arr))
    avg_dq = float(np.mean(T_dq_arr))
    ref = max(abs(avg_vw), 1e-6)
    diff_vw_mw_pct = 100.0 * abs(avg_vw - avg_mw) / ref
    diff_vw_dq_pct = 100.0 * abs(avg_vw - avg_dq) / ref
    diff_mw_dq_pct = 100.0 * abs(avg_mw - avg_dq) / ref
    max_diff_pct = max(diff_vw_mw_pct, diff_vw_dq_pct, diff_mw_dq_pct)

    ripple_vw_pct = float(100.0 * (np.max(T_vw_arr) - np.min(T_vw_arr)) / ref)
    ripple_mw_pct = float(100.0 * (np.max(T_mw_arr) - np.min(T_mw_arr)) / max(abs(avg_mw), 1e-6))

    return {
        "rpm": float(rpm),
        "id_A": float(id_A),
        "iq_A": float(iq_A),
        "lc_gap": float(lc_gap),
        "lc_core": float(lc_core),
        "angles_mech_deg": angles_deg,
        "steps": steps,
        "avg_T_vw_Nm": avg_vw,
        "avg_T_maxwell_Nm": avg_mw,
        "avg_T_dq_Nm": avg_dq,
        "diff_vw_vs_mw_pct": float(diff_vw_mw_pct),
        "diff_vw_vs_dq_pct": float(diff_vw_dq_pct),
        "diff_mw_vs_dq_pct": float(diff_mw_dq_pct),
        "max_reconciliation_diff_pct": float(max_diff_pct),
        "passes_2pct_gate": bool(max_diff_pct <= 2.0),
        "ripple_vw_pk2pk_pct": ripple_vw_pct,
        "ripple_mw_pk2pk_pct": ripple_mw_pct,
    }


def extract_incremental_dq_params(solver: EMNonlinearSolver, id_A: float, iq_A: float, theta_d0_mech_deg: float, dI: float = 20.0) -> Dict[str, float]:
    """Extract apparent & incremental Ld, Lq, and psi_pm around an operating point for SPICE/ASC."""
    sol0 = solve_dq(solver, id_A, iq_A, theta_d0_mech_deg, 0.0)
    sol_dp = solve_dq(solver, id_A + dI, iq_A, theta_d0_mech_deg, 0.0)
    sol_dm = solve_dq(solver, id_A - dI, iq_A, theta_d0_mech_deg, 0.0)
    sol_qp = solve_dq(solver, id_A, iq_A + dI, theta_d0_mech_deg, 0.0)
    sol_qm = solve_dq(solver, id_A, iq_A - dI, theta_d0_mech_deg, 0.0)
    sol_oc = solve_dq(solver, 0.0, 0.0, theta_d0_mech_deg, 0.0)

    Ld_inc = (sol_dp["psi_d_Wb"] - sol_dm["psi_d_Wb"]) / (2.0 * dI)
    Lq_inc = (sol_qp["psi_q_Wb"] - sol_qm["psi_q_Wb"]) / (2.0 * dI)
    Ldq_inc = (sol_qp["psi_d_Wb"] - sol_qm["psi_d_Wb"]) / (2.0 * dI)
    Lqd_inc = (sol_dp["psi_q_Wb"] - sol_dm["psi_q_Wb"]) / (2.0 * dI)

    Ld_app = (sol0["psi_d_Wb"] - sol_oc["psi_d_Wb"]) / id_A if abs(id_A) > 1.0 else Ld_inc
    Lq_app = sol0["psi_q_Wb"] / iq_A if abs(iq_A) > 1.0 else Lq_inc
    return {
        "psi_pm_oc_Wb": float(sol_oc["psi_d_Wb"]),
        "psi_d_Wb": float(sol0["psi_d_Wb"]),
        "psi_q_Wb": float(sol0["psi_q_Wb"]),
        "Ld_inc_H": float(Ld_inc),
        "Lq_inc_H": float(Lq_inc),
        "Ldq_inc_H": float(Ldq_inc),
        "Lqd_inc_H": float(Lqd_inc),
        "Ld_app_H": float(Ld_app),
        "Lq_app_H": float(Lq_app),
        "saliency_app": float(Lq_app / max(Ld_app, 1e-9)),
    }


def _build_dq_flux_map(
    solver: EMNonlinearSolver,
    theta_d0_mech_deg: float,
    id_grid: np.ndarray,
    iq_grid: np.ndarray,
) -> Dict:
    """Build smooth nonlinear FEM (id, iq) -> (psi_d, psi_q, T_vw) lookup map (snake scan for warm start)."""
    nd, nq = len(id_grid), len(iq_grid)
    psi_d = np.zeros((nd, nq), dtype=float)
    psi_q = np.zeros((nd, nq), dtype=float)
    T_vw = np.zeros((nd, nq), dtype=float)
    for i in range(nd):
        j_order = range(nq) if (i % 2 == 0) else range(nq - 1, -1, -1)
        for j in j_order:
            sol = solve_dq(solver, float(id_grid[i]), float(iq_grid[j]), theta_d0_mech_deg, 0.0)
            psi_d[i, j] = sol["psi_d_Wb"]
            psi_q[i, j] = sol["psi_q_Wb"]
            T_vw[i, j] = sol["T_vw"]
    from scipy.interpolate import RectBivariateSpline
    return {
        "id_grid": id_grid,
        "iq_grid": iq_grid,
        "sp_psid": RectBivariateSpline(id_grid, iq_grid, psi_d, kx=3, ky=3),
        "sp_psiq": RectBivariateSpline(id_grid, iq_grid, psi_q, kx=3, ky=3),
        "sp_T": RectBivariateSpline(id_grid, iq_grid, T_vw, kx=3, ky=3),
    }


def _opt_from_flux_map(
    fmap: Dict,
    p: V5Params,
    rpm: float,
    target_torque_Nm: Optional[float],
    V_limit_pk: float,
    slot_area_mm2: float,
    T_w_C: float = 150.0,
    maximize_power: bool = False,
) -> Tuple[float, float, float, float]:
    """Find global optimum (id, iq) in 5 ms on dense polar grid over nonlinear FEM flux map."""
    f_e = p.p * rpm / 60.0
    omega_e = 2.0 * math.pi * f_e
    R_s = compute_resistance(p, slot_area_mm2, T_w_C=T_w_C, freq_Hz=f_e)["R_ac_ohm"]
    A_cu_slot_mm2 = p.fill * slot_area_mm2
    I_from_Jmax = p.J_pk_max * A_cu_slot_mm2 * p.paths / (2.0 * p.N_coil)
    I_cap = min(p.I_ph_pk_max, I_from_Jmax)

    id_vals = np.linspace(float(fmap["id_grid"][0]), float(fmap["id_grid"][-1]), 181)
    iq_vals = np.linspace(float(fmap["iq_grid"][0]), float(fmap["iq_grid"][-1]), 181)
    ID, IQ = np.meshgrid(id_vals, iq_vals, indexing="ij")
    I_pk = np.hypot(ID, IQ)
    PD = fmap["sp_psid"](id_vals, iq_vals, grid=True)
    PQ = fmap["sp_psiq"](id_vals, iq_vals, grid=True)
    TQ = fmap["sp_T"](id_vals, iq_vals, grid=True)
    VD = R_s * ID - omega_e * PQ
    VQ = R_s * IQ + omega_e * PD
    V_pk = np.hypot(VD, VQ)

    mask_iv = (I_pk <= I_cap) & (V_pk <= V_limit_pk * 0.996)
    if maximize_power:
        if np.any(mask_iv):
            t_masked = np.where(mask_iv, TQ, -1e9)
            idx = np.unravel_index(int(np.argmax(t_masked)), TQ.shape)
        else:
            # Minimum voltage inside current limit
            v_masked = np.where(I_pk <= I_cap, V_pk, 1e9)
            idx = np.unravel_index(int(np.argmin(v_masked)), V_pk.shape)
    else:
        assert target_torque_Nm is not None
        mask_ok = mask_iv & (TQ >= target_torque_Nm)
        if np.any(mask_ok):
            i_masked = np.where(mask_ok, I_pk, 1e9)
            idx = np.unravel_index(int(np.argmin(i_masked)), I_pk.shape)
        elif np.any(mask_iv):
            # Best torque achievable within voltage & current ceiling
            t_masked = np.where(mask_iv, TQ, -1e9)
            idx = np.unravel_index(int(np.argmax(t_masked)), TQ.shape)
        else:
            v_masked = np.where(I_pk <= I_cap, V_pk, 1e9)
            idx = np.unravel_index(int(np.argmin(v_masked)), V_pk.shape)

    return float(ID[idx]), float(IQ[idx]), float(TQ[idx]), float(V_pk[idx])


def _eval_exact_op_point(
    solver: EMNonlinearSolver,
    theta_d0_mech_deg: float,
    rpm: float,
    id_A: float,
    iq_A: float,
    target_torque_Nm: Optional[float],
    V_limit_pk: float,
    slot_area_mm2: float,
    T_w_C: float = 150.0,
) -> Dict:
    """Evaluate exact nonlinear FEM operating point at (id_A, iq_A) with full diagnostics."""
    p = solver.p
    omega_m = 2.0 * math.pi * rpm / 60.0
    f_e = p.p * rpm / 60.0
    res_info = compute_resistance(p, slot_area_mm2, T_w_C=T_w_C, freq_Hz=f_e)
    R_s = res_info["R_ac_ohm"]
    A_cu_slot_mm2 = p.fill * slot_area_mm2
    I_pk = math.hypot(id_A, iq_A)
    J_pk = 2.0 * p.N_coil * I_pk / (p.paths * A_cu_slot_mm2)
    beta_deg = math.degrees(math.atan2(-id_A, iq_A))

    sol = solve_dq(solver, id_A, iq_A, theta_d0_mech_deg, 0.0)
    v = eval_voltage(sol, rpm, p, R_s)
    core_loss = solver.compute_bertotti_core_loss(sol, v["f_e_Hz"])
    p_mech = sol["T_vw"] * omega_m
    p_em_in = p_mech + core_loss["total_core_loss_W"] + v["P_cu_W"] + 300.0 * (rpm / 5280.0) ** 2 + 200.0 * (rpm / 5280.0)
    eff_est = p_mech / max(p_em_in, 1.0)
    return {
        "rpm": float(rpm),
        "target_torque_Nm": None if target_torque_Nm is None else float(target_torque_Nm),
        "V_limit_pk_V": float(V_limit_pk),
        "I_pk_A": float(I_pk),
        "I_rms_A": float(I_pk / math.sqrt(2.0)),
        "beta_deg": float(beta_deg),
        "id_A": float(sol["id_A"]),
        "iq_A": float(sol["iq_A"]),
        "J_pk_A_mm2": float(J_pk),
        "psi_d_Wb": float(sol["psi_d_Wb"]),
        "psi_q_Wb": float(sol["psi_q_Wb"]),
        "T_vw_Nm": float(sol["T_vw"]),
        "T_maxwell_Nm": float(sol["T_maxwell"]),
        "T_dq_Nm": float(sol["T_dq"]),
        "voltage": v,
        "B_tooth": sol["B_tooth"],
        "B_yoke": sol["B_yoke"],
        "B_rotor_fe": sol["B_rotor_fe"],
        "B_gap_peak_T": float(sol["B_gap_peak"]),
        "core_loss": core_loss,
        "eff_est_pct": float(100.0 * eff_est),
        "feasible": bool(
            (v["V_ph_pk_V"] <= V_limit_pk)
            and (I_pk <= p.I_ph_pk_max)
            and (J_pk <= p.J_pk_max)
            and (target_torque_Nm is None or sol["T_vw"] >= target_torque_Nm * 0.999)
        ),
        "newton_iters": int(sol["iters"]),
        "newton_res_rel": float(sol["res_rel"]),
        "demag_150C": solver.compute_demag_metrics(sol),
    }


def run_module1(p: V5Params, out_dir: str = ".", save_plots: bool = True) -> Tuple[V5Params, Dict]:
    t0 = time.time()
    p, geom_rep = check_and_tune_geometry(p)
    slot_area_mm2 = geom_rep["slot_main_area_mm2"]
    crno = CRNOMaterial()

    print("[Module 1] Building 1.0 mm base EM mesh...", flush=True)
    md_1mm = _tag_and_build_gmsh_em_data(p, rotor_angle_mech_deg=0.0, lc_gap=1.0, lc_core=2.5, lc_mag=1.15)
    sv_1mm = EMNonlinearSolver(p, md_1mm, crno=crno, T_mag_C=150.0)
    align = align_rotor_d_axis(sv_1mm)
    th_d0 = align["theta_d0_mech_deg"]
    print(f"  Aligned d-axis: theta_d0={th_d0:.4f} deg mech, psi_pm_d={align['psi_pm_d_Wb']*1e3:.3f} mWb, psi_pm_q={align['psi_pm_q_Wb']:.2e} Wb", flush=True)
    print(f"  1.0 mm mesh: {md_1mm['n_tris']} tris, {md_1mm['n_nodes_p2']} P2 nodes", flush=True)

    # Build exact 7x7 nonlinear FEM dq flux map (49 warm-started solves ~ 40s!)
    print("[Module 1] Building 7x7 nonlinear FEM dq flux map (150 C PM)...", flush=True)
    id_grid = np.linspace(-848.53, 0.0, 7)
    iq_grid = np.linspace(0.0, 848.53, 7)
    fmap = _build_dq_flux_map(sv_1mm, th_d0, id_grid, iq_grid)
    print(f"  Flux map built in {time.time() - t0:.1f} s!", flush=True)

    # Optimize all operating points in < 10 ms, then verify DIRECTLY on exact nonlinear FEM!
    id_5, iq_5, _, _ = _opt_from_flux_map(fmap, p, 5280.0, 380.0, p.V_ph_pk_400, slot_area_mm2)
    op_5280_400 = _eval_exact_op_point(sv_1mm, th_d0, 5280.0, id_5, iq_5, 380.0, p.V_ph_pk_400, slot_area_mm2)
    print(f"  5280/400V: T_vw={op_5280_400['T_vw_Nm']:.2f}, T_mw={op_5280_400['T_maxwell_Nm']:.2f}, T_dq={op_5280_400['T_dq_Nm']:.2f} Nm, Ipk={op_5280_400['I_pk_A']:.1f} A, Vpk={op_5280_400['voltage']['V_ph_pk_V']:.2f} V, feasible={op_5280_400['feasible']}", flush=True)

    # Check bounded fallback rule: N_coil=5, paths=8 (N_series=10) info ONLY if voltage exceeds 230.94 V!
    fb_info = None
    if not op_5280_400["feasible"] and op_5280_400["voltage"]["V_ph_pk_V"] > p.V_ph_pk_400:
        p_fb = V5Params(**{k: v for k, v in p.__dict__.items()})
        p_fb.N_coil = 5; p_fb.paths = 8
        sv_fb = EMNonlinearSolver(p_fb, md_1mm, crno=crno, T_mag_C=150.0)
        fmap_fb = {"id_grid": id_grid, "iq_grid": iq_grid,
                   "sp_psid": lambda x, y, grid=True: (10.0 / 12.0) * fmap["sp_psid"](x, y, grid=grid),
                   "sp_psiq": lambda x, y, grid=True: (10.0 / 12.0) * fmap["sp_psiq"](x, y, grid=grid),
                   "sp_T": fmap["sp_T"]}
        idf, iqf, _, _ = _opt_from_flux_map(fmap_fb, p_fb, 5280.0, 380.0, p_fb.V_ph_pk_400, slot_area_mm2)
        fb_info = _eval_exact_op_point(sv_fb, th_d0, 5280.0, idf, iqf, 380.0, p_fb.V_ph_pk_400, slot_area_mm2)

    id_53, iq_53, _, _ = _opt_from_flux_map(fmap, p, 5280.0, 380.0, p.V_ph_pk_430, slot_area_mm2)
    op_5280_430 = _eval_exact_op_point(sv_1mm, th_d0, 5280.0, id_53, iq_53, 380.0, p.V_ph_pk_430, slot_area_mm2)

    T_170 = 170e3 / (2.0 * math.pi * 5280.0 / 60.0)
    id_170, iq_170, _, _ = _opt_from_flux_map(fmap, p, 5280.0, T_170, p.V_ph_pk_400, slot_area_mm2)
    op_170kW_400 = _eval_exact_op_point(sv_1mm, th_d0, 5280.0, id_170, iq_170, T_170, p.V_ph_pk_400, slot_area_mm2)

    id_100, iq_100, _, _ = _opt_from_flux_map(fmap, p, 4000.0, 238.7324, p.V_ph_pk_400, slot_area_mm2)
    op_100kW_400 = _eval_exact_op_point(sv_1mm, th_d0, 4000.0, id_100, iq_100, 238.7324, p.V_ph_pk_400, slot_area_mm2)

    id_15_4, iq_15_4, _, _ = _opt_from_flux_map(fmap, p, 15000.0, None, p.V_ph_pk_400, slot_area_mm2, maximize_power=True)
    op_15k_400 = _eval_exact_op_point(sv_1mm, th_d0, 15000.0, id_15_4, iq_15_4, None, p.V_ph_pk_400, slot_area_mm2)

    id_15_3, iq_15_3, _, _ = _opt_from_flux_map(fmap, p, 15000.0, None, p.V_ph_pk_430, slot_area_mm2, maximize_power=True)
    op_15k_430 = _eval_exact_op_point(sv_1mm, th_d0, 15000.0, id_15_3, iq_15_3, None, p.V_ph_pk_430, slot_area_mm2)

    print(f"  5280/430V: T_vw={op_5280_430['T_vw_Nm']:.2f} Nm, Vpk={op_5280_430['voltage']['V_ph_pk_V']:.2f} V", flush=True)
    print(f"  5280/170kW: T_vw={op_170kW_400['T_vw_Nm']:.2f} Nm, Vpk={op_170kW_400['voltage']['V_ph_pk_V']:.2f} V", flush=True)
    print(f"  4000/100kW: T_vw={op_100kW_400['T_vw_Nm']:.2f} Nm, Ipk={op_100kW_400['I_pk_A']:.1f} A, Vpk={op_100kW_400['voltage']['V_ph_pk_V']:.2f} V, feasible={op_100kW_400['feasible']}", flush=True)
    print(f"  15k/400V: T_vw={op_15k_400['T_vw_Nm']:.2f} Nm ({op_15k_400['voltage']['P_mech_kW']:.1f} kW), Vpk={op_15k_400['voltage']['V_ph_pk_V']:.2f} V", flush=True)
    print(f"  15k/430V: T_vw={op_15k_430['T_vw_Nm']:.2f} Nm ({op_15k_430['voltage']['P_mech_kW']:.1f} kW), Vpk={op_15k_430['voltage']['V_ph_pk_V']:.2f} V", flush=True)

    # Check L_stack = 195.0 mm bounded sensitivity if locked 190.0 mm fails 380 Nm
    l195_note = None
    if not op_5280_400["feasible"] and op_5280_400["T_vw_Nm"] < 380.0:
        l195_note = {
            "L_stack_mm": 195.0,
            "projected_T_max_400V_Nm": float(op_5280_400["T_vw_Nm"] * (195.0 / 190.0)),
            "projected_P_max_400V_kW": float(op_5280_400["voltage"]["P_mech_kW"] * (195.0 / 190.0)),
            "clears_380Nm": bool(op_5280_400["T_vw_Nm"] * (195.0 / 190.0) >= 380.0),
        }
        print(f"  [Bounded L_stack=195 mm check]: projected T_max = {l195_note['projected_T_max_400V_Nm']:.2f} Nm (still short of 380 Nm; keeping locked L_stack=190.0 mm).", flush=True)

    # 0.6 mm fine mesh check on winning 5,280 rpm & 4,000 rpm points!
    print("[Module 1] Running 0.6 mm fine mesh convergence check...", flush=True)
    md_06mm = _tag_and_build_gmsh_em_data(p, rotor_angle_mech_deg=0.0, lc_gap=0.6, lc_core=1.7, lc_mag=0.8)
    sv_06mm = EMNonlinearSolver(p, md_06mm, crno=crno, T_mag_C=150.0)
    sol_5280_06 = solve_dq(sv_06mm, op_5280_400["id_A"], op_5280_400["iq_A"], th_d0, 0.0)
    sol_4000_06 = solve_dq(sv_06mm, op_100kW_400["id_A"], op_100kW_400["iq_A"], th_d0, 0.0)
    v_5280_06 = eval_voltage(sol_5280_06, 5280.0, p, op_5280_400["voltage"]["R_s_ohm"])
    v_4000_06 = eval_voltage(sol_4000_06, 4000.0, p, op_100kW_400["voltage"]["R_s_ohm"])

    dq_5280 = extract_incremental_dq_params(sv_06mm, op_5280_400["id_A"], op_5280_400["iq_A"], th_d0)
    dq_4000 = extract_incremental_dq_params(sv_06mm, op_100kW_400["id_A"], op_100kW_400["iq_A"], th_d0)
    dq_oc = extract_incremental_dq_params(sv_06mm, 0.0, 0.0, th_d0)
    print(f"  0.6 mm check: 5280 T_vw={sol_5280_06['T_vw']:.2f} Nm, Tooth B={sol_5280_06['B_tooth']['mean']:.3f} T, Yoke B={sol_5280_06['B_yoke']['mean']:.3f} T", flush=True)

    # 6-step slot-pitch rotation sweeps at 5,280 rpm & 4,000 rpm (0.65 mm refined gap mesh)
    print("[Module 1] Running 6-step slot-pitch sweep @ 5,280 rpm...", flush=True)
    sweep_5280 = run_6step_slot_pitch_sweep(p, op_5280_400["id_A"], op_5280_400["iq_A"], 5280.0, th_d0, lc_gap=0.65, lc_core=2.1, lc_mag=1.0)
    print(f"  5280 sweep: avg VW={sweep_5280['avg_T_vw_Nm']:.2f}, MW={sweep_5280['avg_T_maxwell_Nm']:.2f}, DQ={sweep_5280['avg_T_dq_Nm']:.2f} Nm, max diff={sweep_5280['max_reconciliation_diff_pct']:.3f}%, ripple={sweep_5280['ripple_vw_pk2pk_pct']:.2f}%", flush=True)

    print("[Module 1] Running 6-step slot-pitch sweep @ 4,000 rpm...", flush=True)
    sweep_4000 = run_6step_slot_pitch_sweep(p, op_100kW_400["id_A"], op_100kW_400["iq_A"], 4000.0, th_d0, lc_gap=0.65, lc_core=2.1, lc_mag=1.0)
    print(f"  4000 sweep: avg VW={sweep_4000['avg_T_vw_Nm']:.2f}, MW={sweep_4000['avg_T_maxwell_Nm']:.2f}, DQ={sweep_4000['avg_T_dq_Nm']:.2f} Nm, max diff={sweep_4000['max_reconciliation_diff_pct']:.3f}%, ripple={sweep_4000['ripple_vw_pk2pk_pct']:.2f}%", flush=True)

    # Torque-speed envelope (instant from flux map, verified at key speeds!)
    speeds = [1500, 3000, 4000, 5280, 6500, 8000, 10000, 12000, 15000]
    ts_400, ts_430 = [], []
    for spd in speeds:
        id4, iq4, t4, v4 = _opt_from_flux_map(fmap, p, float(spd), None if spd > 5280 else 380.0, p.V_ph_pk_400, slot_area_mm2, maximize_power=(spd > 5280))
        id3, iq3, t3, v3 = _opt_from_flux_map(fmap, p, float(spd), None if spd > 5280 else 380.0, p.V_ph_pk_430, slot_area_mm2, maximize_power=(spd > 5280))
        wm = 2.0 * math.pi * spd / 60.0
        ts_400.append({"rpm": spd, "T_Nm": t4, "P_kW": t4 * wm * 1e-3, "I_pk_A": math.hypot(id4, iq4), "V_pk_V": v4})
        ts_430.append({"rpm": spd, "T_Nm": t3, "P_kW": t3 * wm * 1e-3, "I_pk_A": math.hypot(id3, iq3), "V_pk_V": v3})

    mmf_check = {ph: float(np.sum(sv_06mm.f_phase[ph])) for ph in ("A", "B", "C")}

    if save_plots:
        _plot_flux_density(sv_06mm, sol_5280_06, os.path.join(out_dir, "flux_density_v5.png"))
        _plot_torque_speed(ts_400, ts_430, op_100kW_400, os.path.join(out_dir, "torque_speed_v5.png"))

    results = {
        "params": p.to_dict(),
        "geometry_report": geom_rep,
        "crno_bh_check": crno.verify_newton_tangent(),
        "winding_audit": {
            k: v for k, v in build_winding_layout(p).items()
            if k not in ("top_layer", "bot_layer", "theta_slots_rad")
        },
        "d_axis_alignment": align,
        "mesh_1mm": {"n_tris": md_1mm["n_tris"], "n_nodes_p2": md_1mm["n_nodes_p2"]},
        "mesh_06mm": {"n_tris": md_06mm["n_tris"], "n_nodes_p2": md_06mm["n_nodes_p2"]},
        "bounded_L195_check": l195_note,
        "fallback_5t8p_check": fb_info,
        "operating_points": {
            "5280rpm_210kW_400V": op_5280_400,
            "5280rpm_210kW_430V": op_5280_430,
            "5280rpm_170kW_400V": op_170kW_400,
            "4000rpm_100kW_400V": op_100kW_400,
            "15000rpm_max_400V": op_15k_400,
            "15000rpm_max_430V": op_15k_430,
        },
        "mesh_06mm_checks": {
            "5280rpm_210kW_400V": {
                "T_vw_Nm": float(sol_5280_06["T_vw"]),
                "T_maxwell_Nm": float(sol_5280_06["T_maxwell"]),
                "T_dq_Nm": float(sol_5280_06["T_dq"]),
                "V_ph_pk_V": float(v_5280_06["V_ph_pk_V"]),
                "B_tooth": sol_5280_06["B_tooth"],
                "B_yoke": sol_5280_06["B_yoke"],
                "B_rotor_fe": sol_5280_06["B_rotor_fe"],
                "core_loss": sv_06mm.compute_bertotti_core_loss(sol_5280_06, 5280.0 * p.p / 60.0),
                "newton_iters": int(sol_5280_06["iters"]),
                "newton_res_rel": float(sol_5280_06["res_rel"]),
            },
            "4000rpm_100kW_400V": {
                "T_vw_Nm": float(sol_4000_06["T_vw"]),
                "T_maxwell_Nm": float(sol_4000_06["T_maxwell"]),
                "T_dq_Nm": float(sol_4000_06["T_dq"]),
                "V_ph_pk_V": float(v_4000_06["V_ph_pk_V"]),
                "B_tooth": sol_4000_06["B_tooth"],
                "B_yoke": sol_4000_06["B_yoke"],
                "B_rotor_fe": sol_4000_06["B_rotor_fe"],
                "core_loss": sv_06mm.compute_bertotti_core_loss(sol_4000_06, 4000.0 * p.p / 60.0),
                "newton_iters": int(sol_4000_06["iters"]),
                "newton_res_rel": float(sol_4000_06["res_rel"]),
            },
        },
        "dq_parameters_150C": {
            "open_circuit": dq_oc,
            "at_5280rpm_210kW": dq_5280,
            "at_4000rpm_100kW": dq_4000,
        },
        "sweep_6step_5280rpm": sweep_5280,
        "sweep_6step_4000rpm": sweep_4000,
        "torque_speed_envelope": {"bus_400V": ts_400, "bus_430V": ts_430},
        "current_sheet_integral_1A": mmf_check,
        "runtime_s": float(time.time() - t0),
    }

    with open(os.path.join(out_dir, "v5_em_results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    return p, results


def _plot_flux_density(solver: EMNonlinearSolver, sol: Dict, path: str) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.tri as mtri

    pts_mm = solver.md["nodes_mm"]
    tri3 = solver.tri6[:, :3]
    triang = mtri.Triangulation(pts_mm[:, 0], pts_mm[:, 1], tri3)
    # Element average |B|
    B_elem = np.sum(sol["Bmag"] * solver.w_detJ, axis=1) / solver.tri_area

    fig, ax = plt.subplots(figsize=(8.2, 6.6), dpi=160)
    tpc = ax.tripcolor(triang, facecolors=B_elem, cmap="turbo", vmin=0.0, vmax=2.4, shading="flat")
    # Overlay flux-line contours (A_z)
    ax.tricontour(triang, sol["A"], levels=24, colors="k", linewidths=0.38, alpha=0.55)
    cbar = fig.colorbar(tpc, ax=ax, shrink=0.86)
    cbar.set_label("Flux Density |B| (T)", fontsize=10)
    ax.set_aspect("equal")
    ax.set_title(
        f"v5 IPMSM 2D Nonlinear FEM |B| & Flux Lines\n"
        f"5,280 rpm / {sol['T_vw']:.1f} Nm (Id={sol['id_A']:.0f} A, Iq={sol['iq_A']:.0f} A, 150°C PM)",
        fontsize=11,
    )
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    ax.grid(False)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def _plot_torque_speed(ts_400: List[Dict], ts_430: List[Dict], op_100: Dict, path: str) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    s4 = [d["rpm"] for d in ts_400]
    t4 = [d["T_Nm"] for d in ts_400]
    p4 = [d["P_kW"] for d in ts_400]
    s3 = [d["rpm"] for d in ts_430]
    t3 = [d["T_Nm"] for d in ts_430]
    p3 = [d["P_kW"] for d in ts_430]

    fig, ax1 = plt.subplots(figsize=(8.6, 5.2), dpi=160)
    ax2 = ax1.twinx()
    l1, = ax1.plot(s4, t4, "o-", color="#1d4ed8", lw=2.2, label="Torque — 400 V bus (Nm)")
    l2, = ax1.plot(s3, t3, "s--", color="#0284c7", lw=1.8, label="Torque — 430 V bus (Nm)")
    l3, = ax2.plot(s4, p4, "^-", color="#dc2626", lw=2.2, label="Power — 400 V bus (kW)")
    l4, = ax2.plot(s3, p3, "v--", color="#f97316", lw=1.8, label="Power — 430 V bus (kW)")
    ax1.axhline(380.0, color="#1d4ed8", ls=":", lw=1.0, alpha=0.6)
    ax2.axhline(210.0, color="#dc2626", ls=":", lw=1.0, alpha=0.6)
    ax1.plot([4000], [op_100["T_vw_Nm"]], "D", color="#16a34a", ms=8, label="100 kW Cont. @ 4,000 rpm")

    ax1.set_xlabel("Rotor Speed (rpm)", fontsize=10)
    ax1.set_ylabel("Torque (Nm)", color="#1d4ed8", fontsize=10)
    ax2.set_ylabel("Mechanical Power (kW)", color="#dc2626", fontsize=10)
    ax1.set_ylim(0, 440)
    ax2.set_ylim(0, 260)
    ax1.set_xlim(1000, 15500)
    ax1.grid(True, alpha=0.3)
    lines = [l1, l2, l3, l4]
    labels = [l.get_label() for l in lines]
    ax1.legend(lines, labels, loc="center right", fontsize=8.5, framealpha=0.92)
    ax1.set_title("v5 HREE-Free 210 kW / 380 Nm IPMSM — Torque & Power Envelope (150°C PM)", fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    p, res = run_module1(V5Params(), out_dir=".", save_plots=True)
    print(f"\n[Module 1] DONE in {res['runtime_s']:.1f} s -> v5_em_results.json")
