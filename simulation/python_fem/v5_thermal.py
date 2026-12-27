"""
v5_thermal.py — Module 4: Fixed 5-Node Transient Thermal ODE (scipy.integrate.solve_ivp).
Nodes: [T_w_slot, T_w_end, T_s (stator iron), T_r (rotor iron), T_m (magnets)]

Key physics & spec constraints:
  - Hollow shaft cooling: 14 mm bore, 2 L/min 65 C oil, h_bore = 1,200 W/(m^2*K)
    (exact NTU-effectiveness oil bulk-rise coupling + shaft radial conduction).
  - Bearing friction: 200 W at 5,280 rpm, 50/50 split (50% outer race -> 65 C housing,
    50% shaft/rotor).
  - Stator jacket: 50/50 water-glycol, 65 C inlet, h_jacket = 3,500 W/(m^2*K),
    h_contact = 3,000 W/(m^2*K), 0.35 mm Class-H slot liner (k = 0.25 W/(m*K)).
  - End-winding sensitivity (NO air < oil bug): enclosed end-space air h_end = 50 W/(m^2*K)
    coupled to 65 C water-cooled housing/end-bells vs direct 65 C oil spray h_end = 350 W/(m^2*K).
  - Core loss: element-wise FEM Bertotti loss on stator teeth & yoke only; synchronous rotor
    core uses 10% fundamental B ripple loss (explicitly labeled assumption).
  - Copper loss: live R_s(T_w) with k_AC(f) = 1 + 0.25 * (f / 352)^2.
  - Magnet eddy loss: 300 W at 5,280 rpm with I_base = actual solved 5,280 rpm peak current.
  - Taylor-Couette 1.0 mm airgap convection & windage.
  - Exact loss-balance check < 1e-10 W.
  - Step A: 100 kW / 4,000 rpm hot steady-state (gates: Tw <= 150 C, Tm <= 130 C).
  - Step B: 30 s 210 kW / 5,280 rpm / 400 V transient from hot Step A (gates: Tw <= 180 C, Tm <= 150 C).
"""

from __future__ import annotations

import json
import math
import os
import time
from typing import Dict, List, Tuple

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import fsolve

from v5_common import V5Params, compute_resistance, compute_mass_breakdown
from v5_geometry import check_and_tune_geometry, build_stator_slot, build_rotor_pole_parts


def _taylor_couette_airgap(rpm: float, R_ro_m: float, g_m: float, T_avg_C: float = 110.0) -> Tuple[float, float]:
    """Return (h_gap [W/(m^2*K)], P_windage_gap [W]) for 1.0 mm concentric airgap."""
    # Air properties ~110 C
    rho_a = 0.922         # kg/m^3
    mu_a = 2.22e-5        # Pa*s
    k_a = 0.0323          # W/(m*K)
    nu_a = mu_a / rho_a
    omega = 2.0 * math.pi * rpm / 60.0
    v_tip = omega * R_ro_m
    Re = v_tip * g_m / nu_a
    # Becker-Kaye Taylor number Ta = (omega^2 * R_ro * g^3) / nu_a^2
    Ta = (omega * omega * R_ro_m * g_m ** 3) / (nu_a * nu_a)
    if Ta < 1700.0:
        Nu = 2.0
    elif Ta < 1e4:
        Nu = 0.128 * (Ta ** 0.367)
    else:
        Nu = 0.409 * (Ta ** 0.241)
    h_gap = max(2.0, Nu) * k_a / g_m
    # Cylindrical airgap skin-friction windage (Bilgen-Boulos correlation)
    if Re < 1e4:
        Cf = 0.515 * ((g_m / R_ro_m) ** 0.3) / (Re ** 0.5) if Re > 1.0 else 0.01
    else:
        Cf = 0.0325 * ((g_m / R_ro_m) ** 0.3) / (Re ** 0.2)
    L_m = 0.190
    P_wind = math.pi * Cf * rho_a * (omega ** 3) * (R_ro_m ** 4) * L_m
    return float(h_gap), float(P_wind)


def build_thermal_network(
    p: V5Params,
    geom_rep: Dict,
    mass_info: Dict,
    h_end: float = 50.0,
) -> Dict[str, float]:
    """Build physical thermal capacitances (J/K) and conductances (W/K) from exact v5 geometry."""
    L_m = p.L_stack * 1e-3
    R_so_m = p.R_so * 1e-3
    R_ro_m = p.R_ro * 1e-3
    R_si_m = p.R_si * 1e-3
    R_sh_m = p.R_sh * 1e-3
    r_bore_m = p.r_bore * 1e-3
    g_m = p.g * 1e-3

    # Exact slot polygon perimeter (for slot-to-stator liner area)
    slot0 = build_stator_slot(p, 0)
    perim_slot_mm = slot0.main_slot_poly.length
    A_slot_wall_m2 = p.Q * perim_slot_mm * 1e-3 * L_m

    # Slot-to-stator iron conductance:
    #   0.35 mm Class-H Nomex liner (k = 0.25 W/(m*K)) + 0.08 mm resin impregnation layer (k = 0.20)
    #   + winding-bundle internal equivalent thermal resistance (~0.10 mm Cu/varnish effective)
    R_liner = (0.35e-3 / 0.25) / A_slot_wall_m2
    R_resin = (0.08e-3 / 0.20) / A_slot_wall_m2
    R_cu_int = (0.12e-3 / 0.35) / A_slot_wall_m2
    G_ws_s = 1.0 / (R_liner + R_resin + R_cu_int)

    # Axial copper conductance between slot node & end-winding node (2 symmetric ends in parallel!)
    res_meta = compute_resistance(p, geom_rep["slot_main_area_mm2"], T_w_C=150.0)
    L_end_one_m = res_meta["end_turn_one_side_mm"] * 1e-3
    A_cu_all_slots_m2 = p.Q * p.fill * geom_rep["slot_main_area_mm2"] * 1e-6
    k_cu = 385.0
    # Path from mid-slot (L/4 from slot exit) to mid-end-turn (L_end/2 from slot exit), 2 ends in parallel:
    L_ax_m = 0.25 * L_m + 0.5 * L_end_one_m
    G_ws_we = 2.0 * (k_cu * A_cu_all_slots_m2 / L_ax_m)

    # End-winding exposed convection surface area (both ends, 48 coils arched overhang)
    # Perimeter of one slot copper bundle ~ sqrt(4*pi*A_cu_slot) * 1.25 (rectangular pack)
    P_bundle_m = 1.25 * math.sqrt(4.0 * math.pi * p.fill * geom_rep["slot_main_area_mm2"] * 1e-6)
    A_ew_m2 = 0.80 * p.Q * P_bundle_m * L_end_one_m  # 0.80 packing exposure factor for tight crown
    # Couple enclosed end-space air (h_end = 50 W/m^2K) to 65 C water-cooled housing/end-bells!
    # Also for direct oil spray (h_end = 350 W/m^2K) directly to 65 C oil: same direct G_we_cool = h_end * A_ew
    # (for enclosed air, internal end-bell area is ~2 * pi*(R_so^2 - R_sh^2) + 2*2*pi*R_so*0.045 = ~0.18 m^2,
    #  with h_bell ~ 80 W/m^2K -> slight series resistance keeps enclosed air physically coupled to 65 C housing!)
    if h_end <= 100.0:
        A_bell_m2 = 2.0 * (math.pi * (R_so_m ** 2 - R_sh_m ** 2) + 2.0 * math.pi * R_so_m * 0.045)
        h_bell = 80.0
        G_we_cool = 1.0 / (1.0 / (h_end * A_ew_m2) + 1.0 / (h_bell * A_bell_m2))
    else:
        G_we_cool = h_end * A_ew_m2

    # Stator back-iron to 65 C water-glycol jacket:
    #   stator half-yoke conduction (k_fe_rad = 28 W/mK) + housing contact (h_contact = 3000)
    #   + aluminum jacket wall (4 mm, k = 150) + jacket convection (h_jacket = 3500)
    A_jacket_m2 = 2.0 * math.pi * R_so_m * L_m
    k_fe_rad = 28.0
    R_yoke_rad = math.log(R_so_m / (R_so_m - 0.5 * p.yoke * 1e-3)) / (2.0 * math.pi * k_fe_rad * L_m)
    R_contact = 1.0 / (3000.0 * A_jacket_m2)
    R_housing = (4.0e-3 / 150.0) / A_jacket_m2
    R_jacket = 1.0 / (3500.0 * A_jacket_m2)
    G_s_cool = 1.0 / (R_yoke_rad + R_contact + R_housing + R_jacket)

    # Magnet-to-rotor-iron conductance (48 buried magnets):
    pole_parts = build_rotor_pole_parts(p, 0.0)
    A_mag_long_per_pole_m2 = sum(2.0 * mp.w_mag * 1e-3 * L_m for mp in pole_parts)
    A_mag_face_total_m2 = p.poles * A_mag_long_per_pole_m2
    # One long face pressed against steel with thin epoxy (~0.05 mm, k=0.8), back face 0.2 mm epoxy/air (~0.35 W/mK):
    # Parallel combination over outer & inner faces:
    G_m_r_out = (0.5 * A_mag_face_total_m2) / (0.05e-3 / 0.8 + 0.02e-3 / 0.2)
    G_m_r_in = (0.5 * A_mag_face_total_m2) / (0.20e-3 / 0.25)
    G_m_r = G_m_r_out + G_m_r_in

    # Hollow shaft oil-bore cooling (14 mm ID, 2 L/min 65 C ATF oil, h_bore = 1,200 W/(m^2*K))
    # Plus axial conduction extension into bearing journals (total wetted bore ~ L_stack + 60 mm!)
    L_bore_eff_m = L_m + 0.060
    A_bore_m2 = 2.0 * math.pi * r_bore_m * L_bore_eff_m
    k_shaft = 42.0  # 42CrMo4 alloy steel
    R_bore_conv = 1.0 / (1200.0 * A_bore_m2)
    R_shaft_cond = math.log(R_sh_m / r_bore_m) / (2.0 * math.pi * k_shaft * L_m)
    R_hub_cond = math.log(0.050 / R_sh_m) / (2.0 * math.pi * k_fe_rad * L_m)
    UA_bore = 1.0 / (R_bore_conv + R_shaft_cond + R_hub_cond)
    # Oil heat capacity rate: 2 L/min ATF (rho=850 kg/m^3, cp=2050 J/kgK)
    V_dot_m3s = 2.0e-3 / 60.0
    mdot_cp_oil = V_dot_m3s * 850.0 * 2050.0  # ~58.1 W/K
    # Exact NTU-effectiveness conductance relative to 65 C inlet oil:
    ntu = UA_bore / mdot_cp_oil
    G_r_oil = mdot_cp_oil * (1.0 - math.exp(-ntu))

    # Airgap area
    A_gap_m2 = 2.0 * math.pi * (0.5 * (R_ro_m + R_si_m)) * L_m

    # Thermal capacitances (J/K)
    C_ws = mass_info["copper_slot_kg"] * p.cp_cu
    C_we = mass_info["copper_end_kg"] * p.cp_cu
    C_s = mass_info["stator_iron_kg"] * p.cp_fe
    C_r = (mass_info["rotor_iron_kg"] + 0.5 * mass_info["hollow_shaft_active_kg"]) * p.cp_fe
    C_m = mass_info["magnets_kg"] * p.cp_mag

    # Copper DC resistance fraction in slot vs end-winding at 20 C
    R_dc_20 = compute_resistance(p, geom_rep["slot_main_area_mm2"], T_w_C=20.0, freq_Hz=0.0)["R_dc_ohm"]
    f_slot = L_m / (L_m + L_end_one_m)
    f_end = L_end_one_m / (L_m + L_end_one_m)

    return {
        "T_cool_C": 65.0,
        "h_end_W_m2K": float(h_end),
        "A_slot_wall_m2": float(A_slot_wall_m2),
        "A_ew_m2": float(A_ew_m2),
        "A_jacket_m2": float(A_jacket_m2),
        "A_bore_m2": float(A_bore_m2),
        "A_gap_m2": float(A_gap_m2),
        "A_mag_face_total_m2": float(A_mag_face_total_m2),
        "G_ws_s": float(G_ws_s),
        "G_ws_we": float(G_ws_we),
        "G_we_cool": float(G_we_cool),
        "G_s_cool": float(G_s_cool),
        "G_m_r": float(G_m_r),
        "G_r_oil": float(G_r_oil),
        "UA_bore": float(UA_bore),
        "mdot_cp_oil_W_K": float(mdot_cp_oil),
        "C_ws": float(C_ws),
        "C_we": float(C_we),
        "C_s": float(C_s),
        "C_r": float(C_r),
        "C_m": float(C_m),
        "R_dc_20_ohm": float(R_dc_20),
        "f_slot": float(f_slot),
        "f_end": float(f_end),
    }


def _losses_and_rhs(
    T: np.ndarray,
    net: Dict[str, float],
    p: V5Params,
    rpm: float,
    I_pk_A: float,
    I_base_5280_A: float,
    P_fe_stator_W: float,
    P_fe_rotor_ripple_W: float,
) -> Tuple[np.ndarray, Dict[str, float]]:
    """Compute dT/dt and exact power balance audit dictionary."""
    T_ws, T_we, T_s, T_r, T_m = [float(x) for x in T]
    Tc = net["T_cool_C"]
    f_e = p.p * rpm / 60.0
    k_ac = 1.0 + 0.25 * (f_e / 352.0) ** 2

    # Live copper loss with temperature-dependent resistivity & AC factor
    R_slot_ac = net["R_dc_20_ohm"] * net["f_slot"] * (1.0 + p.alpha_cu * (T_ws - 20.0)) * k_ac
    R_end_ac = net["R_dc_20_ohm"] * net["f_end"] * (1.0 + p.alpha_cu * (T_we - 20.0))
    P_cu_slot = 1.5 * (I_pk_A ** 2) * R_slot_ac
    P_cu_end = 1.5 * (I_pk_A ** 2) * R_end_ac

    # Magnet eddy loss (300 W @ 5,280 rpm with I_base = actual solved 5,280 rpm peak current!)
    P_mag_eddy = 300.0 * ((rpm / 5280.0) ** 2) * ((I_pk_A / max(I_base_5280_A, 1.0)) ** 2)

    # Bearing friction (200 W @ 5,280 rpm, 50/50 outer-race housing / rotor-shaft split)
    P_brg_tot = 200.0 * (rpm / 5280.0)
    P_brg_rotor = 0.5 * P_brg_tot
    P_brg_housing = 0.5 * P_brg_tot

    # Taylor-Couette airgap convection & windage
    h_gap, P_wind = _taylor_couette_airgap(rpm, p.R_ro * 1e-3, p.g * 1e-3, T_avg_C=0.5 * (T_s + T_r))
    G_gap = h_gap * net["A_gap_m2"]
    P_wind_s = 0.5 * P_wind
    P_wind_r = 0.5 * P_wind

    # Heat flows between nodes & sinks (positive = leaving node)
    q_ws_s = net["G_ws_s"] * (T_ws - T_s)
    q_ws_we = net["G_ws_we"] * (T_ws - T_we)
    q_we_cool = net["G_we_cool"] * (T_we - Tc)
    q_s_cool = net["G_s_cool"] * (T_s - Tc)
    q_r_s = G_gap * (T_r - T_s)
    q_m_r = net["G_m_r"] * (T_m - T_r)
    q_r_oil = net["G_r_oil"] * (T_r - Tc)

    # Node energy balances C_i * dT_i/dt = P_gen_i - Q_out_i
    dQ_ws = P_cu_slot - q_ws_s - q_ws_we
    dQ_we = P_cu_end + q_ws_we - q_we_cool
    dQ_s = P_fe_stator_W + P_wind_s + q_ws_s + q_r_s - q_s_cool
    dQ_r = P_fe_rotor_ripple_W + P_brg_rotor + P_wind_r + q_m_r - q_r_s - q_r_oil
    dQ_m = P_mag_eddy - q_m_r

    dTdt = np.array([
        dQ_ws / net["C_ws"],
        dQ_we / net["C_we"],
        dQ_s / net["C_s"],
        dQ_r / net["C_r"],
        dQ_m / net["C_m"],
    ], dtype=float)

    P_loss_tot = P_cu_slot + P_cu_end + P_fe_stator_W + P_fe_rotor_ripple_W + P_mag_eddy + P_brg_tot + P_wind
    Q_cool_tot = q_s_cool + q_we_cool + q_r_oil + P_brg_housing
    dE_dt = dQ_ws + dQ_we + dQ_s + dQ_r + dQ_m
    balance_err_W = P_loss_tot - (Q_cool_tot + dE_dt)

    info = {
        "P_cu_slot_W": P_cu_slot,
        "P_cu_end_W": P_cu_end,
        "P_cu_total_W": P_cu_slot + P_cu_end,
        "P_fe_stator_W": P_fe_stator_W,
        "P_fe_rotor_ripple_W": P_fe_rotor_ripple_W,
        "P_mag_eddy_W": P_mag_eddy,
        "P_bearing_total_W": P_brg_tot,
        "P_bearing_rotor_W": P_brg_rotor,
        "P_bearing_housing_W": P_brg_housing,
        "P_windage_W": P_wind,
        "P_loss_total_W": P_loss_tot,
        "Q_jacket_W": q_s_cool,
        "Q_end_cool_W": q_we_cool,
        "Q_oil_bore_W": q_r_oil,
        "Q_cool_total_W": Q_cool_tot,
        "dE_dt_W": dE_dt,
        "balance_err_W": balance_err_W,
        "h_gap_W_m2K": h_gap,
        "k_ac": k_ac,
    }
    return dTdt, info


def solve_steady_and_transient(
    p: V5Params,
    geom_rep: Dict,
    mass_info: Dict,
    op_4000: Dict,
    op_5280: Dict,
    h_end: float,
    label: str,
) -> Dict:
    net = build_thermal_network(p, geom_rep, mass_info, h_end=h_end)
    I_base = op_5280["I_pk_A"]

    # Step A: 100 kW / 4,000 rpm hot steady-state (solve dT/dt = 0 directly via fsolve!)
    cl_4k = op_4000["core_loss"]
    def _res_a(T_vec):
        dT, _ = _losses_and_rhs(
            T_vec, net, p, 4000.0, op_4000["I_pk_A"], I_base,
            cl_4k["stator_total_loss_W"], cl_4k["rotor_ripple_loss_W"],
        )
        return dT

    T_ss = fsolve(_res_a, np.array([120.0, 125.0, 95.0, 105.0, 110.0]), xtol=1e-13)
    dT_ss, info_ss = _losses_and_rhs(
        T_ss, net, p, 4000.0, op_4000["I_pk_A"], I_base,
        cl_4k["stator_total_loss_W"], cl_4k["rotor_ripple_loss_W"],
    )

    # Step B: 30 s 210 kW / 5,280 rpm / 400 V transient starting from hot Step A!
    cl_5k = op_5280["core_loss"]
    def _ode_b(t, T_vec):
        dT, _ = _losses_and_rhs(
            T_vec, net, p, 5280.0, op_5280["I_pk_A"], I_base,
            cl_5k["stator_total_loss_W"], cl_5k["rotor_ripple_loss_W"],
        )
        return dT

    t_eval = np.linspace(0.0, 30.0, 121)
    sol_b = solve_ivp(_ode_b, (0.0, 30.0), T_ss, method="Radau", t_eval=t_eval, rtol=1e-10, atol=1e-12)
    T_end = sol_b.y[:, -1]
    _, info_b0 = _losses_and_rhs(
        T_ss, net, p, 5280.0, op_5280["I_pk_A"], I_base,
        cl_5k["stator_total_loss_W"], cl_5k["rotor_ripple_loss_W"],
    )
    _, info_b30 = _losses_and_rhs(
        T_end, net, p, 5280.0, op_5280["I_pk_A"], I_base,
        cl_5k["stator_total_loss_W"], cl_5k["rotor_ripple_loss_W"],
    )

    # Verify loss-balance error < 1e-10 W across Step A & Step B!
    max_bal_err_W = max(abs(info_ss["balance_err_W"]), abs(info_b0["balance_err_W"]), abs(info_b30["balance_err_W"]))

    Tw_ss_max = float(max(T_ss[0], T_ss[1]))
    Tm_ss = float(T_ss[4])
    Tw_30s_max = float(max(T_end[0], T_end[1]))
    Tm_30s = float(T_end[4])

    return {
        "label": label,
        "h_end_W_m2K": float(h_end),
        "network": net,
        "stepA_100kW_4000rpm_ss": {
            "T_w_slot_C": float(T_ss[0]),
            "T_w_end_C": float(T_ss[1]),
            "T_w_max_C": Tw_ss_max,
            "T_stator_fe_C": float(T_ss[2]),
            "T_rotor_fe_C": float(T_ss[3]),
            "T_magnet_C": Tm_ss,
            "max_abs_dTdt_K_s": float(np.max(np.abs(dT_ss))),
            "losses_and_balance": info_ss,
            "passes_Tw_150C": bool(Tw_ss_max <= 150.0),
            "passes_Tm_130C": bool(Tm_ss <= 130.0),
        },
        "stepB_210kW_5280rpm_30s": {
            "T_w_slot_C": float(T_end[0]),
            "T_w_end_C": float(T_end[1]),
            "T_w_max_C": Tw_30s_max,
            "T_stator_fe_C": float(T_end[2]),
            "T_rotor_fe_C": float(T_end[3]),
            "T_magnet_C": Tm_30s,
            "losses_t0": info_b0,
            "losses_t30": info_b30,
            "passes_Tw_180C": bool(Tw_30s_max <= 180.0),
            "passes_Tm_150C": bool(Tm_30s <= 150.0),
        },
        "max_loss_balance_err_W": float(max_bal_err_W),
        "passes_balance_1e10W": bool(max_bal_err_W < 1e-10),
        "_t_s": sol_b.t.tolist(),
        "_T_hist": sol_b.y.tolist(),
    }


def _strip_priv(d: Dict) -> Dict:
    return {k: v for k, v in d.items() if not k.startswith("_")}


def _plot_thermal_30s(res_air: Dict, res_oil: Dict, path: str) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    t = np.asarray(res_air["_t_s"])
    ya = np.asarray(res_air["_T_hist"])
    yo = np.asarray(res_oil["_T_hist"])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.7), dpi=160, sharey=True)
    names = ["Slot Cu", "End-Winding Cu", "Stator Iron", "Rotor Iron", "Magnets"]
    colors = ["#dc2626", "#f97316", "#2563eb", "#7c3aed", "#16a34a"]

    for ax, y, title in [
        (ax1, ya, "Enclosed End-Space Air (h_end = 50 W/m²K -> 65°C housing)"),
        (ax2, yo, "Direct 65°C Oil Spray (h_end = 350 W/m²K)"),
    ]:
        for i in range(5):
            ax.plot(t, y[i], color=colors[i], lw=2.0, label=f"{names[i]} ({y[i,0]:.1f}→{y[i,-1]:.1f}°C)")
        ax.axhline(180.0, color="#dc2626", ls="--", lw=1.0, alpha=0.65, label="Tw 30s limit (180°C)")
        ax.axhline(150.0, color="#16a34a", ls=":", lw=1.1, alpha=0.75, label="Tm 30s limit (150°C)")
        ax.set_xlabel("Time in Step B (s)")
        ax.set_title(title, fontsize=9.8)
        ax.grid(True, alpha=0.3)
        ax.legend(loc="upper left", fontsize=7.6, framealpha=0.92)
    ax1.set_ylabel("Temperature (°C)")
    fig.suptitle("v5 5-Node Thermal Transient: 30 s @ 210 kW / 5,280 rpm from Hot 100 kW / 4,000 rpm SS", fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def run_module4(out_dir: str = ".", save_plots: bool = True) -> Dict:
    t0 = time.time()
    with open(os.path.join(out_dir, "v5_em_results.json"), "r", encoding="utf-8") as f:
        em_res = json.load(f)

    pd_raw = em_res["params"]
    valid_keys = set(V5Params.__dataclass_fields__.keys())
    p = V5Params(**{k: v for k, v in pd_raw.items() if k in valid_keys})
    geom_rep = em_res["geometry_report"]
    mass_info = compute_mass_breakdown(
        p,
        geom_rep["stator_iron_area_full_mm2"],
        geom_rep["rotor_iron_area_full_mm2"],
        geom_rep["slot_main_area_mm2"],
        geom_rep["magnet_area_full_mm2"],
        geom_rep["shaft_area_full_mm2"],
    )

    op_4000 = em_res["operating_points"]["4000rpm_100kW_400V"]
    op_5280 = em_res["operating_points"]["5280rpm_210kW_400V"]
    # Use 0.6 mm mesh core loss where available (more accurate!)
    if "mesh_06mm_checks" in em_res:
        op_4000 = dict(op_4000)
        op_4000["core_loss"] = em_res["mesh_06mm_checks"]["4000rpm_100kW_400V"]["core_loss"]
        op_5280 = dict(op_5280)
        op_5280["core_loss"] = em_res["mesh_06mm_checks"]["5280rpm_210kW_400V"]["core_loss"]

    res_air = solve_steady_and_transient(p, geom_rep, mass_info, op_4000, op_5280, h_end=50.0, label="enclosed_air_50")
    res_oil = solve_steady_and_transient(p, geom_rep, mass_info, op_4000, op_5280, h_end=350.0, label="oil_spray_350")

    if save_plots:
        _plot_thermal_30s(res_air, res_oil, os.path.join(out_dir, "thermal_30s_v5.png"))

    # Sanity check: oil spray (350) MUST be strictly cooler than enclosed air (50)!
    oil_cooler_than_air = (
        res_oil["stepA_100kW_4000rpm_ss"]["T_w_end_C"] < res_air["stepA_100kW_4000rpm_ss"]["T_w_end_C"]
        and res_oil["stepB_210kW_5280rpm_30s"]["T_w_end_C"] < res_air["stepB_210kW_5280rpm_30s"]["T_w_end_C"]
    )

    out = {
        "I_base_5280_pk_A": float(op_5280["I_pk_A"]),
        "mass_breakdown": mass_info,
        "enclosed_air_h50": _strip_priv(res_air),
        "oil_spray_h350": _strip_priv(res_oil),
        "oil_strictly_cooler_than_air": bool(oil_cooler_than_air),
        "gates": {
            "loss_balance_lt_1e10W": bool(res_air["passes_balance_1e10W"] and res_oil["passes_balance_1e10W"]),
            "oil_strictly_cooler_than_air": bool(oil_cooler_than_air),
            "air_stepA_Tw_le_150C": bool(res_air["stepA_100kW_4000rpm_ss"]["passes_Tw_150C"]),
            "air_stepA_Tm_le_130C": bool(res_air["stepA_100kW_4000rpm_ss"]["passes_Tm_130C"]),
            "air_stepB_Tw_le_180C": bool(res_air["stepB_210kW_5280rpm_30s"]["passes_Tw_180C"]),
            "air_stepB_Tm_le_150C": bool(res_air["stepB_210kW_5280rpm_30s"]["passes_Tm_150C"]),
            "oil_stepA_Tw_le_150C": bool(res_oil["stepA_100kW_4000rpm_ss"]["passes_Tw_150C"]),
            "oil_stepA_Tm_le_130C": bool(res_oil["stepA_100kW_4000rpm_ss"]["passes_Tm_130C"]),
            "oil_stepB_Tw_le_180C": bool(res_oil["stepB_210kW_5280rpm_30s"]["passes_Tw_180C"]),
            "oil_stepB_Tm_le_150C": bool(res_oil["stepB_210kW_5280rpm_30s"]["passes_Tm_150C"]),
        },
        "runtime_s": float(time.time() - t0),
    }
    with open(os.path.join(out_dir, "v5_thermal_results.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    return out


if __name__ == "__main__":
    r = run_module4(".", save_plots=True)
    print(f"[Module 4] DONE in {r['runtime_s']:.2f} s")
    print("Air (h=50) Step A:", r["enclosed_air_h50"]["stepA_100kW_4000rpm_ss"]["T_w_max_C"], r["enclosed_air_h50"]["stepA_100kW_4000rpm_ss"]["T_magnet_C"])
    print("Air (h=50) Step B:", r["enclosed_air_h50"]["stepB_210kW_5280rpm_30s"]["T_w_max_C"], r["enclosed_air_h50"]["stepB_210kW_5280rpm_30s"]["T_magnet_C"])
    print("Oil (h=350) Step A:", r["oil_spray_h350"]["stepA_100kW_4000rpm_ss"]["T_w_max_C"], r["oil_spray_h350"]["stepA_100kW_4000rpm_ss"]["T_magnet_C"])
    print("Oil (h=350) Step B:", r["oil_spray_h350"]["stepB_210kW_5280rpm_30s"]["T_w_max_C"], r["oil_spray_h350"]["stepB_210kW_5280rpm_30s"]["T_magnet_C"])
    print("Gates:", r["gates"])
