"""
v5_spice.py — Module 5c: Synchronized LTspice/ngspice netlist (inverter_v5.cir)
+ LTspice batch execution (if installed) + Python 3-phase linear SVPWM & ASC
transient state-space cross-verification.
"""

from __future__ import annotations

import json
import math
import os
import re
import shutil
import struct
import subprocess
import time
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.integrate import solve_ivp

from v5_common import V5Params, compute_resistance


def _find_spice_binary() -> Tuple[Optional[str], Optional[str]]:
    lt_candidates = [
        r"C:\Program Files\ADI\LTspice\LTspice.exe",
        r"C:\Program Files\LTC\LTspiceXVII\XVIIx64.exe",
        os.path.expandvars(r"%LOCALAPPDATA%\Programs\ADI\LTspice\LTspice.exe"),
    ]
    for path in lt_candidates:
        if os.path.exists(path):
            return ("ltspice", path)
    for exe in ("ngspice_con.exe", "ngspice.exe", "ngspice"):
        found = shutil.which(exe)
        if found:
            return ("ngspice", found)
    return (None, None)


def _parse_ltspice_raw(raw_path: str) -> Dict[str, np.ndarray]:
    """Parse LTspice binary/ASCII .raw output file into numpy arrays."""
    with open(raw_path, "rb") as f:
        data = f.read()

    # LTspice writes UTF-16LE header on newer versions or ASCII/UTF-8
    is_utf16 = data[:2] == b"\xff\xfe" or (len(data) > 4 and data[1] == 0 and data[3] == 0)
    if is_utf16:
        marker = "Binary:\n".encode("utf-16-le")
        idx = data.find(marker)
        is_binary = idx != -1
        if not is_binary:
            marker = "Values:\n".encode("utf-16-le")
            idx = data.find(marker)
        header = data[:idx].decode("utf-16-le", errors="ignore")
        payload = data[idx + len(marker):]
    else:
        marker = b"Binary:\n"
        idx = data.find(marker)
        is_binary = idx != -1
        if not is_binary:
            marker = b"Values:\n"
            idx = data.find(marker)
        header = data[:idx].decode("ascii", errors="ignore")
        payload = data[idx + len(marker):]

    n_vars = 0
    n_pts = 0
    vars_list: List[str] = []
    in_vars = False
    for line in header.splitlines():
        ls = line.strip()
        if ls.startswith("No. Variables:"):
            n_vars = int(ls.split(":")[1].strip())
        elif ls.startswith("No. Points:"):
            n_pts = int(ls.split(":")[1].strip())
        elif ls.startswith("Variables:"):
            in_vars = True
        elif ls.startswith(("Binary:", "Values:")):
            in_vars = False
        elif in_vars and ls:
            parts = ls.split()
            if len(parts) >= 2:
                vars_list.append(parts[1])

    out: Dict[str, np.ndarray] = {}
    if is_binary:
        # First variable (time) is float64 (8 bytes), remaining are float32 (4 bytes)
        stride = 8 + 4 * (n_vars - 1)
        actual_pts = min(n_pts, len(payload) // stride)
        arr = np.zeros((actual_pts, n_vars), dtype=float)
        for k in range(actual_pts):
            off = k * stride
            arr[k, 0] = struct.unpack_from("<d", payload, off)[0]
            if n_vars > 1:
                arr[k, 1:] = struct.unpack_from(f"<{n_vars - 1}f", payload, off + 8)
        for j, name in enumerate(vars_list):
            out[name.lower()] = arr[:, j]
    else:
        text = payload.decode("utf-16-le" if is_utf16 else "ascii", errors="ignore")
        tokens = re.findall(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", text)
        # Skip leading point index integer per row
        vals = np.zeros((n_pts, n_vars), dtype=float)
        pos = 0
        for k in range(n_pts):
            pos += 1  # point index
            for j in range(n_vars):
                vals[k, j] = float(tokens[pos])
                pos += 1
        for j, name in enumerate(vars_list):
            out[name.lower()] = vals[:, j]
    return out


def generate_inverter_cir(
    p: V5Params,
    Rs_ohm: float,
    Ld_inc_H: float,
    Lq_inc_H: float,
    Ld_app_H: float,
    Lq_app_H: float,
    psi_pm_Wb: float,
    vd_5280: float,
    vq_5280: float,
    id_5280: float,
    iq_5280: float,
    cir_path: str,
    test_rpm: float = 15000.0,
    asc_time_s: float = 0.005,
    t_stop_s: float = 0.040,
    v_d_init: float = 0.0,
    v_q_init: float = 0.0,
    i_d_init: float = 0.0,
    i_q_init: float = 0.0,
) -> str:
    """Write a self-contained LTspice/ngspice dq-axis IPMSM + timed 3-phase ASC netlist."""
    omega_e = p.p * 2.0 * math.pi * test_rpm / 60.0
    # Use PWL step from pre-fault (v_d_init, v_q_init) to 0 V at t = asc_time_s (ideal 3-phase ASC)
    # Include exact series incremental inductances (Ld_inc, Lq_inc) and steady-state apparent
    # cross-coupling flux linkages (psi_pm + Ld_app * id, Lq_app * iq).
    # Note: initial condition IC matches exact pre-fault operating current!
    lines = [
        "* =====================================================================",
        "* inverter_v5.cir — Self-contained v5 210 kW / 380 Nm HREE-Free IPMSM",
        "* 400 V LFP Class Linear SVPWM Equivalent dq-Frame + Timed 3-Phase ASC",
        "* Synchronized directly to nonlinear 2D FEM (0.6 mm mesh, 150 C PM)",
        "* =====================================================================",
        f".param Rs={Rs_ohm:.8e}",
        f".param Ld_inc={max(Ld_inc_H, 1e-6):.8e}",
        f".param Lq_inc={max(Lq_inc_H, 1e-6):.8e}",
        f".param Ld_app={max(Ld_app_H, 1e-6):.8e}",
        f".param Lq_app={max(Lq_app_H, 1e-6):.8e}",
        f".param Psi_pm={psi_pm_Wb:.8e}",
        f".param PolePairs={p.p}",
        f".param rpm={test_rpm:.2f}",
        f".param we={{PolePairs*2*pi*rpm/60}}",
        f".param T_asc={asc_time_s:.6f}",
        f".param Vdc={p.V_dc_nom:.2f}",
        f".param Vph_lim={p.V_ph_pk_400:.4f}",
        "",
        "* Pre-fault inverter command (steps to 0 V at T_asc = 3-phase ASC)",
        f"Vd_cmd vd 0 PWL(0 {v_d_init:.4f} {asc_time_s - 1e-6:.6f} {v_d_init:.4f} {asc_time_s:.6f} 0)",
        f"Vq_cmd vq 0 PWL(0 {v_q_init:.4f} {asc_time_s - 1e-6:.6f} {v_q_init:.4f} {asc_time_s:.6f} 0)",
        "",
        "* d-axis electrical branch: vd = Rs*id + Ld_inc*did/dt - we*Lq_app*iq",
        "Rd vd nd {Rs}",
        f"Ld nd nbd {{Ld_inc}} IC={i_d_init:.4f}",
        "B_emfd nbd 0 V = -we * Lq_app * I(Lq)",
        "",
        "* q-axis electrical branch: vq = Rs*iq + Lq_inc*diq/dt + we*(Psi_pm + Ld_app*id)",
        "Rq vq nq {Rs}",
        f"Lq nq nbq {{Lq_inc}} IC={i_q_init:.4f}",
        "B_emfq nbq 0 V = we * (Psi_pm + Ld_app * I(Ld))",
        "",
        "* Instantaneous electromagnetic torque telemetry node (1 V = 1 Nm)",
        "B_torque trq 0 V = 1.5 * PolePairs * ((Psi_pm + Ld_app * I(Ld)) * I(Lq) - (Lq_app * I(Lq)) * I(Ld))",
        "R_trq trq 0 1Meg",
        "",
        "* Reference nominal 5,280 rpm parameters logged for traceability:",
        f"*   5280rpm_vd={vd_5280:.3f}V  vq={vq_5280:.3f}V  id={id_5280:.2f}A  iq={iq_5280:.2f}A",
        f".tran 1u {t_stop_s:.4f} 0 10u uic",
        ".end",
    ]
    text = "\n".join(lines) + "\n"
    with open(cir_path, "w", encoding="utf-8") as f:
        f.write(text)
    return text


def _python_asc_sim(
    p: V5Params,
    Rs: float,
    Ld_inc: float,
    Lq_inc: float,
    Ld_app: float,
    Lq_app: float,
    psi_pm: float,
    rpm: float,
    v_d_init: float,
    v_q_init: float,
    i_d_init: float,
    i_q_init: float,
    t_asc: float = 0.005,
    t_stop: float = 0.040,
) -> Dict:
    omega_e = p.p * 2.0 * math.pi * rpm / 60.0

    def _rhs(t: float, y: np.ndarray):
        id_v, iq_v = y
        vd = v_d_init if t < t_asc else 0.0
        vq = v_q_init if t < t_asc else 0.0
        did = (vd - Rs * id_v + omega_e * Lq_app * iq_v) / max(Ld_inc, 1e-6)
        diq = (vq - Rs * iq_v - omega_e * (psi_pm + Ld_app * id_v)) / max(Lq_inc, 1e-6)
        return [did, diq]

    t_eval = np.linspace(0.0, t_stop, 4001)
    sol = solve_ivp(_rhs, (0.0, t_stop), [i_d_init, i_q_init], method="Radau", t_eval=t_eval, rtol=1e-9, atol=1e-9)
    id_arr = sol.y[0]
    iq_arr = sol.y[1]
    ipk_arr = np.hypot(id_arr, iq_arr)
    # Analytical steady-state ASC root of the linear-apparent model
    A_ss = np.array([[Rs, -omega_e * Lq_app], [omega_e * Ld_app, Rs]], dtype=float)
    b_ss = np.array([0.0, -omega_e * psi_pm], dtype=float)
    id_ss, iq_ss = [float(x) for x in np.linalg.solve(A_ss, b_ss)]

    return {
        "rpm": float(rpm),
        "id_peak_neg_A": float(np.min(id_arr)),
        "iq_peak_abs_A": float(np.max(np.abs(iq_arr))),
        "I_pk_max_A": float(np.max(ipk_arr)),
        "id_ss_analytic_A": id_ss,
        "iq_ss_analytic_A": iq_ss,
        "id_final_A": float(id_arr[-1]),
        "iq_final_A": float(iq_arr[-1]),
        "transient_to_ss_ratio": float(abs(np.min(id_arr)) / max(abs(id_ss), 1.0)),
    }


def _python_svpwm_check(
    p: V5Params,
    Rs: float,
    Ld_inc: float,
    Lq_inc: float,
    Ld_app: float,
    Lq_app: float,
    psi_pm: float,
    rpm: float,
    v_d: float,
    v_q: float,
    f_sw_Hz: float = 10000.0,
) -> Dict:
    """Verify linear 3-phase SVPWM modulation index & peak-to-peak PWM current ripple @ 400 V bus."""
    V_pk = math.hypot(v_d, v_q)
    mi = V_pk / (p.V_dc_nom / math.sqrt(3.0))
    # Approximate phase peak-to-peak ripple under SVPWM at 10 kHz (worst-case ~ Vdc / (6 * L * f_sw))
    dI_d_pp = p.V_dc_nom / (6.0 * max(Ld_inc, 1e-6) * f_sw_Hz)
    dI_q_pp = p.V_dc_nom / (6.0 * max(Lq_inc, 1e-6) * f_sw_Hz)
    return {
        "rpm": float(rpm),
        "V_ph_pk_V": float(V_pk),
        "V_dc_nom_V": float(p.V_dc_nom),
        "svpwm_mod_index": float(mi),
        "linear_svpwm_ok": bool(mi <= 1.0),
        "f_sw_Hz": float(f_sw_Hz),
        "ripple_id_pp_A": float(dI_d_pp),
        "ripple_iq_pp_A": float(dI_q_pp),
    }


def run_module5_spice(out_dir: str = ".") -> Dict:
    t0 = time.time()
    with open(os.path.join(out_dir, "v5_em_results.json"), "r", encoding="utf-8") as f:
        em = json.load(f)

    vk = set(V5Params.__dataclass_fields__.keys())
    p = V5Params(**{k: v for k, v in em["params"].items() if k in vk})
    slot_area_mm2 = em["geometry_report"]["slot_main_area_mm2"]

    op_5280 = em["operating_points"]["5280rpm_210kW_400V"]
    op_15k = em["operating_points"]["15000rpm_max_400V"]
    dq_5280 = em["dq_parameters_150C"]["at_5280rpm_210kW"]
    dq_oc = em["dq_parameters_150C"]["open_circuit"]

    Rs_5280 = op_5280["voltage"]["R_s_ohm"]
    Ld_inc = dq_5280["Ld_inc_H"]
    Lq_inc = dq_5280["Lq_inc_H"]
    Ld_app = dq_5280["Ld_app_H"]
    Lq_app = dq_5280["Lq_app_H"]
    psi_pm = dq_oc["psi_pm_oc_Wb"]

    spice_kind, spice_bin = _find_spice_binary()
    cases = [
        ("5280rpm", 5280.0, op_5280["voltage"]["v_d_V"], op_5280["voltage"]["v_q_V"], op_5280["id_A"], op_5280["iq_A"], 0.045),
        ("15000rpm", 15000.0, op_15k["voltage"]["v_d_V"], op_15k["voltage"]["v_q_V"], op_15k["id_A"], op_15k["iq_A"], 0.030),
        ("18000rpm", 18000.0, 0.0, 0.0, -psi_pm / max(Ld_app, 1e-6), 0.0, 0.025),
    ]

    # Always write primary inverter_v5.cir synced to 15,000 rpm ASC worst-case!
    primary_cir = os.path.join(out_dir, "inverter_v5.cir")
    generate_inverter_cir(
        p, Rs_5280, Ld_inc, Lq_inc, Ld_app, Lq_app, psi_pm,
        op_5280["voltage"]["v_d_V"], op_5280["voltage"]["v_q_V"],
        op_5280["id_A"], op_5280["iq_A"],
        primary_cir,
        test_rpm=15000.0, asc_time_s=0.005, t_stop_s=0.030,
        v_d_init=op_15k["voltage"]["v_d_V"], v_q_init=op_15k["voltage"]["v_q_V"],
        i_d_init=op_15k["id_A"], i_q_init=op_15k["iq_A"],
    )

    spice_results = {}
    py_results = {}
    for label, rpm, vd, vq, ida, iqa, tstop in cases:
        f_e = p.p * rpm / 60.0
        Rs_spd = compute_resistance(p, slot_area_mm2, T_w_C=150.0, freq_Hz=f_e)["R_ac_ohm"]
        py_res = _python_asc_sim(p, Rs_spd, Ld_inc, Lq_inc, Ld_app, Lq_app, psi_pm, rpm, vd, vq, ida, iqa, t_asc=0.005, t_stop=tstop)
        py_results[label] = py_res

        cir_case = os.path.join(out_dir, f"_tmp_inv_{label}.cir")
        generate_inverter_cir(
            p, Rs_spd, Ld_inc, Lq_inc, Ld_app, Lq_app, psi_pm,
            op_5280["voltage"]["v_d_V"], op_5280["voltage"]["v_q_V"],
            op_5280["id_A"], op_5280["iq_A"],
            cir_case,
            test_rpm=rpm, asc_time_s=0.005, t_stop_s=tstop,
            v_d_init=vd, v_q_init=vq, i_d_init=ida, i_q_init=iqa,
        )
        if spice_kind == "ltspice" and spice_bin is not None:
            proc = subprocess.run([spice_bin, "-b", cir_case], cwd=out_dir, capture_output=True, text=True, timeout=60)
            raw_path = os.path.splitext(cir_case)[0] + ".raw"
            if proc.returncode == 0 and os.path.exists(raw_path):
                raw = _parse_ltspice_raw(raw_path)
                id_k = next((k for k in raw if "i(ld)" in k), None)
                iq_k = next((k for k in raw if "i(lq)" in k), None)
                if id_k and iq_k:
                    id_w = raw[id_k]
                    iq_w = raw[iq_k]
                    spice_results[label] = {
                        "solver": "LTspice",
                        "status": "SOLVED",
                        "n_pts": int(len(id_w)),
                        "id_peak_neg_A": float(np.min(id_w)),
                        "iq_peak_abs_A": float(np.max(np.abs(iq_w))),
                        "id_final_A": float(id_w[-1]),
                        "iq_final_A": float(iq_w[-1]),
                        "diff_vs_python_id_pk_pct": float(100.0 * abs(np.min(id_w) - py_res["id_peak_neg_A"]) / max(abs(py_res["id_peak_neg_A"]), 1.0)),
                    }
                else:
                    spice_results[label] = {"solver": "LTspice", "status": f"RAW_PARSE_KEYS_MISSING: {list(raw.keys())}"}
            else:
                spice_results[label] = {"solver": "LTspice", "status": f"FAILED rc={proc.returncode}"}
            # Cleanup temp files except primary inverter_v5.cir
            for ext in (".cir", ".raw", ".log", ".op.raw"):
                fp = os.path.splitext(cir_case)[0] + ext
                if os.path.exists(fp):
                    os.remove(fp)
        else:
            spice_results[label] = {"solver": spice_kind or "NONE", "status": "NOT RUN"}
            if os.path.exists(cir_case):
                os.remove(cir_case)

    svpwm_5280 = _python_svpwm_check(p, Rs_5280, Ld_inc, Lq_inc, Ld_app, Lq_app, psi_pm, 5280.0, op_5280["voltage"]["v_d_V"], op_5280["voltage"]["v_q_V"])

    out = {
        "primary_cir_file": primary_cir,
        "spice_tool_detected": spice_kind,
        "spice_binary": spice_bin,
        "synced_dq_params_150C": {
            "Rs_5280_ohm": float(Rs_5280),
            "Ld_inc_uH": float(Ld_inc * 1e6),
            "Lq_inc_uH": float(Lq_inc * 1e6),
            "Ld_app_uH": float(Ld_app * 1e6),
            "Lq_app_uH": float(Lq_app * 1e6),
            "psi_pm_mWb": float(psi_pm * 1e3),
        },
        "ltspice_runs": spice_results,
        "python_state_space_runs": py_results,
        "svpwm_5280rpm_check": svpwm_5280,
        "runtime_s": float(time.time() - t0),
    }
    with open(os.path.join(out_dir, "v5_spice_results.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    return out


if __name__ == "__main__":
    r = run_module5_spice(".")
    print(json.dumps(r, indent=2))
