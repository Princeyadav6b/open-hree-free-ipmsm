"""
tests/test_repo_integrity.py — Automated integrity, path-isolation, link,
and frozen v5.2 / v5.2.1 baseline regression checks.

Runs cleanly with lightweight dependencies only: pytest, numpy, scipy, shapely.
"""

from __future__ import annotations

import csv
import importlib
import json
import math
import os
import py_compile
import re
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
PY_DIR = REPO_ROOT / "simulation" / "python_fem"
PARETO_DIR = REPO_ROOT / "pareto_study_v5p3"
RESULTS_DIR = REPO_ROOT / "docs" / "results_json"

FORBIDDEN_PATH_RE = re.compile(r"v5_pmsm_india|e:[/\\]", re.IGNORECASE)


def _load_json(path: Path) -> dict:
    assert path.is_file(), f"Missing JSON file: {path}"
    with path.open(encoding="utf-8") as f:
        return json.load(f)


def test_python_modules_compile_and_have_no_hardcoded_local_paths() -> None:
    fea3d_dir = REPO_ROOT / "simulation" / "fea_3d"
    py_files = sorted(list(PY_DIR.glob("*.py")) + list(PARETO_DIR.glob("*.py")) + list(fea3d_dir.glob("*.py")))
    assert len(py_files) == 16, f"Expected 16 python modules, found {len(py_files)}"
    for fp in py_files:
        py_compile.compile(str(fp), doraise=True)
        txt = fp.read_text(encoding="utf-8")
        assert not FORBIDDEN_PATH_RE.search(txt), f"Hardcoded local path found in {fp.relative_to(REPO_ROOT)}"


def test_python_modules_import_cleanly_inside_repo() -> None:
    saved = list(sys.path)
    try:
        sys.path = [str(PY_DIR), str(PARETO_DIR)] + [
            p for p in sys.path if "v5_pmsm_india" not in p.lower() or ".venv" in p.lower()
        ]
        mods = [
            "v5_common", "v5_geometry", "v5_em_solver", "v5_demag",
            "v5_structural", "v5_thermal", "v5_spice", "femm_v5",
            "v5p2_config", "run_v5p2_pipeline", "v5p3_screen",
        ]
        for name in mods:
            m = importlib.import_module(name)
            assert m.__file__ is not None
            assert str(REPO_ROOT).lower() in str(Path(m.__file__).resolve()).lower(), (
                f"Module {name} resolved outside repo: {m.__file__}"
            )
    finally:
        sys.path = saved


def test_all_audit_jsons_exist_and_parse() -> None:
    required = [
        RESULTS_DIR / "v5p2_final_audit_matrix.json",
        RESULTS_DIR / "v5p2_em_results.json",
        RESULTS_DIR / "v5p2_demag_results.json",
        RESULTS_DIR / "v5p2_structural_results.json",
        RESULTS_DIR / "v5p2_thermal_results.json",
        REPO_ROOT / "cad" / "v5p2_cad_report.json",
        REPO_ROOT / "simulation" / "femm42" / "femm_v5p2_results.json",
        REPO_ROOT / "simulation" / "ltspice" / "v5p2_spice_results.json",
        PARETO_DIR / "v5p3_rib_swap_screen.json",
    ]
    for fp in required:
        data = _load_json(fp)
        assert isinstance(data, dict) and len(data) > 0, f"Empty JSON: {fp}"


def test_frozen_v5p2_performance_and_safety_assertions() -> None:
    em = _load_json(RESULTS_DIR / "v5p2_em_results.json")
    dm = _load_json(RESULTS_DIR / "v5p2_demag_results.json")
    st = _load_json(RESULTS_DIR / "v5p2_structural_results.json")
    th = _load_json(RESULTS_DIR / "v5p2_thermal_results.json")
    cad = _load_json(REPO_ROOT / "cad" / "v5p2_cad_report.json")
    femm = _load_json(REPO_ROOT / "simulation" / "femm42" / "femm_v5p2_results.json")
    sp = _load_json(REPO_ROOT / "simulation" / "ltspice" / "v5p2_spice_results.json")
    p53 = _load_json(PARETO_DIR / "v5p3_rib_swap_screen.json")

    # EM: skewed 6-step torque, ripple, current density, stator saturation
    sw5 = em["sweep_6step_5280rpm"]
    sw4 = em["sweep_6step_4000rpm"]
    op5 = em["operating_points"]["5280rpm_210kW_400V"]
    m06 = em["mesh_06mm_checks"]["5280rpm_210kW_400V"]
    assert sw5["avg_T_vw_Nm"] >= 380.0
    assert sw5["ripple_skewed_pk2pk_pct"] <= 3.0
    assert sw5["max_reconciliation_diff_pct"] <= 2.0
    assert sw4["avg_T_vw_Nm"] >= 238.73
    assert op5["J_pk_A_mm2"] <= 15.0
    assert m06["B_tooth"]["mean"] <= 1.80
    assert m06["B_yoke"]["mean"] <= 1.65

    # Active mass
    assert th["mass_breakdown"]["total_active_mass_kg"] <= 65.0

    # Certified 14,040 rpm overspeed envelope (bonded & split >= 2.0 on 550 MPa steel)
    gb = p53["gearbox_10p5_v5p2_verification"]
    assert gb["motor_overspeed_rpm"] == pytest.approx(14040.0)
    assert gb["v5p2_sf_550_bonded"] >= 2.0
    assert gb["v5p2_sf_550_split"] >= 2.0

    # Keep 18,000 rpm Pareto wall honest & visible (not silently altered)
    assert st["rpm_18000_06mm_bonded"]["vm_q_max_MPa"] > 275.0
    assert st["rpm_18000_06mm_bonded"]["sf_hs_550_q_max"] == pytest.approx(550.0 / st["rpm_18000_06mm_bonded"]["vm_q_max_MPa"], rel=1e-4)

    # Demagnetization 150 C (0.6 mm mesh)
    assert all(dm["gates"].values())

    # Thermal ODE gates
    assert all(th["gates"].values())

    # CAD volume closure
    assert cad["max_volume_closure_err_mm3"] < 1.0
    assert cad["passes_1mm3_closure_gate"] is True

    # Independent FEMM 4.2 torque & OC flux agreement within 2%
    sk_t = m06["T_vw_Nm"]
    femm_t = femm["load_5280rpm"]["T_scaled_Nm"]
    assert abs(femm_t - sk_t) / sk_t * 100.0 <= 2.0
    sk_psi = em["d_axis_alignment"]["psi_pm_d_Wb"]
    femm_psi = femm["open_circuit_150C"]["psi_d_scaled_Wb"]
    assert abs(femm_psi - sk_psi) / sk_psi * 100.0 <= 2.0

    # Independent LTspice cross-check < 0.5%
    for spd in ("5280rpm", "15000rpm", "18000rpm"):
        assert sp["ltspice_runs"][spd]["status"] == "SOLVED"
        assert sp["ltspice_runs"][spd]["diff_vs_python_id_pk_pct"] < 0.5

    # UCG back-EMF at 14,040 rpm > 400 V bus (confirming mandatory ASC note)
    we_14k = em["params"]["p"] * 2.0 * math.pi * 14040.0 / 60.0
    e_ll_pk_14k = math.sqrt(3.0) * we_14k * sk_psi
    assert e_ll_pk_14k > 400.0


def test_structured_bom_matches_active_mass() -> None:
    th = _load_json(RESULTS_DIR / "v5p2_thermal_results.json")
    bom_json = _load_json(REPO_ROOT / "bom" / "bom_v5p2.json")
    bom_csv = REPO_ROOT / "bom" / "bom_v5p2.csv"
    assert bom_csv.is_file()

    sum_json = sum(float(it["mass_kg_active"]) for it in bom_json["items"])
    assert sum_json == pytest.approx(th["mass_breakdown"]["total_active_mass_kg"], abs=0.005)
    # Exact L1 & L2 magnet sub-masses from chamfered cross-section areas
    em = _load_json(RESULTS_DIR / "v5p2_em_results.json")
    p = em["params"]; ch = p["mag_chamfer"]
    m_l1 = 32 * (p["w_sub1"] * p["t_m1"] - 2 * ch * ch) * 1e-6 * p["L_stack"] * 1e-3 * p["rho_mag"]
    m_l2 = 16 * (p["w_m2"] * p["t_m2"] - 2 * ch * ch) * 1e-6 * p["L_stack"] * 1e-3 * p["rho_mag"]
    assert bom_json["items"][2]["mass_kg_active"] == pytest.approx(m_l1, abs=0.002)
    assert bom_json["items"][3]["mass_kg_active"] == pytest.approx(m_l2, abs=0.002)
    for it in bom_json["items"]:
        assert it["supplier"] == "TBD_QUOTE"
        assert it["unit_cost_inr"] == "TBD_QUOTE"

    with bom_csv.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    sum_csv = sum(float(r["mass_kg_active"]) for r in rows)
    assert sum_csv == pytest.approx(sum_json, abs=1e-4)
    assert len(rows) == len(bom_json["items"])


def test_markdown_local_links_and_images_exist() -> None:
    md_files = [
        REPO_ROOT / "README.md",
        REPO_ROOT / "BOM_AND_MANUFACTURING.md",
        REPO_ROOT / "CONTRIBUTING.md",
        REPO_ROOT / "docs" / "V5P2_FINAL_AUDIT.md",
        REPO_ROOT / "docs" / "SAFETY_AND_FMEA.md",
        REPO_ROOT / "docs" / "TOLERANCE_STACKUP_V6P0.md",
        REPO_ROOT / "docs" / "CONTROL_AND_INVERTER_V6P1.md",
        REPO_ROOT / "docs" / "MULTIPHYSICS_3D_V6P2.md",
        REPO_ROOT / "docs" / "ASSEMBLY_AND_TEST_MANUAL_V6P3.md",
        REPO_ROOT / "docs" / "BENCHMARK_COMPARISON.md",
        PARETO_DIR / "V5P3_PARETO_NOTE.md",
    ]
    link_re = re.compile(r'src="([^"]+)"|\]\(([^)#]+)\)')
    missing: list[str] = []
    for md in md_files:
        assert md.is_file(), f"Missing markdown file: {md}"
        txt = md.read_text(encoding="utf-8")
        assert not FORBIDDEN_PATH_RE.search(txt), f"Hardcoded local path in {md.relative_to(REPO_ROOT)}"
        for a, b in link_re.findall(txt):
            target = a or b
            if target.startswith(("http://", "https://", "mailto:", "#")):
                continue
            resolved = (md.parent / target).resolve()
            if not resolved.exists():
                missing.append(f"{md.relative_to(REPO_ROOT)} -> {target}")
    assert not missing, f"Broken local links/images: {missing}"


def test_v6p0_packaging_cad_dxfs_and_complete_bom() -> None:
    rep = _load_json(REPO_ROOT / "cad" / "v6p0_cad_report.json")
    assert rep["interference_audit"]["passes_zero_interference"] is True
    assert rep["interference_audit"]["max_intersection_volume_mm3"] == pytest.approx(0.0, abs=1e-3)
    assert rep["interference_audit"]["interference_hits"] == []

    # Packaging export sizes within GitHub limits
    assert (REPO_ROOT / rep["exports"]["packaging_step"]).is_file()
    assert rep["exports"]["packaging_step_MB"] < 35.0
    assert (REPO_ROOT / rep["exports"]["cutaway_stl"]).is_file()
    assert rep["exports"]["cutaway_stl_MB"] < 15.0

    # Bearings n*dm & spline torsional SF
    eng = rep["engineering_checks"]
    assert eng["bearing_de"]["passes_ndm_limit"] is True
    assert eng["bearing_nde"]["passes_ndm_limit"] is True
    assert eng["spline_en24"]["sf_yield"] >= 3.0
    assert eng["hollow_shaft_active_torsion"]["sf_yield"] >= 3.0

    # Mass & power density consistency
    ms = rep["mass_summary"]
    assert 70.0 < ms["total_packaged_dry_mass_kg"] < 110.0
    assert ms["gravimetric_power_density_kW_per_kg"] > 2.0

    # Both wire-EDM DXF drawings exist & are non-empty
    for rel in (
        "cad/drawings/v5p2_stator_lamination_48slot.dxf",
        "cad/drawings/v5p2_rotor_lamination_8pole_doubleV.dxf",
        "cad/drawings/v6p0_assembly_section.png",
    ):
        fp = REPO_ROOT / rel
        assert fp.is_file() and fp.stat().st_size > 10_000, f"Missing or tiny drawing: {fp}"

    # Complete v6.0 BOM consistency (zero invented prices!)
    bom_j = _load_json(REPO_ROOT / "bom" / "bom_v6p0_complete.json")
    bom_c = REPO_ROOT / "bom" / "bom_v6p0_complete.csv"
    assert bom_c.is_file()
    s_json = sum(float(it["mass_kg"]) for it in bom_j["items"])
    assert s_json == pytest.approx(ms["total_packaged_dry_mass_kg"], abs=0.01)
    for it in bom_j["items"]:
        assert it["supplier"] == "TBD_QUOTE"
        assert it["unit_cost_inr"] == "TBD_QUOTE"
    with bom_c.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == len(bom_j["items"])
    assert sum(float(r["mass_kg"]) for r in rows) == pytest.approx(s_json, abs=1e-4)


def test_v6p1_control_luts_efficiency_foc_and_inverter_configs() -> None:
    ctrl = REPO_ROOT / "control"
    lut = _load_json(ctrl / "luts" / "v6p1_dq_maps.json")
    mw = _load_json(ctrl / "mtpa_fw_results.json")
    foc = _load_json(ctrl / "foc_sim_results.json")
    vesc = _load_json(ctrl / "inverter_configs" / "vesc_v5p2_params.json")
    oi = _load_json(ctrl / "inverter_configs" / "openinverter_v5p2_params.json")

    # 1. LUT JSON & CSV shape, finite values & peak torque match vs frozen v5.2
    nid, niq = lut["grid_shape"]
    assert nid >= 7 and niq >= 7
    ver = lut["verification_vs_frozen_v5p2"]
    assert abs(ver["torque_residual_pct"]) < 1.0
    csv_p = ctrl / "luts" / "v6p1_dq_maps.csv"
    with csv_p.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == nid * niq
    exp_cols = {"id_a", "iq_a", "psi_d_wb", "psi_q_wb", "ld_uh", "lq_uh", "torque_nm", "p_cu_w", "p_core_w"}
    assert set(rows[0].keys()) == exp_cols
    for r in rows:
        assert all(math.isfinite(float(r[k])) for k in exp_cols)

    # 2. Efficiency map, 14,040 rpm power & ASC demag-safe verification (incl. -838 A!)
    assert 85.0 <= mw["peak_efficiency"]["eta_pct"] <= 99.5
    assert mw["peak_14040rpm_m95"]["P_max_kW"] > 100.0
    asc = mw["asc_fault_audit"]
    assert asc["demag_safe_ss_150C"] is True
    assert asc["demag_safe_ltspice_peak_150C"] is True
    assert asc["ltspice_peak_150C_demag_pct_vs_knee90"] < 0.5

    # 3. FOC closed-loop step, FW ramp & ASC sanity
    ta = foc["test_a_step_5280rpm_381Nm"]
    assert ta["passes_ss_error_lt_2pct"] is True
    assert ta["ss_error_pct"] < 2.0
    assert 0.2 <= ta["settling_time_2pct_ms"] <= 10.0
    tb = foc["test_b_fw_ramp_4k_to_14k_100kW"]
    assert tb["within_inscribed_circle"] is True
    tc = foc["test_c_asc_14040rpm"]
    assert -1200.0 < tc["id_peak_neg_A"] < -400.0

    # 4. Inverter configs match LUTs & carry mandatory bench safety note
    assert vesc["motor_pole_pairs"] == lut["pole_pairs"]
    assert oi["polepairs"] == lut["pole_pairs"]
    assert vesc["foc_motor_flux_linkage"] == pytest.approx(lut["psi_pm_150C_Wb"], abs=1e-4)
    assert oi["flux_linkage_mWb_150C"] == pytest.approx(lut["psi_pm_150C_Wb"] * 1e3, abs=0.1)
    assert "auto-detection" in vesc["safety_warning"].lower()
    assert "auto-detection" in oi["safety_warning"].lower()

    # 5. Plots exist & are non-empty
    for rel in (
        "control/plots/v6p1_efficiency_map.png",
        "control/plots/v6p1_mtpa_fw_trajectories.png",
        "control/plots/v6p1_foc_step_response.png",
    ):
        fp = REPO_ROOT / rel
        assert fp.is_file() and fp.stat().st_size > 20_000, f"Missing/tiny plot: {fp}"


def test_v6p2_multiphysics_and_honest_gates() -> None:
    mp = _load_json(RESULTS_DIR / "v6p2_multiphysics_results.json")
    assert mp["release"] == "v6.2"
    assert mp["external_solvers"]["ccx"] == "NOT INSTALLED"
    assert mp["external_solvers"]["elmer"] == "NOT INSTALLED"

    # 3D skewed rotor FEA transparency & bulk interior check
    s3 = mp["structural_3d_skew"]
    assert s3["n_tets"] > 50_000
    assert s3["solver_rel_residual"] < 1e-6
    assert s3["vm_bulk_excl_interface_max_MPa"] < 275.0
    assert s3["n_tets_gt_275MPa_within_2p5mm_of_interface"] == s3["n_tets_gt_275MPa"]

    # Shrink-fit biaxial resolution: H6/u6 honest flag + H6/r6+key passes SF >= 2.0
    sf = mp["shrink_fit_resolution"]
    u6 = [r for r in sf["fits_evaluated"] if r["fit"].startswith("H6/u6")][0]
    r6 = [r for r in sf["fits_evaluated"] if r["fit"].startswith("H6/r6 + key")][0]
    assert u6["passes_pure_shrink_SF_2p5_tq_and_2p0_hub"] is False
    assert r6["passes_with_key_backup_cold_hub_SF2p0"] is True
    assert r6["SF_cold14_hub"] >= 2.0

    # Rotordynamics: keep v6.0 shaft N_cr1 finding honest & verify v6.3 upgrade path >= 18,252 rpm
    rot = mp["rotordynamics"]
    assert rot["N_cr1_bw_1X_crossing_rpm"] < 18_252.0
    assert rot["passes_1p3x_14040_nominal"] is False
    assert any(u["passes_1p3x_14040"] and u["mode1_bw_rpm_at_18252"] >= 18_252.0 for u in rot["v6p3_shaft_upgrade_study"])

    # 3D EM end-winding & axial fringing
    ew = mp["end_winding_3d"]
    fr = mp["magnetostatic_3d_skew_fringe"]
    assert 1.0 <= ew["L_ew_neumann_dq_uH"] <= 15.0
    assert fr["solver_rel_residual"] < 1e-9

    # Cooling hydraulics, 3D stator steady thermal FEA & 1,800 s WLTP
    hyd = mp["cooling_hydraulics"]
    assert hyd["passes_dP_lt_50kPa"] is True
    assert hyd["nominal_design_point"]["dP_kPa"] < 50.0
    hs = [r["h_jacket_W_m2K"] for r in hyd["layout_4par_2ser"]]
    assert all(hs[i] < hs[i + 1] for i in range(len(hs) - 1)), f"Non-monotonic h_jacket: {hs}"

    t3 = mp["thermal_3d_stator"]
    assert t3["passes_cu_hotspot_lt_180C_air"] is True
    assert max(t3["enclosed_air_h50"]["T_cu_slot_max_C"], t3["enclosed_air_h50"]["T_cu_end_max_C"]) < 180.0

    wl = mp["wltp_1800s_thermal"]
    assert wl["passes_magnet_lt_150C"] is True
    assert wl["passes_winding_lt_180C"] is True
    assert 85.0 <= wl["cycle_motor_only_efficiency_pct"] <= 99.5

    # Monte Carlo N=2,000 LHS with non-zero Br sensitivity (regression guard!)
    mc = mp["monte_carlo_sensitivity"]
    assert mc["N_samples"] == 2000
    assert mc["fem_sensitivities"]["dT_dBr_rel"] > 0.2
    assert mc["fem_sensitivities"]["dpsi_dBr_rel"] > 0.5
    assert mc["statistics"]["prob_sf_ge_2p0_pct"] == pytest.approx(100.0)

    # All 3 v6.2 plots exist & are non-empty
    for rel in (
        "docs/plots/v6p2_campbell_rotordynamics.png",
        "docs/plots/v6p2_wltp_thermal_profile.png",
        "docs/plots/v6p2_monte_carlo_sensitivity.png",
    ):
        fp = REPO_ROOT / rel
        assert fp.is_file() and fp.stat().st_size > 20_000, f"Missing/tiny plot: {fp}"


def test_v6p3_fm09_closure_and_phase6_deliverables() -> None:
    cl = _load_json(RESULTS_DIR / "v6p3_closure_results.json")
    cad = _load_json(REPO_ROOT / "cad" / "v6p3_cad_report.json")

    # FM-09 closure: zero bore mismatch, rotordynamics >= 18,252 rpm, pins SF >= 2.0/2.5
    assert cl["fm09_closure_status"] == "CLOSED (PASS)"
    assert cl["bore_mismatch_mm"] == 0.0
    assert cl["pinhole_min_ligament_to_cavity_mm"] >= 4.0
    assert cl["rotordynamics_v6p3"]["passes_1p3x_14040_nominal"] is True
    assert cl["rotordynamics_v6p3"]["N_cr1_bw_1X_crossing_rpm"] >= 18_252.0
    assert cl["hub_torque_lock_fea"]["rejected_keyway"]["passes_sf_ge_2p0"] is False
    assert cl["hub_torque_lock_fea"]["selected_pins"]["passes_sf_ge_2p0"] is True
    assert cl["hub_torque_lock_fea"]["selected_pins"]["sf_550MPa"] >= 2.0

    # CAD interference & mass audit
    assert cad["interference_audit"]["passes_zero_interference"] is True
    assert cad["interference_audit"]["max_intersection_volume_mm3"] == pytest.approx(0.0, abs=1e-3)
    assert cad["interference_audit"]["pairs_checked"] >= 60
    assert cad["engineering_checks"]["torque_lock_pins"]["passes_sf_ge_2p5"] is True
    assert cad["engineering_checks"]["bearing_de"]["passes_ndm_limit"] is True
    assert cad["engineering_checks"]["bearing_nde"]["passes_ndm_limit"] is True
    assert 70.0 < cad["mass_summary"]["total_packaged_dry_mass_kg"] < 95.0

    # Exports, v6.3 DXF, plots & Phase 6 docs exist
    for rel in (
        "cad/v6p3_mechanical_packaging.step",
        "cad/v6p0_motor_cutaway.stl",
        "cad/drawings/v6p3_rotor_lamination_8pole_doubleV.dxf",
        "cad/drawings/v6p3_assembly_section.png",
        "docs/plots/v6p3_campbell_rotordynamics.png",
        "docs/ASSEMBLY_AND_TEST_MANUAL_V6P3.md",
        "docs/BENCHMARK_COMPARISON.md",
    ):
        fp = REPO_ROOT / rel
        assert fp.is_file() and fp.stat().st_size > 2_000, f"Missing/tiny v6.3 file: {fp}"

    # Sourcing template CSV: zero fabricated quotes!
    sc = REPO_ROOT / "bom" / "sourcing_and_costing_template_india.csv"
    assert sc.is_file()
    with sc.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) >= 20
    for r in rows:
        assert r["unit_cost_proto_inr"] == "TBD_QUOTE"
        assert r["unit_cost_100u_inr"] == "TBD_QUOTE"
        assert r["supplier_name"] == "TBD"

    # Stray duplicate root LICENSE removed; dual licenses kept
    assert not (REPO_ROOT / "LICENSE").exists()
    assert (REPO_ROOT / "LICENSE-CODE").is_file()
    assert (REPO_ROOT / "LICENSE-HARDWARE").is_file()




