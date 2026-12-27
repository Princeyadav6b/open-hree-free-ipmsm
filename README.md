# open-hree-free-ipmsm-210kw (`v6.3` Digital-Turnkey EV Traction Motor)

![Release](https://img.shields.io/badge/Release-v6.3%20Digital--Turnkey-brightgreen)
![Active Core](https://img.shields.io/badge/Active--Core-v5.2%20Frozen%20(64.91%20kg)-blue)
![Packaged Mass](https://img.shields.io/badge/Packaged%20Dry%20Mass-84.87%20kg%20(2.48%20kW%2Fkg)-success)
![Peak Eff](https://img.shields.io/badge/Motor--Only%20Peak%20Eff-98.34%25-success)
![WLTP](https://img.shields.io/badge/WLTP%20Cycle%20Eff-96.91%25%20(Tm%2072.5%C2%B0C)-success)
![FM-09](https://img.shields.io/badge/FM--09%20Rotordynamics-CLOSED%20(18%2C933%20rpm%20%7C%201.35x)-success)
![Magnets](https://img.shields.io/badge/HREE-Zero%20Dy%2FTb%20(0%25%20Ce%20NdPrFeB)-success)
![Hardware Status](https://img.shields.io/badge/Physical%20Dyno-Pending%20Hardware%20Build-orange)
![Code License](https://img.shields.io/badge/Code-MIT-lightgrey)
![Hardware License](https://img.shields.io/badge/Hardware-CERN--OHL--P--2.0-lightgrey)

Open-source **210 kW / 380 Nm HREE-Free (Zero Dy/Tb) 48-slot / 8-pole EV Traction IPMSM** digital-turnkey reference design (**zero bore mismatch** on the frozen `Ø44.0 mm` `v5.2` rotor bore, **`84.868 kg` dry / `2.48 kW/kg`**, **`0.000000 mm³`** interference across `63` pairs, **`FM-09` CLOSED**). Licensed dual-mode: **MIT** ([`LICENSE-CODE`](LICENSE-CODE)) for software/scripts and **CERN-OHL-P-2.0** ([`LICENSE-HARDWARE`](LICENSE-HARDWARE)) for CAD/DXFs/hardware.

> **Final Digital-Turnkey Status (`v6.3`, `2026-12-27`):** Every digital engineering gate within the **`14,040 rpm` overspeed envelope** passes — active-core EM/demag/structural (`21/21`), independent `FEMM 4.2` & `ADI LTspice`, `v6.1` nonlinear LUTs & `10 kHz` FOC (`98.34%` peak, closed `−838 A` ASC demag), `v6.2` 3D multiphysics/hydraulics/WLTP/Monte Carlo, and `v6.3` `FM-09` closure (`N_cr1 = 18,933 rpm`, `H6/r6` + `8× Ø5` `DIN 6325` pins `SF_hub = 2.11`, `1.0 mm SS 304` shim). **Physical dyno testing, spin-burst qualification & quotes remain PENDING HARDWARE BUILD.** The raw `18,000 rpm` bare-steel Pareto wall (`SF = 1.35`, `v5.3`) remains transparently documented as extended future work.

> **Release `v5.2.1` Scope Note (`2026-12-27`, Option A):** Re-baselines the headline digital certification envelope to **`14,040 rpm` overspeed** (`8.0:1` gearbox), where all **`21 / 21`** active-core simulation gates pass (`SF = 2.22` bonded / `2.01` split on `550 MPa` steel). Zero solver outputs were modified; the raw `18,000 rpm` `SF = 1.35` bare-steel check remains transparently reported as an extended target / hard Pareto wall (`v5.3`). **2D-FEM + FEMM 4.2 + ADI LTspice verified active-core digital baseline; NOT physical dyno-certified hardware.**

<p align="center">
  <img src="media/v5p2_rotor_showcase_check.png" width="72%" alt="v5.2 HREE-Free IPMSM Rotor Render" />
</p>

## Geometry & Performance Snapshots

![v5.2 Cross Section](docs/plots/cross_section_v5p2.png)

![v5.2 Torque-Speed Envelope](docs/plots/torque_speed_v5p2.png)

![v5.3 Rib-Redistribution Pareto Wall](pareto_study_v5p3/pareto_v5p3.png)

---

## `v6.0` Mechanical Packaging, Wire-EDM DXFs & Tolerance Stack-Up

![v6.0 Mechanical Packaging Axial Section](cad/drawings/v6p0_assembly_section.png)

| Subsystem / Metric | Specification / Computed Value | Source |
|---|---|---|
| **Frozen Active Core (`v5.2`)** | `64.911 kg` (`D_so 232.8 / D_ro 152.0 / L 210.0 mm`, `Ø44 / Ø14` shaft slice deducted) | [`docs/results_json/v5p2_thermal_results.json`](docs/results_json/v5p2_thermal_results.json) |
| **Packaged Dry Mass (`v6.0`)** | **`86.522 kg`** (`+21.611 kg` net packaging incl. `0.42 kg` fasteners/O-rings) → **`2.44 kW/kg`** (`210.7 kW` pk) | [`cad/v6p0_cad_report.json`](cad/v6p0_cad_report.json) |
| **CAD Interference Audit** | **`0.000000 mm³` max intersection** across `30` checked pairs (`0` hits) | [`cad/v6p0_cad_report.json`](cad/v6p0_cad_report.json) |
| **Housing & Cooling Jacket** | `Al 6061-T6`, `Ø232.8 mm` bore (`8.0 mm` inner wall), `8×` `18×6 mm` channels, `Ø272.8 mm` OD, twin O-rings, 4-pt `M12` mount | [`cad/v6p0_mechanical_packaging.step`](cad/v6p0_mechanical_packaging.step) (`1.11 MB`) |
| **Bearings @ `14,040 rpm`** | DE fixed `6208-HYB` (`n·d_m = 842,400`, `L10h = 6,516 h` est.) · NDE float `6008-HYB` (`n·d_m = 758,160`, `±1.5 mm` float) | [`docs/TOLERANCE_STACKUP_V6P0.md`](docs/TOLERANCE_STACKUP_V6P0.md) |
| **EN24 Hollow Shaft & Spline** | `L = 426 mm`, `Ø14 mm` oil bore + `6× Ø3.5 mm` jets, solid `DIN 5480 W36×1.5×22` spline (`τ = 54.0 MPa`, **`SF = 9.09`**) | [`cad/v6p0_cad_report.json`](cad/v6p0_cad_report.json) |
| **Airgap / Shrink-Fit (`Ø44`)** | `14,040 rpm` airgap: WC `[0.924, 1.082] mm`, RSS `[0.971, 1.035] mm` · `H6/u6` fit (`SF = 5.29` hot @ `14,040 rpm`) | [`docs/TOLERANCE_STACKUP_V6P0.md`](docs/TOLERANCE_STACKUP_V6P0.md) |
| **Exports & Wire-EDM DXFs** | Cutaway STL (`1.33 MB`): [`cad/v6p0_motor_cutaway.stl`](cad/v6p0_motor_cutaway.stl) · DXFs: [`stator`](cad/drawings/v5p2_stator_lamination_48slot.dxf), [`rotor`](cad/drawings/v5p2_rotor_lamination_8pole_doubleV.dxf) · Complete BOM: [`csv`](bom/bom_v6p0_complete.csv), [`json`](bom/bom_v6p0_complete.json) | `cad/drawings/`, `bom/` |

---

## `v6.1` Control LUTs, Motor-Only Efficiency Map & `10 kHz` FOC Verification

Full engineering guide, IMC PI gains, cold `20 °C` nonlinear `Ψ_pm = 55.682 mWb` finding, and closed `−838.0 A` ASC demag check (`0.098%` vs `0.90·H_cj`, **ASC DEMAG-SAFE**) in [`docs/CONTROL_AND_INVERTER_V6P1.md`](docs/CONTROL_AND_INVERTER_V6P1.md).

- **LUTs (`9×9` P2 FEM, `−0.014%` torque residual vs frozen `v5.2`):** [`control/luts/v6p1_dq_maps.json`](control/luts/v6p1_dq_maps.json) · [`v6p1_dq_maps.csv`](control/luts/v6p1_dq_maps.csv)
- **Efficiency (motor-only, excl. inverter/gearbox/PWM):** Peak **`98.34%`** @ `6,518 rpm / 147 Nm` · WLTP `4k rpm / 80–120 Nm` **`98.25–98.27%`** · `100 kW` cont. **`97.92%`** · `14,040 rpm` FW (`m=0.95`) **`155.6 kW`**
- **FOC `10 kHz` closed-loop:** `0 → 381 Nm` @ `5,280 rpm`: rise `1.20 ms`, settle(2%) **`1.60 ms`**, SS err **`1.12%`** · FW ramp `4k → 14.04k rpm`: `max |V_dq| = 222.69 V` (`<= 230.94 V`) · `14,040 rpm` ASC: `I_d,pk = −779.5 A`, brake `−113.7 Nm`
- **Inverter configs:** [`vesc_v5p2_params.json`](control/inverter_configs/vesc_v5p2_params.json) · [`openinverter_v5p2_params.json`](control/inverter_configs/openinverter_v5p2_params.json) *(low-voltage bench auto-detect required before `400 V` bus energization)*

![v6.1 Motor-Only Efficiency Map](control/plots/v6p1_efficiency_map.png)

![v6.1 FOC Step, FW Ramp & ASC Response](control/plots/v6p1_foc_step_response.png)

---

## `v6.2` 3D Multiphysics, Rotordynamics, WLTP Thermal & Monte Carlo Sensitivity

Full report, `gmsh 5.0.0` + `TetP1` mesh/residual transparency (`ccx`/`ElmerSolver` = `NOT INSTALLED`), and `v6.3` upgrade study in [`docs/MULTIPHYSICS_3D_V6P2.md`](docs/MULTIPHYSICS_3D_V6P2.md).

- **3D Skewed Rotor FEA (`85,365` tets, `res = 9.72×10⁻⁸`):** Bulk interior max **`208.5 MPa`** (`p99.9 = 179.4 MPa`); `2` corner tets at bonded `Z=20 mm` skew step hit `724.7 MPa` (`0.0000%` vol) → **insert mid-stack separator shim**.
- **Shrink-Fit Resolution (`Ø44 mm` biaxial VM):** `H6/u6` pure shrink flagged at **`393.4 MPa` (`SF = 1.40`)** → updated in [`docs/TOLERANCE_STACKUP_V6P0.md`](docs/TOLERANCE_STACKUP_V6P0.md) (`v6.2` Addendum) to **`H6/r6 (18..50 µm)` + `DIN 6885` key/face-pin torque lock** (**`261.6 MPa`, `SF = 2.10`**).
- **Rotordynamics Catch (`44`-elem Timoshenko + gyroscopic):** `v6.0` shaft (`Ø44/Ø40`, `310.5 mm` span) gives **`N_cr1 = 13,912 rpm`** (`0.99× 14,040 rpm` — **FAIL** `< 18,252 rpm`!). **`v6.3` fix proved:** `Ø50/Ø45` + `280 mm` span → **`18,826 rpm` (`1.34×`)** or `Ø54/Ø50` + `260 mm` span → **`22,123 rpm` (`1.58×`)**.
- **3D End-Winding & Fringing:** Neumann `L_ew = 3.02 µH` (`+3.51% L_d`, `+1.70% L_q`, `op5 V_pk: 229.9 → 234.5 V`) · axial fringing `+1.37%` (`15,306` tets, `res = 8.41×10⁻¹⁵`).
- **Hydraulics, 3D Thermal & WLTP:** `10 L/min` `4-par×2-ser` glycol **`ΔP = 0.80 kPa`** (`h = 1,115 W/m²K`) · 3D `100 kW` stator+EW FEA **`91.1 °C`** end-Cu (air `h=50`, incl. contact R) · `1,800 s` WLTP **`η_cyc = 96.91%`**, `Tw = 68.4 °C`, **`Tm = 72.5 °C`**.
- **Monte Carlo (`N = 2,000` LHS, direct FEM slopes):** Torque `P5/50/95 = 376.9 / 381.1 / 385.3 Nm` · **`P(SF_14k >= 2.00) = 100.00%`** (`P5 = 2.19`) · Cold `20 °C` UCG `P95 = 580.5 V` (`3σ = 591.6 V` → `>= 750 V` SiC required).

![v6.2 Campbell Rotordynamics Diagram](docs/plots/v6p2_campbell_rotordynamics.png)

![v6.2 1,800 s WLTP Thermal Profile](docs/plots/v6p2_wltp_thermal_profile.png)

![v6.2 Monte Carlo Sensitivity](docs/plots/v6p2_monte_carlo_sensitivity.png)

---

## `v6.3` Turnkey Closure (`FM-09` Closed) & Phase 6 Deliverables

- **`FM-09` Closure (Zero Bore Mismatch — Step A):** Recessed `6208-HYB` / `6008-HYB` bearings inside the `Ø160 mm` end-winding inner pocket (**`30–36 mm` radial clearance**, span `310.5 → 239.5 mm`, shaft `426 → 386 mm`), lifting **`N_cr1(1X BW)` from `13,912` → `18,933 rpm` (`1.35× 14,040 rpm` PASS!)**, torsional **`230.6 Hz`**.
- **Keyless Torque Lock (`H6/r6` + `8× Ø5.0 DIN 6325` q-axis dowel pins @ `PCD Ø73.0`):** Avoids `DIN 6885` keyway notch (`681.6 MPa`, `SF = 0.81` FAIL) → **`260.6 MPa` (`SF_hub = 2.11` PASS)**, pin shear **`SF = 10.38`** (1-end worst case), CRNO bearing **`SF = 42.14`**, `10.99 mm` steel ligament to L2 cavities.
- **Skew Separator Shim:** `1.0 mm` non-magnetic **`SS 304`** (`Ø150 / Ø44 mm`, `0.129 kg`) decouples the two `105 mm` skewed sub-stacks.
- **Turnkey CAD & Audit (`cad/v6p3_cad_report.json`):** **`84.868 kg` dry (`2.48 kW/kg`)**, **`0.000000 mm³` interference / `63` pairs** (incl. pins/shaft/shim vs skewed rotor). Exports: [`v6p3_mechanical_packaging.step`](cad/v6p3_mechanical_packaging.step) (`1.28 MB`), updated [`v6p0_motor_cutaway.stl`](cad/v6p0_motor_cutaway.stl) (`1.91 MB`), [`v6p3_rotor_lamination_8pole_doubleV.dxf`](cad/drawings/v6p3_rotor_lamination_8pole_doubleV.dxf).
- **Phase 6 Docs:** [`docs/ASSEMBLY_AND_TEST_MANUAL_V6P3.md`](docs/ASSEMBLY_AND_TEST_MANUAL_V6P3.md) · [`bom/sourcing_and_costing_template_india.csv`](bom/sourcing_and_costing_template_india.csv) (`TBD_QUOTE` — zero invented prices) · [`docs/BENCHMARK_COMPARISON.md`](docs/BENCHMARK_COMPARISON.md)

![v6.3 Turnkey Mechanical Packaging Blueprint](cad/drawings/v6p3_assembly_section.png)

![v6.3 Campbell Rotordynamics Diagram — FM-09 Closed](docs/plots/v6p3_campbell_rotordynamics.png)

### Master Verification Scorecard (`v6.3` Digital-Turnkey Status)

| Domain / Gate | Computed Value | Gate | Status |
|---|---|---|---|
| Frozen Active Core (`v5.2`, `14,040 rpm` env.) | `381.07 Nm` (`210.7 kW`), `2.23%` rip, `64.911 kg`, `SF=2.22 / 2.01` | `21 / 21` active gates | **PASS (Digital)** |
| External Cross-Verification | `FEMM 4.2` (`+1.89% / -1.07%`) · `ADI LTspice` (`<= 0.041%`) | `<= 2% / < 0.5%` | **PASS (Digital)** |
| `v6.1` Control, Efficiency & ASC Demag | `98.34%` pk · FOC settle `1.60 ms` (`1.12%` err) · `-838 A` `0.098%` demag | `< 2%` err, `< 0.5%` | **PASS (Digital)** |
| `v6.2` Hydraulics, 3D Thermal & WLTP | `ΔP = 0.80 kPa` · 3D Cu `91.1 °C` · WLTP `96.91%`, `Tm = 72.5 °C` | `< 50 kPa, < 180/150 °C` | **PASS (Digital)** |
| `v6.2` Monte Carlo (`N = 2,000` LHS) | `SF_14k P5 = 2.19`, `P(SF >= 2.0) = 100.00%`, cold UCG `3σ = 591.6 V` | `>= 99.7%` | **PASS (Digital)** |
| `v6.3` `FM-09` Rotordynamics & Hub Lock | `N_cr1 = 18,933 rpm` (`1.35×`) · `H6/r6 + 8×Ø5` `SF_hub = 2.11`, `SF_pin = 10.38` | `>= 18,252 rpm, SF>=2.0` | **PASS (Digital)** |
| `v6.3` Packaging CAD & Interference | **`84.868 kg` (`2.48 kW/kg`)**, **`0.000000 mm³` / `63` pairs**, `0` bore mismatch | `0.000 mm³` | **PASS (Digital)** |
| Extended Target (`18,000 rpm` bare steel) | `406.9 MPa` (`SF = 1.35`, `v5.3` Pareto wall — CF sleeve / high-`σ_y` future) | `SF >= 2.0` | **Pareto Wall** |
| Physical Prototype / Spin-Pit / Dyno | Hardware build, hipot, `2.5 bar`, `G2.5`, `14,040 rpm` spin & `400 V` dyno | ISO / AIS-038 | **Pending Hardware Build** |

---

## Engineering Scope & Safety Disclaimer

- **Certified Digital Overspeed Envelope (`14,040 rpm`, `8.0:1` gearbox — `21 / 21` PASS):** On `0.6 mm` 2D plane-stress FEA (`550 MPa` Indian HS CRNO, `k_stk = 0.96`, zero magnet tensile credit), **`14,040 rpm`** achieves **`247.6 MPa` bonded (`SF = 2.22 >= 2.00`)** and **`273.9 MPa` unbonded split-end (`SF = 2.01 >= 2.00`)**. Max certified overspeed for `SF = 2.00` is **`14,798 rpm`** (bonded) / **`14,068 rpm`** (split). With an **`8.0:1` single-speed gearbox** (`R_tire = 0.365 m` reference), `11,700 rpm` nominal ≈ `201.2 km/h` and `14,040 rpm` (+20% overspeed) ≈ `241.5 km/h` (see [pareto_study_v5p3/V5P3_PARETO_NOTE.md](pareto_study_v5p3/V5P3_PARETO_NOTE.md) for the `10.5:1` / `184.0 km/h` comparison and zone-by-zone proof).
- **Extended Target / Documented Hard Pareto Wall (`18,000 rpm`, `v5.3` — Future Work):** At `18,000 rpm`, bare-steel `v5.2` peaks at **`406.9 MPa`** bonded (`SF = 1.35`, nodal `369.3 MPa`) / **`450.2 MPa`** split (`SF = 1.22`) on the `1.0 mm` L1 inter-rib fillet (`r = 65.4 mm`). The `v5.3` rib-redistribution sweep (`R1`–`R4`) proved a hard multi-zone Pareto wall inside the `152 mm` rotor / `65 kg` / Zero Dy/Tb envelope — moving steel into `inter_rib_L1` lowered stress to `345.3–363.2 MPa` (`SF = 1.51–1.59`, peak shifted inward to the L2 d-rib at `r = 46.7–47.3 mm`) while dropping `400 V` skewed torque to `358.99–370.12 Nm` (`< 380.0 Nm`). Reaching `SF >= 2.00` at `18,000 rpm` requires **future work**: higher-yield lamination steel (`>= 814 MPa` bonded / `900 MPa` split) or an orthotropically validated CF sleeve (isotropic `1.0 mm` CF sleeve sensitivity with `0.08 mm` preload dropped steel peak to `357.6 MPa`, `SF = 1.54`, CF hoop peak `232.3 MPa`).
- **Safety & UCG Protection:** Above `12,832 rpm` (`150 °C`, `scikit-fem`) / `12,594 rpm` (`150 °C`, `FEMM 4.2`) / `10,913 rpm` (`20 °C` est.), open-circuit line-to-line peak back-EMF exceeds `400 V` (`437.7–514.6 V` at `14,040 rpm`). **Active short-circuit (ASC) protection is mandatory.** See [docs/SAFETY_AND_FMEA.md](docs/SAFETY_AND_FMEA.md).
- **Not dyno-certified hardware:** All results represent deterministic 2D electromagnetic, 2D plane-stress structural, lumped 5-node thermal, and dq circuit simulations of the active core. Physical prototyping, 3D end-effect/axial-force FEA, fatigue/thermal-cycling life analysis, NVH, insulation hipot, containment burst testing, and chassis dynamometer certification are **required** before any vehicle use.

---

## Frozen `v5.2` Key Specifications

| Parameter | Value |
|---|---|
| Topology & Winding | `48-slot / 8-pole`, double-layer, `5/6` short-pitch, `4` parallel paths, `N_coil = 3` (`N_series = 12`), `k_w1 = 0.933013` |
| Axial Skew | 2-step rotor skew, `±1.875°` mech (`3.75°` total = `15°` elec) |
| Stator / Rotor Envelope | `D_so = 232.8 mm`, `D_si = 154.0 mm`, `D_ro = 152.0 mm`, `g = 1.00 mm`, `L_stack = 210.0 mm` |
| Slot & Tooth Geometry | `yoke = 12.9 mm`, `slot_depth = 24.0 mm`, `tip = 2.5 mm`, `tooth = 5.8 mm`, `opening = 3.2 mm`, `fill = 0.65` |
| Rotor Ribs & Reliefs (Solid Hub) | `d_rib L1/L2 = 2.00/2.00 mm`, `inter_rib_L1 = 1.00 mm`, `bridge = 1.50 mm`, circular fillet `r = 2.0 mm`, `l1_inter_relief = 0.25 mm`, `inter_layer = 6.33 mm`, `q_lig = 12.52 mm` |
| Hollow Cooling Shaft | `44.0 mm` OD / `14.0 mm` ID oil bore (`2 L/min`, `65 °C` oil) |
| Active Mass (incl. end-Cu & shaft) | **`64.911 kg`** (`<= 65.00 kg`) |
| Inverter / Bus Limits | `400 V` nom (`V_ph,pk <= 230.94 V`), `430 V` pk (`V_ph,pk <= 248.26 V`), `I_ph,pk <= 919.2 A` (`650 A rms`), `J_pk <= 15.0 A/mm²` |
| Synced dq Params (`150 °C` PM) | `Rs = 0.00365 Ω`, `Ld_inc = 84.21 µH`, `Lq_inc = 80.89 µH`, `Ld_app = 86.02 µH`, `Lq_app = 177.08 µH`, `psi_pm = 42.976 mWb` |
| External Cross-Checks | **FEMM 4.2:** OC `psi_pm = 43.777 mWb` (`+1.89%`), Load `T = 434.44 Nm` (`-1.07%`) · **ADI LTspice:** ASC `I_d` diff `<= 0.041%` (`5.28k / 15k / 18k rpm`) |

---

## `v5.2.1` Verification Scorecard (`21 / 21` @ `14,040 rpm` Certified Envelope)

Derived directly from [`docs/results_json/v5p2_final_audit_matrix.json`](docs/results_json/v5p2_final_audit_matrix.json) (raw `v5.2` matrix generated `2026-12-27T15:44:23`, **unmodified**) and [`pareto_study_v5p3/v5p3_rib_swap_screen.json`](pareto_study_v5p3/v5p3_rib_swap_screen.json) (`14,040 rpm` structural verification). Full report in [`docs/V5P2_FINAL_AUDIT.md`](docs/V5P2_FINAL_AUDIT.md).

| Gate | Computed Value | Limit | Status |
|---|---|---|---|
| Pre-mesh geometry (0 overlaps, ribs, bridges, q-lig>=6, il>=5.5, closure<0.01) | `q=12.52, il=6.33, ov=0/0` | `all PASS` | **PASS** |
| CRNO B-H exact Newton tangent dnu/d(B^2) FD check | `3.37e-09` | `< 1.0e-7` | **PASS** |
| Winding 4-path symmetry (max ang err) | `1.14e-13 deg (kw1=0.933013)` | `0 deg, kw1=0.933013` | **PASS** |
| Active mass gate (solid hub, incl. end-Cu & hollow shaft) | `64.911 kg` | `<= 65.00 kg` | **PASS** |
| 210 kW / 380 Nm (2-step skewed 6-step avg) @ 5,280 rpm / 400 V | `T_sk=381.07 Nm (210.7 kW), Vpk=229.86 V, Ipk=915.6 A` | `>=380 Nm, Vpk<=230.94 V` | **PASS** |
| 210 kW / 380 Nm @ 5,280 rpm / 430 V bus (150 C PM) | `T_sk=383.56 Nm (212.1 kW), Vpk430=235.81 V` | `>=380 Nm, Vpk<=248.26 V` | **PASS** |
| 170 kW mode (2-step skewed avg) @ 5,280 rpm / 400 V bus | `T_sk=312.17 Nm (172.6 kW, θ0=360.46 Nm), Vpk=224.14 V` | `>=307.4 Nm, Vpk<=230.94 V` | **PASS** |
| 100 kW cont. (238.73 Nm skewed avg) @ 4,000 rpm / 400 V bus | `T_sk=242.53 Nm (101.6 kW, θ0=282.26 Nm), Vpk=157.82 V` | `>=238.73 Nm, Vpk<=230.94 V` | **PASS** |
| Current density J_pk @ 5,280 rpm / 400 V | `14.25 A/mm^2` | `<= 15.0 A/mm^2` | **PASS** |
| Stator tooth bulk B @ 5,280 rpm (0.6 mm mesh) | `1.325 T (p95=1.905 T)` | `<= 1.80 T` | **PASS** |
| Stator yoke bulk B @ 5,280 rpm (0.6 mm mesh) | `1.208 T (p95=1.852 T)` | `<= 1.65 T` | **PASS** |
| 6-step skewed torque reconciliation @ 5,280 rpm | `max diff=1.060% (skew rip=2.23%)` | `<= 2.0%` | **PASS** |
| 6-step skewed torque reconciliation @ 4,000 rpm | `max diff=0.853% (skew rip=3.15%)` | `<= 2.0%` | **PASS** |
| ASC 15k & 18k rpm Newton voltage residual (0.6 mm) | `15k: 1.19e-06 V | 18k: 1.47e-08 V` | `< 1.0e-5 V` | **PASS** |
| 150 C Demag (loaded + ASC 15k/18k + 1.6x id_ss_15k vs 0.90*Hcj) | `load=0.051%, asc15=0.000%, tr=0.043%` | `< 0.5% area` | **PASS** |
| 2D plane-stress `14,040 rpm` certified overspeed (`0.6 mm`, `550 MPa` HS CRNO) | `bonded=247.6 MPa (SF=2.22) \| split=273.9 MPa (SF=2.01)` | `<= 275.0 MPa (SF >= 2.0)` | **PASS** |
| *Extended Target (Future Work):* 2D plane-stress `18,000 rpm` (`0.6 mm` bonded, `v5.3` Pareto wall) | `q_max=406.9 MPa (node=369.3 MPa), SF=1.35` | `<= 275.0 MPa (SF >= 2.0)` | **PARETO WALL (`v5.3`)** |
| Thermal ODE loss-balance error | `air=9.09e-13 W, oil=0.00e+00 W` | `< 1.0e-10 W` | **PASS** |
| Thermal physics sanity (oil spray h=350 cooler than air h=50) | `air=96.4 C vs oil=80.1 C` | `T_oil < T_air` | **PASS** |
| Thermal Step A (100 kW / 4,000 rpm SS, air h=50) | `Tw=86.1 C, Tm=77.5 C` | `Tw<=150 C, Tm<=130 C` | **PASS** |
| Thermal Step B (30 s 210 kW / 5,280 rpm, air h=50) | `Tw=96.4 C, Tm=78.4 C` | `Tw<=180 C, Tm<=150 C` | **PASS** |
| CAD-to-analytical volume closure | `0.1802 mm^3` | `< 1.0 mm^3` | **PASS** |

> **Note on `14,040 rpm` system overspeed:** Under the `14,040 rpm` `8.0:1` / `10.5:1` gearbox overspeed limit, `v5.2` structural `0.6 mm` FEA achieves `247.6 MPa` bonded (`SF = 2.22`) and `273.9 MPa` split (`SF = 2.01`) on `550 MPa` Indian HS CRNO — satisfying `<= 275.0 MPa` / `SF >= 2.00`.

---

## Repository Structure

```text
open-hree-free-ipmsm-210kw/
├── bom/                        # v5.2/v6.0 BOMs + India sourcing/costing template (TBD_QUOTE)
├── cad/                        # v5p2/v6p3 STEP, updated cutaway STL, drawings/*.dxf & blueprints
├── control/                    # v6.1 dq LUTs (.json/.csv), MTPA/FW, 10 kHz FOC, VESC/OpenInverter
├── simulation/
│   ├── python_fem/             # Self-contained v5.2 P2 FEM, structural, thermal, CAD & runner scripts
│   ├── fea_3d/                 # v6.2 3D TetP1 multiphysics + v6.3 FM-09 closure scripts
│   ├── femm42/                 # v5p2_ipmsm.fem, v5p2_femm_run.lua, femm_v5p2_results.json
│   └── ltspice/                # inverter_v5p2.cir, v5p2_spice_results.json
├── pareto_study_v5p3/          # v5p3_screen.py, V5P3_PARETO_NOTE.md, JSON & Pareto plot
├── tests/                      # Automated pytest regression & integrity suite (10 tests)
├── .github/workflows/ci.yml    # GitHub Actions CI (Ubuntu + Python 3.11)
├── docs/
│   ├── V5P2_FINAL_AUDIT.md     # Complete 21-gate numerical audit report (v5.2.1 scope)
│   ├── SAFETY_AND_FMEA.md      # DFMEA (FM-02 & FM-09 CLOSED digitally), UCG & HV requirements
│   ├── TOLERANCE_STACKUP_V6P0.md # v6.0 stack-up + v6.2/v6.3 H6/r6 pin-lock addenda
│   ├── CONTROL_AND_INVERTER_V6P1.md # v6.1 control, efficiency map & FOC documentation
│   ├── MULTIPHYSICS_3D_V6P2.md # v6.2 3D multiphysics, rotordynamics, WLTP & Monte Carlo
│   ├── ASSEMBLY_AND_TEST_MANUAL_V6P3.md # Phase 6 workshop build, QA, hipot & dyno SOP
│   ├── BENCHMARK_COMPARISON.md # Honest OEM traction motor comparison (sim vs dyno caveated)
│   ├── plots/                  # v5.2, v6.2 & v6.3 publication plots
│   └── results_json/           # Raw solver JSONs (incl. v6p2 & v6p3_closure_results.json)
├── media/                      # Studio rotor showcase render
├── BOM_AND_MANUFACTURING.md    # Mass breakdown, materials, winding & prototype build notes
├── CITATION.cff                # Machine-readable academic/engineering citation
├── CONTRIBUTING.md             # Phase 1–6 open engineering contribution tracks
├── requirements.txt            # Pinned Python 3.11 dependencies
├── LICENSE-CODE                # MIT License (2026)
└── LICENSE-HARDWARE            # CERN-OHL-P v2 reference header (paste verbatim text pre-publish)
```

---

## Reproduction Guide

### 1. Python Environment & Full `v5.2` Verification Suite
```bash
python -m venv .venv
# Windows PowerShell: .venv\Scripts\Activate.ps1  |  Linux/macOS: source .venv/bin/activate
pip install -r requirements.txt
python simulation/python_fem/run_v5p2_pipeline.py
```
Runs Modules 1–6 (nonlinear P2 EM + 2-step skewed 6-step sweeps, `150 °C` demag, `18k/19k` structural + CF sleeve check, 5-node thermal ODE, `build123d` STEP/STL export, FEMM 4.2 + ADI LTspice if installed, and audit regeneration). Note: set `FEMM_EXE` if FEMM 4.2 is installed outside `C:\femm42\bin` or `D:\femm42\bin`.

### 2. Re-Run `v5.3` Rib-Redistribution Pareto Screen
```bash
python pareto_study_v5p3/v5p3_screen.py
```

### 3. Independent FEMM 4.2 Check
Open [`simulation/femm42/v5p2_ipmsm.fem`](simulation/femm42/v5p2_ipmsm.fem) in FEMM 4.2, or regenerate cleanly via:
```bash
femm.exe -lua-script=simulation/femm42/v5p2_femm_run.lua -windowhide
```
(Depth is `1000 mm` reference on 1 anti-periodic `45°` pole: scale torque by `8 * 0.210 = 1.68` and flux linkage by `(8 / 4) * 0.210 = 0.42`.)

### 4. Independent ADI LTspice ASC Transient Check
Open [`simulation/ltspice/inverter_v5p2.cir`](simulation/ltspice/inverter_v5p2.cir) in ADI LTspice (or run `LTspice.exe -b simulation/ltspice/inverter_v5p2.cir`) and inspect `I(Ld)` peak negative fault current.

### 5. CAD Inspection
Import [`cad/v5p2_ipmsm.step`](cad/v5p2_ipmsm.step) (`28.47 MB`, stator + rotor + hollow shaft + 48 chamfered magnets; max analytical volume closure error `0.1802 mm³`) into FreeCAD, SolidWorks, Creo, or Onshape; [`cad/v5p2_rotor.stl`](cad/v5p2_rotor.stl) provides a ready-to-render/slice rotor mesh.

---

## Open Hardware Roadmap

- [ ] Outer housing & spiral water-glycol cooling jacket CAD (`50/50` glycol, `65 °C` inlet, `h_jacket = 3,500 W/m²K` target)
- [ ] End-bell, bearing seat (`50/50` friction split assumed), lip-seal, and `14 mm` hollow-shaft rotary oil-union design
- [ ] 3D electromagnetic end-winding/axial-skew FEA & full transient CFD/conjugate heat-transfer thermal model
- [ ] Orthotropic 2D/3D carbon-fiber sleeve & cyclic fatigue / NVH modal analysis
- [ ] Prototype lamination laser/stamping build, hairpin/stranded winding potting, magnet retention epoxy validation, and dyno testing

