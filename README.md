# open-hree-free-ipmsm-210kw

![Status](https://img.shields.io/badge/Status-2D--FEM%20%2B%20FEMM%204.2%20%2B%20ADI%20LTspice%20Verified%20Active--Core-blue)
![Magnets](https://img.shields.io/badge/HREE-Zero%20Dy%2FTb%20(0%25%20Ce%20NdPrFeB)-success)
![Gates](https://img.shields.io/badge/v5.2%20Gate%20Audit-20%2F21%20%40%2018k%20rpm%20%7C%2021%2F21%20%40%2014%2C040%20rpm-informational)
![Code License](https://img.shields.io/badge/Code-MIT-lightgrey)
![Hardware License](https://img.shields.io/badge/Hardware-CERN--OHL--P--2.0-lightgrey)

Open-source **210 kW / 380 Nm HREE-Free (Zero Dy/Tb) 48-slot / 8-pole EV Traction IPMSM** active-core reference design (`v5.2` frozen baseline, `y129_tw58_s240_L210`), complete with Python P2 nonlinear FEM (`scikit-fem` + `Gmsh`), independent **FEMM 4.2** and **ADI LTspice** cross-verification, `build123d` STEP/STL CAD (`0.1802 mm³` volume closure), and the `v5.3` rib-redistribution Pareto-wall study.

> **Badge Note:** `2D-FEM + FEMM 4.2 + ADI LTspice Verified Active-Core Baseline` — verified numerically at the active-core level only; **not** dyno-tested or production-certified hardware.

<p align="center">
  <img src="media/v5p2_rotor_showcase_check.png" width="72%" alt="v5.2 HREE-Free IPMSM Rotor Render" />
</p>

## Geometry & Performance Snapshots

![v5.2 Cross Section](docs/plots/cross_section_v5p2.png)

![v5.2 Torque-Speed Envelope](docs/plots/torque_speed_v5p2.png)

![v5.3 Rib-Redistribution Pareto Wall](pareto_study_v5p3/pareto_v5p3.png)

---

## Engineering Scope & Safety Disclaimer

- **Certified overspeed (numerical 2D plane-stress, `550 MPa` HS CRNO, `SF >= 2.00`):** **`14,040 rpm`** overspeed clears `SF = 2.22` (bonded outer-wall, `247.6 MPa`) and `SF = 2.01` (unbonded split-end, `273.9 MPa`) on the `0.6 mm` mesh (`k_stk = 0.96`, zero magnet tensile credit). Max certified overspeed for `SF = 2.00` is **`14,798 rpm`** (bonded) / **`14,068 rpm`** (split). Paired with an **`8.0:1` single-speed gearbox** (`R_tire = 0.365 m` reference), `11,700 rpm` nominal ≈ `201.2 km/h` and `14,040 rpm` (+20% overspeed) ≈ `241.5 km/h` (see [pareto_study_v5p3/V5P3_PARETO_NOTE.md](pareto_study_v5p3/V5P3_PARETO_NOTE.md) for the `10.5:1` / `184.0 km/h` comparison and full zone-by-zone proof).
- **`18,000 rpm` Pareto wall (`SF = 1.35` bare steel):** At `18,000 rpm`, `v5.2` peaks at **`406.9 MPa`** bonded (`SF = 1.35`) / **`450.2 MPa`** split (`SF = 1.22`) on the `1.0 mm` L1 inter-rib fillet (`r = 65.4 mm`). The `v5.3` rib-redistribution sweep (`R1`–`R4`) proved a hard multi-zone Pareto wall inside the `152 mm` rotor / `65 kg` / Zero Dy/Tb envelope — moving steel into `inter_rib_L1` lowered stress to `345.3–363.2 MPa` (`SF = 1.51–1.59`, peak shifted inward to the L2 d-rib at `r = 46.7–47.3 mm`) while dropping `400 V` skewed torque to `358.99–370.12 Nm` (`< 380.0 Nm`). An isotropic `1.0 mm` bonded carbon-fiber sleeve sensitivity (`E_cf = 140 GPa`, `0.08 mm` preload) lowered steel peak to `357.6 MPa` (`SF = 1.54`, CF hoop peak `232.3 MPa`; orthotropic 2D/3D validation still required).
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

## `v5.2` Verification Scorecard (20 / 21 @ `18,000 rpm`)

Auto-populated directly from [`docs/results_json/v5p2_final_audit_matrix.json`](docs/results_json/v5p2_final_audit_matrix.json) (generated `2026-12-27T15:44:23`). Raw audit status: **`NOT CERTIFIED — FAIL`** (full report in [`docs/V5P2_FINAL_AUDIT.md`](docs/V5P2_FINAL_AUDIT.md)).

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
| 2D plane-stress 18,000 rpm (0.6 mm bonded, 550 MPa HS CRNO) | `q_max=406.9 MPa (node=369.3 MPa), SF=1.35` | `<= 275.0 MPa (SF >= 2.0)` | **FAIL** |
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
├── cad/                        # v5p2_ipmsm.step, v5p2_rotor.stl, v5p2_cad_report.json
├── simulation/
│   ├── python_fem/             # Self-contained v5.2 P2 FEM, structural, thermal, CAD & runner scripts
│   ├── femm42/                 # v5p2_ipmsm.fem, v5p2_femm_run.lua, femm_v5p2_results.json
│   └── ltspice/                # inverter_v5p2.cir, v5p2_spice_results.json
├── pareto_study_v5p3/          # v5p3_screen.py, V5P3_PARETO_NOTE.md, JSON & Pareto plot
├── docs/
│   ├── V5P2_FINAL_AUDIT.md     # Complete 21-gate numerical audit report
│   ├── plots/                  # 5 publication plots (*_v5p2.png)
│   └── results_json/           # Raw solver JSON outputs (EM, demag, structural, thermal, matrix)
├── media/                      # Studio rotor showcase render
├── BOM_AND_MANUFACTURING.md    # Mass breakdown, materials, winding & prototype build notes
├── requirements.txt            # Pinned Python 3.11 dependencies
├── LICENSE-CODE                # MIT License (2026)
└── LICENSE-HARDWARE            # CERN-OHL-P v2 reference header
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

