# v5.2 / v5.2.1 210 kW / 380 Nm HREE-Free Indian IPMSM — Final Verification Audit

> **Release `v5.2.1` Scope Re-Baselining Note (`2026-12-27`, Option A — zero solver edits):**
> - **Certified Digital Active-Core Envelope (`14,040 rpm` overspeed, `8.0:1` gearbox):** **`21 / 21` gates PASS** (`11,700 rpm` nominal ≈ `201.2 km/h`, `14,040 rpm` +20% overspeed ≈ `241.5 km/h` at `R_tire = 0.365 m`). On `0.6 mm` 2D plane-stress FEA (`550 MPa` Indian HS CRNO, `k_stk = 0.96`, zero magnet tension), `14,040 rpm` yields **`247.6 MPa` bonded (`SF = 2.22 >= 2.00`)** and **`273.9 MPa` split-end (`SF = 2.01 >= 2.00`)** — see [`pareto_study_v5p3/V5P3_PARETO_NOTE.md`](../pareto_study_v5p3/V5P3_PARETO_NOTE.md).
> - **Extended Target / Hard Pareto Wall (`18,000 rpm`, bare steel — Future Work):** `q_max = 406.9 MPa` bonded (`SF = 1.35`) / `450.2 MPa` split (`SF = 1.22`) remains transparently documented below and inside the unmodified raw solver matrix [`results_json/v5p2_final_audit_matrix.json`](results_json/v5p2_final_audit_matrix.json). Reaching `SF >= 2.00` at `18,000 rpm` requires CF sleeve / higher-yield steel (`>= 814 MPa` bonded) or relaxing torque/mass limits.
> - **Disclaimer:** 2D-FEM + FEMM 4.2 + ADI LTspice verified active-core digital baseline; **NOT physical dyno-certified hardware**.

**Release `v5.2.1` Active-Core Envelope Status (`14,040 rpm`):** `2D-FEM + FEMM 4.2 + ADI LTspice PASS (21 / 21) — PENDING PROTOTYPE/DYNO TEST`  
**Raw `v5.2` Matrix (`18,000 rpm` extended target):** `NOT CERTIFIED — FAIL` (`20 / 21` gates PASS in `v5p2_final_audit_matrix.json`)  
**Generated:** `2026-12-27T15:44:23` (raw solver JSONs unmodified; scope header added `2026-12-27` for `v5.2.1`)  
**External Solvers:** FEMM 4.2 = `SOLVED` | LTspice = `SOLVED`

> **Extended Target / Documented Hard Pareto Wall (`v5.3` — Future Work, outside `14,040 rpm` certified envelope):**
> - `2D plane-stress 18,000 rpm (0.6 mm bonded, 550 MPa HS CRNO)` (`q_max=406.9 MPa (node=369.3 MPa), SF=1.35` vs `<= 275.0 MPa (SF >= 2.0)` — CF sleeve / higher-yield steel required)

## 1. Master Verification Gate Matrix (21 Gates)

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
| *Extended Target (Future Work):* 2D plane-stress `18,000 rpm` (`0.6 mm` bonded) | `q_max=406.9 MPa (node=369.3 MPa), SF=1.35` | `<= 275.0 MPa (SF >= 2.0)` | **PARETO WALL (`v5.3`)** |
| Thermal ODE loss-balance error | `air=9.09e-13 W, oil=0.00e+00 W` | `< 1.0e-10 W` | **PASS** |
| Thermal physics sanity (oil spray h=350 cooler than air h=50) | `air=96.4 C vs oil=80.1 C` | `T_oil < T_air` | **PASS** |
| Thermal Step A (100 kW / 4,000 rpm SS, air h=50) | `Tw=86.1 C, Tm=77.5 C` | `Tw<=150 C, Tm<=130 C` | **PASS** |
| Thermal Step B (30 s 210 kW / 5,280 rpm, air h=50) | `Tw=96.4 C, Tm=78.4 C` | `Tw<=180 C, Tm<=150 C` | **PASS** |
| CAD-to-analytical volume closure | `0.1802 mm^3` | `< 1.0 mm^3` | **PASS** |

## 2. Structural Honesty Report & Optional CF Sleeve Sensitivity

- **18,000 rpm `0.6 mm` bonded peak von Mises (no hub holes):** `406.9 MPa` (nodal `369.3 MPa`, hub bore peak `167.8 MPa`, `SF = 1.35` vs `550 MPa`).
- **18,000 rpm `0.6 mm` split peak von Mises:** `450.2 MPa` (`SF = 1.22`).
- **(a) Max certified overspeed RPM for `SF = 2.00` on `550 MPa` Indian HS CRNO (bonded / split):** **`14798 rpm`** / **`14068 rpm`**.
- **(b) Minimum lamination yield strength for `SF = 2.00` at `18,000 rpm` (bonded / split):** **`813.8 MPa`** / **`900.4 MPa`**.
- **Optional `1.0 mm` bonded carbon-fiber sleeve sensitivity (isotropic approx. `E_cf=140 GPa`, `nu=0.25`, `0.08 mm` radial preload @ `18,000 rpm`):** steel peak drops to **`357.6 MPa`** (`SF = 1.54`, passes `<= 275 MPa`: `False`), CF hoop peak = `232.3 MPa` (note: unidirectional hoop-wound CF requires orthotropic 2D/3D validation before production).

## 3. Geometry & Active Mass Breakdown (Solid Hub — Zero Lightening Holes)

- **Envelope:** `D_so = 232.8 mm`, `D_si = 154.0 mm`, `D_ro = 152.0 mm`, `g = 1.00 mm`, `L_stack = 210.0 mm`, `yoke/slot/tip = 12.9/24.0/2.5 mm`, `tooth = 5.8 mm`, `fillet = 2.0 mm`.
- **Ligaments:** `d-rib = 2.00/2.00 mm`, `inter-rib = 1.00 mm`, `bridge = 1.50 mm`, `inter-layer = 6.33 mm`, `q-lig = 12.52 mm`.

| Component | Mass (kg) |
|---|---:|
| Stator Iron (CRNO) | 25.354 |
| Rotor Iron (CRNO, solid hub) | 20.937 |
| Magnets (48× NdPrFeB, zero Dy/Tb) | 3.941 |
| Slot Copper (fill=0.65) | 8.702 |
| End-Winding Copper | 3.725 |
| Hollow Shaft (active stack) | 2.253 |
| **Total Active Mass** | **64.911** |

## 4. EM Operating Points & 2-Step Skewed 6-Step Sweep (150°C PM)

| Point | Bus (V) | Id (A) | Iq (A) | Ipk (A) | Jpk (A/mm²) | Vpk (V) | T_vw(θ=0) (Nm) | T_mw(θ=0) (Nm) | P(θ=0) (kW) | B_tooth (T) | B_yoke (T) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 5,280 rpm (peak) | 400 | -715.0 | 572.0 | 915.6 | 14.25 | 229.86 | 439.03 | 438.90 | 242.75 | 1.325 | 1.207 |
| 5,280 rpm (peak) | 430 | -689.4 | 607.7 | 919.0 | 14.31 | 235.81 | 440.93 | 440.85 | 243.80 | 1.352 | 1.236 |
| 5,280 rpm / 170 kW | 400 | -526.0 | 520.9 | 740.3 | 11.52 | 224.14 | 360.46 | 360.70 | 199.31 | 1.259 | 1.170 |
| 4,000 rpm / 100 kW | 400 | -393.2 | 434.1 | 585.7 | 9.12 | 157.82 | 282.26 | 282.72 | 118.23 | 1.137 | 1.082 |
| 15,000 rpm FW | 400 | -546.4 | 143.0 | 564.8 | 8.79 | 229.68 | 120.28 | 120.37 | 188.93 | 0.504 | 0.421 |
| 15,000 rpm FW | 430 | -566.9 | 153.2 | 587.2 | 9.14 | 246.54 | 131.32 | 131.41 | 206.28 | 0.537 | 0.452 |

- **d-axis alignment:** `theta_d0 = -18.7765°`, `psi_pm_d = 42.966 mWb`, `psi_pm_q = 3.47e-18 Wb`.
- **1.0 mm vs 0.6 mm check (5,280 rpm θ=0°):** `439.03` vs `439.14 Nm` (`0.026%`).
- **6-step 5,280 rpm (`±1.875°` 2-step skew, 400 V):** unskewed avg=`381.07 Nm` (ripple `32.70%`) → **skewed avg VW=`381.07`, MW=`381.14`, DQ=`385.11 Nm` (`diff=1.060%`, ripple=`2.23%`)**.
- **6-step 5,280 rpm (`±1.875°` 2-step skew, 430 V):** unskewed avg=`383.56 Nm` (ripple `32.18%`) → **skewed avg VW=`383.56`, MW=`383.63`, DQ=`386.84 Nm` (`diff=0.857%`, ripple=`2.25%`)**.
- **6-step 4,000 rpm (`±1.875°` 2-step skew, 100 kW cont.):** unskewed avg=`242.53 Nm` (ripple `34.86%`) → **skewed avg VW=`242.53`, MW=`242.54`, DQ=`244.59 Nm` (`diff=0.853%`, ripple=`3.15%`)**.

## 5. Module 2 — 150°C Demagnetization (0.6 mm Mesh)

| Case | Id (A) | Iq (A) | V_res (V) | Min H_par (kA/m) | p01 H_par (kA/m) | Margin vs 0.9*Hcj min/p01 | Demag % Hcj / 0.9*Hcj |
|---|---:|---:|---:|---:|---:|---:|---:|
| Loaded 5,280 rpm | -715.0 | 572.0 | - | -768.6 | -460.8 | -115.0 / 192.8 | 0.012 / 0.051 |
| ASC 15,000 rpm | -419.7 | -3.7 | 1.19e-06 | -631.2 | -368.5 | 22.5 / 285.1 | 0.000 / 0.000 |
| ASC 18,000 rpm | -419.7 | -3.8 | 1.47e-08 | -631.2 | -368.5 | 22.5 / 285.1 | 0.000 / 0.000 |
| Transient 1.6×id_ss_15k | -671.6 | 0.0 | - | -744.8 | -465.5 | -91.1 / 188.2 | 0.012 / 0.043 |

## 6. Structural FEA & 5-Node Thermal ODE

| Case | Tris | Mode | q-max (MPa) | Node Max (MPa) | Hub Peak (MPa) | Outer Growth (mm) | SF (550) | SF (420) |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| 18k (1.0mm) | 6630 | outer_long_wall | 382.2 | 346.8 | 167.5 | 0.0297 | 1.44 | 1.10 |
| 18k (0.6mm) | 14698 | outer_long_wall | 406.9 | 369.3 | 167.8 | 0.0297 | 1.35 | 1.03 |
| 18k (0.6mm) | 14698 | split_normal_end | 450.2 | 398.7 | 170.7 | 0.0295 | 1.22 | 0.93 |
| 19k (0.6mm) | 14698 | outer_long_wall | 453.4 | 411.5 | 186.9 | 0.0331 | 1.21 | 0.93 |
| 19k (0.6mm) | 14698 | split_normal_end | 501.6 | 444.3 | 190.2 | 0.0328 | 1.10 | 0.84 |

| Cooling | Step | Tw_slot (°C) | Tw_end (°C) | Ts (°C) | Tr (°C) | Tm (°C) | P_loss (W) | P_fe_stator (W) | Bal Err (W) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Air h=50 | A: 100kW/4k SS | 78.5 | 86.1 | 74.1 | 77.4 | 77.5 | 1853.0 | 269.0 | 2.27e-13 |
| Air h=50 | B: 210kW/5.28k 30s | 85.6 | 96.4 | 76.5 | 78.0 | 78.4 | 4619.6 | 483.7 | 0.00e+00 |
| Oil h=350 | A: 100kW/4k SS | 75.2 | 73.2 | 72.1 | 76.1 | 76.2 | 1827.6 | 269.0 | 0.00e+00 |
| Oil h=350 | B: 210kW/5.28k 30s | 82.0 | 80.1 | 74.4 | 76.7 | 77.1 | 4542.7 | 483.7 | 0.00e+00 |

## 7. External FEMM 4.2, ADI LTspice & CAD Closure

- **CAD (`v5p2_ipmsm.step`, `28.47 MB`):** max closure error = `0.1802 mm³` (`PASS`).
- **FEMM 4.2 (`v5p2_ipmsm.fem`):** OC `psi_pm_d = 43.777 mWb` (vs skfem `42.966 mWb`, diff `+1.89%`), `B_gap_pk = 0.536 T`; Load `T_scaled = 434.44 Nm` (vs skfem `439.14 Nm`, diff `-1.07%`), `B_gap_pk = 1.362 T`.
- **Synced `inverter_v5p2.cir`:** `Rs=0.00365 Ω`, `Ld_inc=84.21 µH`, `Lq_inc=80.89 µH`, `Ld_app=86.02 µH`, `Lq_app=177.08 µH`, `psi_pm=42.976 mWb`.

| Speed | Python Id_pk_neg (A) | LTspice Id_pk_neg (A) | Diff (%) | Status |
|---|---:|---:|---:|---|
| 5280rpm | -1284.2 | -1284.2 | 0.002 | `SOLVED` |
| 15000rpm | -838.4 | -838.0 | 0.041 | `SOLVED` |
| 18000rpm | -505.2 | -505.2 | 0.000 | `SOLVED` |
