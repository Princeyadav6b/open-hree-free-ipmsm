# `v6.2` 3D Multiphysics, Rotordynamics, Hydraulics, WLTP Thermal & Tolerance Sensitivity

> **Scope & Solver Transparency:** Built strictly inside `open-hree-free-ipmsm-210kw/` without modifying the frozen `v5.2` active-core files or raw solver JSONs. External 3D multiphysics executables checked on host: **`ccx` (CalculiX) = `NOT INSTALLED`**, **`ElmerSolver` = `NOT INSTALLED`**. All 3D finite-element solves below were executed natively via **`gmsh 5.0.0`** 3D Delaunay volume meshing + vectorized **`TetP1`** sparse finite-element solvers (`scipy.sparse.linalg`), with exact element counts, DOFs, solver residuals, and physical modeling assumptions logged in [`docs/results_json/v6p2_multiphysics_results.json`](results_json/v6p2_multiphysics_results.json).

---

## Executive Summary (`v6.2` Verification Status)

| Module | Key Metric | Computed Value | Gate / Target | Status |
|---|---|---:|---:|---|
| **1a. 3D Skewed Rotor FEA** (`14,040 rpm`) | Bulk interior max VM (excl. sharp `Z=20` bonded corner) | **`208.5 MPa`** (`p99.9 = 179.4 MPa`) | `<= 275.0 MPa` | **PASS (bulk)** |
| 1a. Bonded Skew-Step Singularity | Sharp corner `2 / 85,365` tets (`0.0000%` vol) | `724.7 MPa` (`σ_zz = 235.9 MPa`) | Add separator shim | Info (BC artifact) |
| **1b. Shrink-Fit Resolution** (`Ø44 mm`) | `H6/u6` pure shrink (cold biaxial hub VM) | `393.4 MPa` (`SF = 1.40`) | `>= 2.00` | **FAIL (flagged)** |
| 1b. Recommended Fix | **`H6/r6 (18..50 µm)` + key / face-pin lock** | **`261.6 MPa` (`SF = 2.10`)** | `>= 2.00` + lock | **PASS (with key)** |
| **1c. Rotordynamics (`v6.0` shaft)** | `N_cr1` (1X BW whirl, `k_brg = 1.5×10⁸ N/m`) | **`13,912 rpm`** (`0.99× 14,040`) | `>= 18,252 rpm` (`1.3×`) | **FAIL — `v6.3` action** |
| 1c. `v6.3` Shaft Upgrade (`Ø50/Ø45`, `280 mm`) | `N_cr1` BW @ `18,252 rpm` | **`18,826 rpm`** (`1.34× 14,040`) | `>= 18,252 rpm` | **PASS (`v6.3` fix)** |
| **2a. 3D End-Winding `L_ew`** | Exact 3D Neumann (`768` filaments, both ends) | **`3.02 µH`** (`+3.51% L_d`, `+1.70% L_q`) | Quantify 3D delta | Info (`op5 V_pk: 229.9→234.5 V`) |
| **2b. 3D Axial End-Fringing** | `15,306` tets, `res = 8.41×10⁻¹⁵` | **`+1.37%`** (`1.44 mm`/end) | Quantify 3D delta | Info (offsets `0.9914` skew) |
| **3a. Cooling Jacket Hydraulics** | `10 L/min`, `4-par × 2-ser` (`50/50` glycol @ `65 °C`) | **`ΔP = 0.80 kPa`**, `h = 1,115 W/m²K` | `< 50 kPa` | **PASS** |
| **3b. 3D Stator Thermal FEA** | `100 kW` cont., enclosed air `h_end = 50` (+contact R) | **`91.1 °C`** end-Cu max (`82.4 °C` oil) | `< 180 °C` | **PASS** |
| **3c. `1,800 s` WLTP Class-3b** | Synthetic envelope (`23.80 km`), `v6.1` MTPA LUTs | **`η_cyc = 96.91%`**, `Tw=68.4 °C`, `Tm=72.5 °C` | `Tm < 150 °C` | **PASS** |
| **4. Monte Carlo (`N = 2,000` LHS)** | `P(SF_14k >= 2.00)` on `550 ± 15 MPa` HS CRNO | **`100.00%`** (`P5 = 2.19`, `3σ_lo = 2.16`) | `>= 99.7%` | **PASS** |

> **Two genuine physical catches surfaced by `v6.2` (not hidden!):**
> 1. **Rotordynamics (`v6.0` shaft):** With `Ø44` core / `Ø40` bearing journals and `310.5 mm` span carrying `24.88 kg` rotor core (zero lamination stiffness credit), `N_cr1` falls right on **`13,912 rpm`** (`0.99× 14,040 rpm`). Do **not** run bare `v6.0` shaft geometry up to `14,040 rpm` without upgrading to `v6.3` (`Ø50/Ø45` journals + `280 mm` span → **`18,826 rpm`**, or `Ø54/Ø50` + `260 mm` span → **`22,123 rpm`**).
> 2. **3D End-Winding Leakage `L_ew`:** Adding exact `3.02 µH` end-turn inductance raises `5,280 rpm / 210 kW` terminal voltage from `229.86 V` to **`234.46 V`** (`+1.5%` above `230.94 V` linear `400 V` ceiling; easily covered by `430 V` peak bus `248.26 V` or `-1.96%` base-speed shift to `5,176 rpm`).

---

## 1. 3D Skewed Rotor Structural FEA, Shrink-Fit Resolution & Rotordynamics

### 1a. 3D Two-Step `3.75°` Skewed Rotor Centrifugal Stress (`14,040 rpm`)
- **Backend:** `gmsh 5.0.0` 3D Delaunay tetrahedra + vectorized `TetP1` linear elasticity (`E = 200 GPa`, `ν = 0.30`) + Jacobi-PCG.
- **Mesh & convergence:** **`22,011` nodes**, **`85,365` tets**, `64,657` reduced DOFs, `cg_info = 0`, relative residual **`9.72×10⁻⁸`**, runtime `6.6 s`.
- **Representative domain:** `1`-pole (`45°`) two-step rotor (`20 mm` Step 1 + `20 mm` Step 2 offset by `+3.75°` mech, roller `u_θ = 0` symmetry faces, full magnet centrifugal traction transferred to outer cavity walls, `u_z = 0` anchor at `Z = 0` bore ring).
- **Results vs frozen `2D` plane-stress (`247.6 MPa` bonded / `273.9 MPa` split):**
  - Bulk interior peak (`|z − 20| > 4.0 mm`, `1.5 < z < 38.5 mm`): **`208.5 MPa`** (`0.84×` of `2D P2` bonded `247.6 MPa`; `TetP1` `1.15 mm` mesh is slightly stiffer than `0.36 mm` `2D TriP2` at fillet roots)
  - Global `p99`: **`158.0 MPa`** · `p99.9`: **`179.4 MPa`** · max outer radial growth: **`0.0165 mm`** (matches `v6.0` `0.0181 mm` scaled value closely!)
  - Bonded skew interface (`Z = 20 mm`, `±2.5 mm`): peak **`724.7 MPa`** (`σ_zz = 235.9 MPa`, `τ_rz = 51.7 MPa`) localized to **`2` out of `85,365` tets (`0.0000%` volume)** right at `(59.58, −2.15, 19.89) mm`.
- **Physical interpretation & DFM action:** The `724.7 MPa` spike is a classic re-entrant corner singularity created by bonding Step 1's `1.0 mm` L1 inter-rib isotropically (`E_z = 200 GPa`) directly against Step 2's open magnet void. Real `0.27 mm` CRNO stacks with insulating varnish cannot sustain `236 MPa` axial tension; **insert a thin non-magnetic axial separator shim/spacer plate (`0.5–1.0 mm`) at the `Z = 105 mm` skew midplane** so the two steps slide/expand independently in-plane.

### 1b. Coupled `Ø44 mm` Biaxial Shrink-Fit Resolution
Combining Lamé interface pressure `p` with exact `2D P2` FEM centrifugal hub stress (`102.01 MPa` @ `14,040 rpm`) via **biaxial von Mises `√(σ_r² − σ_r·σ_t + σ_t²)`** (`σ_r = −p`, `σ_t = p·k_h + 102.01 MPa`, `550 MPa` HS CRNO):
- **Pure shrink-fit window (`150 °C` rotor / `80 °C` shaft, `SF_tq >= 2.5` & `SF_hub >= 2.0`):** **`[46.4, 53.7] µm`** (`μ = 0.14`) or **`[45.6, 53.7] µm`** (`μ = 0.16`) — narrower than `IT6+IT6 = 32 µm` and even `IT5+IT5 = 22 µm`!
- **Recommended production fit:** **`ISO 286 H6/r6 (18..50 µm)`** or **`H6/p6 (10..42 µm)`** locating fit paired with a **mandatory positive torque lock** (`DIN 6885` parallel key, dowel/face pins, or axially clamped tie-bolt friction end-plates). Full table added as the `v6.2` Addendum in [`docs/TOLERANCE_STACKUP_V6P0.md`](TOLERANCE_STACKUP_V6P0.md).

### 1c. Gyroscopic Timoshenko Beam-FEM Rotordynamics & Campbell Diagram
- **Model:** `44`-element 2-node Timoshenko beam-FEM (exact Cowper hollow-circle shear factor, exact annular `J_p = 0.07787 kg·m²` / `J_d`, `m_rotor = 24.877 kg`, gyroscopic state-space eigensolve over `0–18,000 rpm`).
- **Torsional mode 1:** **`204.8 Hz`** (fixed DE spline) · **`657.4 Hz`** (free-free).
- **Analytical cross-check:** `48 E I / L³ = 59.8 MN/m` on `24.88 kg` gives `~14,800 rpm` bare simply supported — confirms `13,912 rpm` BW whirl independently!
- **Bearing stiffness sweep (`5×10⁷ .. 3×10⁸ N/m` @ `14,040 rpm`):**

| `k_brg` (N/m) | Mode 1 BW @ `0` (rpm) | Mode 1 BW @ `14k` (rpm) | Mode 1 FW @ `14k` (rpm) | Mode 2 BW @ `14k` (rpm) | `>= 18,252`? |
|---:|---:|---:|---:|---:|---|
| `5.0×10⁷` | `12,140` | `11,887` | `12,375` | `27,986` | No |
| `1.0×10⁸` | `13,743` | `13,324` | `14,144` | `36,560` | No |
| **`1.5×10⁸` (nom.)** | **`14,415`** | **`13,907`** | **`14,908`** | **`41,143`** | **No (`1X = 13,912 rpm`)** |
| `2.0×10⁸` | `14,784` | `14,222` | `15,334` | `43,914` | No |
| `3.0×10⁸` | `15,176` | `14,554` | `15,793` | `47,006` | No |

- **`v6.3` Shaft Stiffening Study (`k_brg = 1.5×10⁸ N/m`, evaluated @ `18,252 rpm` spin):**

| Configuration | Core OD / Brg OD (mm) | Bearing Span (mm) | `N_cr1` BW (rpm) | Ratio vs `14,040` | Gate `>= 1.3×` |
|---|---:|---:|---:|---:|---|
| `v6.0` baseline (unchanged CAD) | `44 / 40` | `310.5` | `13,708` | `0.98×` | **FAIL** |
| Compact span only | `44 / 40` | `260.0` | `17,279` | `1.23×` | **FAIL** |
| **`v6.3` Candidate A** | **`50 / 45`** | **`280.0`** | **`18,826`** | **`1.34×`** | **PASS** |
| `v6.3` Candidate B | `54 / 50` | `280.0` | `20,569` | `1.47×` | **PASS** |
| `v6.3` Candidate C (recommended) | `54 / 50` | `260.0` | `22,123` | `1.58×` | **PASS** |

![v6.2 Campbell Rotordynamics Diagram](plots/v6p2_campbell_rotordynamics.png)

---

## 2. 3D End-Winding Inductance & 2-Step Skew / Axial Fringing EM Check

- **3D End-Winding Leakage (`48s/8p`, `5/6` pitch, `N_coil = 3`, `a = 4`, `l_ew = 30 mm`, `R_ew = 91.5 mm`):**
  - Exact 3D Neumann filament integration (`768` segments per end × 2 ends, Rosa solid-equivalent GMD): `L_self = 2.23 µH`, `L_mut = −0.78 µH` → **`L_ew,dq = 3.015 µH`**
  - Analytical Pyrhönen cross-check: `4.882 µH` (`1.62×` conservative analytical upper bound)
  - Impact on frozen `v5.2` `5,280 rpm / 210 kW` point: `L_d,app` **`+3.51%`** (`86.02 → 89.04 µH`), `L_q,app` **`+1.70%`** (`177.08 → 180.09 µH`), open-circuit `+2.72% / +1.12%`, `V_pk`: `229.86 → 234.46 V` (base speed `-1.96%` at `400 V`, `14,040 rpm` FW power est. `-3.39%`). End-winding resistance share = **`28.76%`** (matches `v5.2` `f_end = 29.97%` closely!).
- **3D Magnetostatic Axial End-Fringing (`gmsh` 3D `TetP1` scalar magnetic potential):**
  - **`3,437` nodes**, **`15,306` tets**, direct `spsolve` relative residual **`8.41×10⁻¹⁵`**, runtime `0.27 s`.
  - Extra fringing stack length = **`1.44 mm`/end** → **`+1.37%`** effective flux on `210 mm` stack (`1.0137×`), offsetting the `2`-step `3.75°` skew fundamental factor `cos(7.5°) = 0.9914` (`−0.86%`).
  - Frozen `v5.2` `2D` multi-slice torque ripple attenuation verified: **`32.70% → 2.23%`** (`0.068×` ratio).

---

## 3. Cooling-Jacket Hydraulics, 3D Anisotropic Stator Thermal & `1,800 s` WLTP

### 3a. `50/50` Water-Glycol Cooling-Jacket Hydraulics (`65 °C` inlet, `8 × [18×6 mm]`, `D_h = 9.0 mm`)
Using Petukhov friction + Gnielinski Nusselt with smooth linear transitional blending across `Re ∈ [2300, 4000]` so `h_jacket` increases monotonically:

| Flow (L/min) | `4-par × 2-ser` `v` (m/s) | `Re` | `h_jacket` (W/m²K) | `ΔP` (kPa) | `ΔT` @ `100 kW` (K) | `ΔT` @ `210 kW` (K) | `1-ser × 8-pass` `ΔP` (kPa) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `6.0` | `0.23` | `2,063` | `200` | `0.27` | `5.06` | `12.62` | `17.68` |
| `8.0` | `0.31` | `2,751` | `562` | `0.48` | `3.80` | `9.46` | `29.97` |
| **`10.0` (nom.)** | **`0.39`** | **`3,439`** | **`1,115`** | **`0.80`** | **`3.04`** | **`7.57`** | `45.23` |
| `12.0` | `0.46` | `4,127` | `1,621` | `1.21` | `2.53` | `6.31` | `63.40` |
| `14.0` | `0.54` | `4,815` | `1,919` | `1.60` | `2.17` | `5.41` | `84.44` |

*(If higher `h_jacket ≈ 5,294 W/m²K` is desired, the `1-ser × 8-pass` layout at `10 L/min` achieves it at `45.23 kPa`, still `< 50 kPa`.)*

### 3b. 3D Anisotropic Stator + End-Winding + `Al 6061` Housing Steady Thermal FEA (`100 kW` Cont.)
- **Domain:** `1/192` full-machine symmetry sector (`3.75°` half slot pitch × `147 mm` axial half-length), `1,666` nodes, **`5,831` tets**, direct `spsolve` residual **`6.99×10⁻¹⁴`**.
- **Anisotropic `k` (W/m·K):** Cu slot `[1.45, 250.0]` (homogenized incl. `0.35 mm` Class-H liner), potted EW `[2.5, 180.0]`, CRNO `[28.0, 1.5]`, `Al 6061` `167.0`. Shrink-fit contact resistance **`h_contact = 3,000 W/m²K`** applied in series with `h_jacket = 1,115` → **`h_eff = 813 W/m²K`**.
- **Enclosed air (`h_end = 50 W/m²K`):** slot Cu max **`85.4 °C`**, end-winding max **`91.1 °C`** (`88.9 K` margin below `180 °C` Class-H!), stator Fe mean `79.9 °C`, housing mean `72.4 °C`.
- **Direct oil spray (`h_end = 350 W/m²K`):** end-winding max **`82.4 °C`** (`−8.7 K` cooler than enclosed air).

### 3c. `1,800 s` WLTP Class-3b Representative Thermal Drive Cycle
- **Vehicle:** `1,850 kg`, `C_dA = 0.65 m²`, `C_rr = 0.009`, `R_tire = 0.365 m`, `8.0:1` gearbox (`η_gb = 0.97`). Synthetic Class-3b 4-phase envelope (`23.80 km`, avg `47.6 km/h`, max `131.2 km/h`; no official proprietary CSV bundled).
- **Losses:** True minimum-current **MTPA** lookup from `control/luts/v6p1_dq_maps.json` + live Cu temperature scaling + estimated magnet eddy/bearing/windage losses.
- **Results:** Drive energy **`3.850 kWh`**, regen **`1.206 kWh`**, total motor loss **`0.155 kWh`**, **cycle motor-only efficiency = `96.91%`**, peak `T_w = 68.4 °C`, peak `T_Fe = 67.5 °C`, peak **`T_mag = 72.5 °C`** (**`77.5 K` margin** to `150 °C`!).

![v6.2 1,800 s WLTP Thermal Profile](plots/v6p2_wltp_thermal_profile.png)

---

## 4. Monte Carlo Manufacturing Tolerance Sensitivity (`N = 2,000` LHS)

Latin Hypercube (`scipy.stats.qmc`, `seed = 2026`, truncated `±3σ` normal) anchored to **direct `2D` nonlinear FEM perturbation slopes** (zero guessed exponents):
- `dT/dg = −114.2 Nm/mm` · `dT/dB_r,rel = 0.596` · `dψ_pm/dB_r,rel = 1.665` *(strong nonlinear bridge saturation amplification!)* · `dT/drib = −24.8 Nm/mm` · `dVM/drib = −23.8 MPa/mm`
- `3σ` inputs: `B_r ± 2.5%`, `g = 1.0029 ± 0.0317 mm` (`v6.0` RSS), `k_stk = 0.96 ± 0.01`, `fill = 0.65 ± 0.02`, `σ_y = 550 ± 15 MPa`, `rib ± 0.05 mm`.

| Metric | `P5` | `P50` | `P95` | `μ − 3σ` | `μ + 3σ` |
|---|---:|---:|---:|---:|---:|
| **Peak Skewed Torque @ `5,280 rpm` (Nm)** | `376.90` | `381.05` | `385.30` | `373.30` | `388.84` |
| **Cold `20 °C` UCG `E_ll,pk` @ `14,040 rpm` (V)** | `553.53` | `567.24` | `580.48` | `542.80` | **`591.59`** |
| **`14,040 rpm` Bonded SF vs `550 MPa`** | **`2.19`** | `2.22` | `2.25` | **`2.16`** | `2.28` |
| **Peak Motor-Only Efficiency (%)** | `98.33` | `98.34` | `98.36` | `98.32` | `98.37` |

- **`P(SF_14k >= 2.00) = 100.00%`** across all `2,000` samples.
- **HV safety implication:** Cold `20 °C` `3σ`-upper UCG hits **`591.6 V` peak** at `14,040 rpm`, confirming **`>= 750 V` SiC** + fail-safe ASC hardware is mandatory.

![v6.2 Monte Carlo Sensitivity Distributions](plots/v6p2_monte_carlo_sensitivity.png)

---

## 5. Recommended `v6.3` Engineering Actions
1. **Shaft & bearing upgrade (mandatory before `> 12,000 rpm` spin):** Adopt **`Ø54 mm` core / `Ø50 mm` bearing journals + `260 mm` span** (or `Ø50/Ø45` + `280 mm`) in `v6.3` to lift `N_cr1` from `13,912 rpm` to **`18,826–22,123 rpm`** (`1.34–1.58×`).
2. **Hub torque lock:** Machine `Ø44 H6/r6 (18..50 µm)` (or `H6/p6`) with `DIN 6885` key / axial face pins (cold biaxial hub `SF >= 2.10` + positive torque retention).
3. **Mid-stack skew separator shim:** Insert `0.5–1.0 mm` non-magnetic steel/composite separator between the two `105 mm` skewed sub-stacks.
4. **External 3D FEA / dyno closure:** Confirm with CalculiX/ANSYS full-rotor axial-preload contact FEA and physical modal tap / spin-pit testing.
