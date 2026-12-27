# `v6.0` Engineering Tolerance Stack-Up, Shrink-Fit & Mechanical Sizing

> Grounded strictly in frozen `v5.2` active-core dimensions (`D_so = 232.8 mm`, `D_si = 154.0 mm`, `D_ro = 152.0 mm`, `D_sh = 44.0 mm`, `D_oil = 14.0 mm`, `L_stk = 210.0 mm`, `g = 1.000 mm`), [`cad/v6p0_cad_report.json`](../cad/v6p0_cad_report.json), and [`docs/results_json/v5p2_structural_results.json`](results_json/v5p2_structural_results.json). All calculations performed in Python (`E_CRNO = 200 GPa`, `E_EN24 = 205 GPa`, `α_CRNO = 11.5×10⁻⁶ /K`, `α_EN24 = 12.0×10⁻⁶ /K`, `α_Al6061 = 23.6×10⁻⁶ /K`).

---

## 1. Radial Airgap Stack-Up (`1.000 mm` Nominal at `14,040 rpm`)

Dynamic rotor outer radial growth at `14,040 rpm` is scaled cleanly from `0.6 mm` 2D plane-stress FEA (`0.0297 mm` @ `18,000 rpm` → **`0.0181 mm`** @ `14,040 rpm`).

| Contributor | Mean Radial Shift (mm) | Half-Tolerance `±t` (mm) | Basis / Spec |
|---|---:|---:|---|
| Stator ID `Ø154.0 mm` | `+0.0100` | `±0.0100` | Wire-EDM / grind `H7 (+0.040 / 0)` dia |
| Rotor OD `Ø152.0 mm` | `+0.0190` | `±0.0060` | Cylindrical grind `f6 (−0.025 / −0.050)` dia |
| Housing-to-stator shrink inward contraction | `−0.0080` | `±0.0060` | Light Al-to-CRNO shrink fit |
| Housing bore-to-bearing seat coaxiality | `0.0000` | `±0.0150` | `Ø0.030 mm` GD&T coaxiality / TIR |
| Bearing radial internal clearance (`C3`) | `0.0000` | `±0.0200` | `6208/6008` high-speed `C3` radial play |
| Bearing inner/outer ring runout (`P5`) | `0.0000` | `±0.0100` | ISO Class 5 / ABEC-5 precision |
| Shaft `Ø40` journal to `Ø44` rotor seat TIR | `0.0000` | `±0.0100` | `Ø0.020 mm` TIR between centers |
| Dynamic rotor centrifugal growth (`14,040 rpm`) | `−0.0181` | `±0.0020` | Scaled from `v5.2` FEA (`0.0297 mm @ 18k`) |
| **Net Radial Airgap (`g_nom = 1.0000 mm`)** | **`1.0029 mm`** | **WC `±0.0790` / RSS `±0.0317`** | — |

- **Worst-Case (WC) Airgap @ `14,040 rpm`:** **`[0.9239, 1.0819] mm`** (`>= 0.92 mm` safe mechanical clearance — zero rotor-to-stator rub!).
- **RSS (`3σ`) Airgap @ `14,040 rpm`:** **`[0.9713, 1.0346] mm`** (`±3.2%` of nominal `1.000 mm`).

---

## 2. Shaft-to-Rotor Shrink-Fit (`Ø44.0 mm` CRNO Hub on `Ø44 / Ø14 mm` EN24 Shaft)

Lamé thick-wall concentric-cylinder model (`r_i = 7.0 mm`, `r_b = 22.0 mm`, conservative solid hub rim `r_o = 43.5 mm`, `L = 210.0 mm`, friction `μ = 0.14`):
- **Required contact pressure for `T_pk = 381.07 Nm` at `SF = 2.5`:** **`p_req = 10.66 MPa`** (`T = 2π·μ·p·r_b²·L`).
- **Centrifugal loss at `14,040 rpm`:** `Δu_cent = 2.76 µm` radial (`5.53 µm` diametral).
- **Worst-case hot thermal loss (`150 °C` rotor / `80 °C` oil-cooled shaft, `ΔT = 70 K`):** `Δu_therm = 17.05 µm` radial (`34.10 µm` diametral).
- **Minimum diametral interference for `SF >= 2.5` hot @ `14,040 rpm`:** **`46.4 µm`**.

| ISO 286 Fit (`Ø44`) | Interference Dia (`µm`) | `p_hot,min` @ `14,040 rpm` (MPa) | `T_cap,hot` (Nm) | Torque `SF` | Cold Static Hub Hoop (MPa) | `20 °C` + `14,040 rpm` Hub Hoop (MPa) |
|---|---:|---:|---:|---:|---:|---:|
| `H6 / t6` | `38..70` | `−2.55` (loss of grip) | `0.0` | `0.00` | `181.7` | `271.3` (`SF = 2.03`) |
| `H7 / u6` | `45..86` | `8.42` | `752.9` | `1.98` | `224.0` | `313.6` (`SF = 1.75`) |
| **`H6 / u6` (Selected)** | **`54..86`** | **`22.53`** | **`2,014.2`** | **`5.29`** | **`224.0`** | **`313.6` (`SF = 1.75`)** |

- **Recommended Assembly Process (avoids overheating magnets > `180 °C`):** Shrink **bare lamination stack** first, OR cool hollow EN24 shaft in **LN₂ (`−196 °C`, `−114.0 µm` dia shrinkage)** and warm rotor to `150 °C` (`+65.8 µm` dia expansion) → **`179.8 µm` total thermal slip** (`>= 93.8 µm` clearance over max `86 µm` fit).
- **Open Phase-3 Action:** Perform nonlinear 2D contact FEA of **`H6 / u6` max interference (`86 µm`) + `14,040 rpm` centrifugal stress** (`313.6 MPa` Lamé+FEA superposition, `SF = 1.75` vs `550 MPa` HS CRNO). If `SF >= 2.0` is strictly required for cold maximum-interference overspeed as well, pair `H6 / t6` (`SF = 2.03`) with a low-profile anti-rotation key or axial face-pin torque backup.

---

## 3. Axial Stack-Up & Bearing Thermal Expansion (Fixed DE / Floating NDE)

- **Bearing Arrangement:** **DE `6208-HYB` fixed** (locating shoulder + circlip) · **NDE `6008-HYB` floating** inside `3.0 mm` axial pocket (`±1.5 mm` wave-washer-centered float).
- **Bearing Span (center-to-center):** `L_span = 259.5 − (−51.0) = 310.5 mm`.

| Thermal Condition | `Al 6061-T6` Housing vs `EN24` Shaft `ΔL` (mm) | Margin vs `±1.5 mm` Float | Status |
|---|---:|---:|---|
| Nominal Hot (`Al 110 °C` / `EN24 120 °C`) | **`+0.287 mm`** | `1.213 mm` remaining | **PASS** |
| Extreme Differential (`Al 150 °C` / `EN24 65 °C`) | **`+0.785 mm`** | `0.715 mm` remaining | **PASS** |
| Cold Soak (`−40 °C` uniform) | **`−0.216 mm`** | `1.284 mm` remaining | **PASS** |

*(Note: verify `DE` axial locating shoulder + `NDE` circlip snap-ring tolerances leave `>= ±1.2 mm` clean float after machining stackup.)*

---

## 4. High-Speed Hybrid Ceramic Bearings & EN24 Spline Verification

| Component | Spec / Dimensions | Key Load / Speed Metric | Computed Value | Gate / Limit | Status |
|---|---|---|---:|---:|---|
| **DE Bearing (Fixed)** | `6208-HYB` (`40×80×18 mm`, Si₃N₄) | `n · d_m` @ `14,040 rpm` (`d_m = 60 mm`) | **`842,400 mm·rpm`** | `< 1,000,000` (oil hybrid) | **PASS** |
| DE Bearing Life | `C = 32.5 kN`, assumed `F_r = 2.8 kN` | ISO 281 `L10h` @ `4,000 rpm` cont. | **`6,516 h`** | Verify w/ actual GB helix | Info |
| **NDE Bearing (Float)** | `6008-HYB` (`40×68×15 mm`, Si₃N₄) | `n · d_m` @ `14,040 rpm` (`d_m = 54 mm`) | **`758,160 mm·rpm`** | `< 1,000,000` (oil hybrid) | **PASS** |
| NDE Bearing Life | `C = 17.8 kN`, assumed `F_r = 0.9 kN` | ISO 281 `L10h` @ `4,000 rpm` cont. | **`32,235 h`** | Verify w/ actual load | Info |
| **DE Output Spline** | `DIN 5480 W36×1.5×22` (solid EN24, `d_r = 33.0 mm`) | Torsional shear `τ` @ `381.07 Nm` | **`54.0 MPa` (`SF = 9.09`)** | `SF >= 3.0` (`τ_y = 490.7 MPa`) | **PASS** |
| **Hollow Rotor Seat** | `EN24` `Ø44.0 / Ø14.0 mm` | Torsional shear `τ` @ `381.07 Nm` | **`23.0 MPa` (`SF = 21.32`)** | `SF >= 3.0` | **PASS** |

*(Update bearing `L10h` once final `8.0:1` helical gearbox tooth reaction vectors and axial thrust forces are frozen.)*
