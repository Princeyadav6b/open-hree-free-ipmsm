# Safety Analysis & Design FMEA (`v6.2` Synced — `14,040 rpm` Active Core + Mechanical)

> **Scope:** Engineering DFMEA grounded strictly in verified `v5.2` 2D-FEM, FEMM 4.2, ADI LTspice, `v6.1` nonlinear `20 °C` FEM & `-838 A` demag check, and `v6.2` 3D multiphysics/rotordynamics JSON outputs inside [`docs/results_json/`](results_json/) and [`pareto_study_v5p3/v5p3_rib_swap_screen.json`](../pareto_study_v5p3/v5p3_rib_swap_screen.json). This is **not** an ISO 26262 ASIL safety case or physical dyno certification.

---

## 1. Uncontrolled Generation (UCG) Back-EMF Analysis (`p = 4` Pole Pairs)

Using `E_ph,pk = ω_e · ψ_pm` and `E_ll,pk = √3 · E_ph,pk` with `v5.2` / `v6.1` nonlinear `0.6 mm` FEM open-circuit flux linkages:
- `150 °C` PM (`scikit-fem` P2 FEM): `ψ_pm = 42.966 mWb`
- `150 °C` PM (`FEMM 4.2` independent check): `ψ_pm = 43.777 mWb` (`+1.89%`)
- **`20 °C` cold PM (`v6.1` nonlinear `0.6 mm` FEM):** **`ψ_pm = 55.682 mWb`** *(higher than the old linear `50.519 mWb` estimate due to saturated rotor bridges releasing more flux at cold `B_r = 1.42 T`!)*

| Rotor Speed (rpm) | `ω_e` (rad/s) | `E_ph,pk` 150 °C (V) | `E_ll,pk` 150 °C `skfem` (V) | `E_ll,rms` 150 °C `skfem` (V) | `E_ll,pk` 150 °C `FEMM` (V) | **`E_ll,pk` 20 °C NL FEM (V)** | vs `400 V` DC Bus |
|---:|---:|---:|---:|---:|---:|---:|---|
| `5,280` (base) | `2,211.68` | `95.03` | `164.59` | `116.39` | `167.70` | `213.30` | Safe (`< 400 V`) |
| `9,901` (cold UCG onset) | `4,147.32` | `178.19` | `308.64` | `218.24` | `314.47` | **`399.98`** | **Cold UCG threshold** |
| `11,700` (nominal top) | `4,900.88` | `210.57` | `364.72` | `257.90` | `371.61` | **`472.66`** | **Cold UCG > 400 V** |
| **`14,040` (certified overspeed)** | **`5,881.06`** | **`252.69`** | **`437.67`** | **`309.48`** | **`445.93`** | **`567.19`** (`3σ: 591.6`) | **UCG mandatory ASC** |
| `14,798` (`SF = 2.0` bonded) | `6,198.57` | `266.33` | `461.30` | `326.19` | `470.00` | `597.81` | **UCG mandatory ASC** |
| `15,000` (FW sim point) | `6,283.19` | `269.97` | `467.60` | `330.64` | `476.42` | `605.97` | **UCG mandatory ASC** |
| `18,000` (Pareto wall ref.) | `7,539.82` | `323.96` | `561.11` | `396.77` | `571.70` | `727.17` | **UCG mandatory ASC** |

**Exact UCG onset speeds (`E_ll,pk = V_dc`):**
- **`400 V` nominal bus:** `12,832 rpm` (`150 °C` `skfem`) · `12,594 rpm` (`150 °C` `FEMM`) · **`9,901 rpm`** (`20 °C` nonlinear `0.6 mm` FEM)
- **`430 V` peak bus:** `13,794 rpm` (`150 °C` `skfem`) · `13,538 rpm` (`150 °C` `FEMM`) · **`10,644 rpm`** (`20 °C` nonlinear `0.6 mm` FEM)

> **Verdict — Active Short-Circuit (ASC) Protection Is MANDATORY & DEMAG-SAFE:** At **`14,040 rpm`**, peak line-to-line back-EMF exceeds the `400 V` DC bus by **`+37.7 V` (`150 °C` `skfem`) / `+45.9 V` (`150 °C` `FEMM`) / `+167.2 V` (`20 °C` nonlinear FEM; `3σ` Monte Carlo high = `591.6 V`!)**. Hardware must provide **fail-safe 3-phase ASC** using **`>= 750 V`-class SiC** (conservative transient margin).  
> **CLOSED `-838.0 A` LTspice Fault-Current Check (`v6.1`):** Direct `0.6 mm` nonlinear FEM at `150 °C`, `I_d = -838.0 A` gave **`0.043%` demag vs `H_cj`** and **`0.098%` vs `0.90·H_cj`** (`< 0.5%` gate; `min H_par = -813.5 kA/m`, `p01 = -522.0 kA/m`). Steady-state `150 °C` (`-419.7 A`) and `20 °C` (`-569.0 A`) ASC give **`0.000%` demag**. **Status: ASC DEMAG-SAFE.**

---

## 2. Active-Core Design FMEA Table (`v5.2.1` Baseline)

Severity (`S`), Occurrence (`O`), Detection (`D`) are qualitative preliminary engineering ratings (`1–10`) pending prototype validation (`RPN = S × O × D`).

| ID | Subsystem / Failure Mode | Potential Effect | Quantitative `v5.2` Basis | Mitigation / Control (Design & Verification) | S | O | D | RPN | Status |
|---|---|---|---|---|---:|---:|---:|---:|---|
| **FM-01** | **Rotor overspeed burst** (`> 14,040 rpm`) | Yielding of L1 inter-rib / L2 d-rib, catastrophic rotor/housing liberation | `14,040 rpm`: `247.6 MPa` bonded (`SF = 2.22`), `273.9 MPa` split (`SF = 2.01`) on `550 MPa` steel. `18,000 rpm`: `406.9 MPa` (`SF = 1.35`, `v5.3` Pareto wall). Total 1-pole magnet radial load = `65.90 kN` @ `14,040 rpm` (`108.32 kN` @ `18k`). | Lock inverter/MCU overspeed trip at `<= 14,040 rpm` (`8.0:1` GB, `11,700 rpm` nominal); enforce `>= 550 MPa` HS CRNO incoming cert; wire-EDM prototype `r = 2.0 mm` fillets; dual-channel resolver/speed plausibility; spin-burst containment test prior to vehicle release. | 10 | 2 | 2 | 40 | Open (HW spin test) |
| **FM-02** | **150 °C irreversible demagnetization** (HREE-free `0% Ce` NdPrFeB) | Permanent torque/power loss, degraded back-EMF balance | `Hcj(150 °C) = 726.25 kA/m`, `0.90·Hcj = 653.63 kA/m`. `0.6 mm` FEM demag area vs `0.90·Hcj`: loaded `5,280 rpm` = `0.051%`, `15k` ASC = `0.000%`, `1.6×id_ss` = `0.043%`, **`v6.1` `-838.0 A` LTspice peak = `0.098%`** (`0.043%` vs `Hcj`, `< 0.5%` gate). | Cap `T_mag <= 150 °C` via NTC/observer; verify coupon `Hcj(150 °C) >= 726 kA/m` (+`160 °C` thermal margin coupon); use axial magnet segmentation (`>= 4–6` pcs) to suppress eddy heating. | 8 | 2 | 3 | 48 | **Digital CLOSED (coupon pending)** |
| **FM-03** | **Magnet adhesive shear / debonding** (`0.20 mm/side` bondline) | Magnet shift/impact against cavity end, switch from bonded (`247.6 MPa`) to split-end (`273.9 MPa`) load | Single L1 sub-magnet (`8.5 × 6.0 × 210 mm`) generates `~11.5 kN` radial load (`~6.42 MPa` nominal outer-wall pressure) @ `14,040 rpm`. Even full unbonded split load still keeps `SF = 2.01 >= 2.00` @ `14,040 rpm`. | High-Tg (`>= 180 °C`) structural epoxy vacuum-cured with controlled `0.20 mm/side` bondline; design outer ribs for **unbonded** split-end case (`SF = 2.01` @ `14,040 rpm`); thermal-shock + spin cycling coupon shear tests. | 7 | 3 | 4 | 84 | Open (coupon test) |
| **FM-04** | **Uncontrolled Generation (UCG)** (inverter fault / PWM-off at speed) | DC-link overvoltage, SiC/capacitor breakdown, BMS contactor arc or abrupt braking | `E_ll,pk` @ `14,040 rpm` = `437.7 V` (`150 °C` `skfem`), `445.9 V` (`150 °C` `FEMM`), **`567.2 V`** (`20 °C` NL FEM; **`3σ = 591.6 V`**) — exceeds `400 V` DC bus above **`9,901 rpm`** (cold NL) / `12,594 rpm` (hot). | Hardware-autonomous **fail-safe 3-phase ASC** (verified demag-safe @ `-838 A`) on gate-driver fault/UVLO; **`>= 750 V`-class SiC** + active clamp/crowbar; verify HV contactor opening interlock and brake-torque stability in HIL. | 9 | 3 | 2 | 54 | Open (HIL / dyno) |
| **FM-05** | **Coolant loss / thermal runaway** (jacket glycol or `14 mm` shaft oil loss) | Winding insulation degradation (`> 180 °C`), magnet demagnetization (`> 150 °C`) | Normal (`air h=50`): `100 kW` SS `Tw=86.1 °C, Tm=77.5 °C`; `30 s 210 kW` `Tw=96.4 °C, Tm=78.4 °C`; `v6.2` 3D stator FEA `91.1 °C` end-Cu; WLTP `1,800 s` `Tw=68.4 °C, Tm=72.5 °C`. **Adiabatic Cu rise**: **`0.76 °C/s`** @ `210 kW`, **`0.28 °C/s`** @ `100 kW`. | Redundant stator RTD/NTCs (`>= 2` phases), jacket flow/pressure sensor + inlet/outlet ΔT monitor, derate at `Tw > 150 °C` / shutdown at `175 °C` (`Tm` model limit `140 °C`); verify rotor thermal transient after oil-loss in 3D CHT/dyno. | 8 | 2 | 2 | 32 | Open (3D CHT / dyno) |
| **FM-06** | **HV insulation breakdown / partial discharge / creepage & clearance** | Phase-to-phase or phase-to-ground arc, HV chassis hazard | `400 V` nom / `430 V` peak LFP bus (`>= 750 V` SiC switching `dV/dt`, worst-case cold UCG **`591.6 V` `3σ` pk** @ `14,040 rpm`). `0.35 mm` Class-H Nomex/Kapton slot liner (`k = 0.25 W/m·K`). | Size solid slot liner + phase separator paper for Class-H (`180 °C`), PDIV `> 2×` peak switching voltage; follow **IEC 60664-1** (Pollution Degree 2–3, OVC II–III, Material Group I–II) and **AIS-038 (Rev. 2) / ISO 6469-3** reinforced creepage/clearance for `<= 430 V` DC (+ transient margin) in end-windings, bus rings, and terminal box; 100% routine hipot + surge test. | 10 | 2 | 2 | 40 | Open (housing & hipot) |
| **FM-07** | **2-step axial skew assembly / clocking error** (`3.75°` mech) | Return of `32.7%` unskewed slot ripple, elevated NVH & torque-sensor noise | Correct `±1.875°` two-stack clocking cuts `5,280 rpm` ripple `32.70% → 2.23%` (`4,000 rpm`: `34.86% → 3.15%`). | Keyway/pin-indexed rotor core sub-stacks (`±0.1°` clocking fixture tolerance) + **mid-stack non-magnetic separator shim (`v6.2`)**; verify back-EMF harmonic THD on EOL spin bench. | 4 | 2 | 2 | 16 | Open (prototype tooling) |
| **FM-08** | **Hollow shaft unbalance / rotary oil-seal leak** (`14 mm` bore) | Bearing wear, oil ingress into airgap/windings, vibration | `44 mm` OD / `14 mm` ID oil shaft, `2 L/min` `65 °C` oil, `14,040 rpm` overspeed. | Dynamic balance to **`ISO 1940 G2.5` at `14,040 rpm`**; double-lip/PTFE rotary union seal + weep drain cavity; pressure-decay leak test before spin test. | 6 | 3 | 3 | 54 | Open (mechanical CAD) |
| **FM-09** | **Lateral critical speed whirl (`v6.0` shaft)** & **cold hub shrink-fit yield** | Synchronous 1X resonance @ `13,912 rpm`, shaft whirl; biaxial hub yielding (`393.4 MPa` @ `H6/u6`; `681.6 MPa` @ keyway) | `v6.2` baseline (`v6.0`, `310.5 mm` span): `N_cr1 = 13,912 rpm` (`0.99×`). **`v6.3` Step A (`239.5 mm` recessed span, frozen `Ø44.0 mm` bore):** **`N_cr1 = 18,933 rpm` (`1.35× 14,040 rpm` >= `1.30×`)**, torsional `230.6 Hz`; **`H6/r6` + `8× Ø5.0 mm` `DIN 6325` q-axis pins** (`10.99 mm` clear to L2): hub VM = **`260.6 MPa` (`SF = 2.11`)**, pin shear `SF = 10.38` (1-end), CRNO brg `SF = 42.14`; `1.0 mm SS 304` mid-stack shim eliminates bonded skew-step corner spike. | Implemented in `v6.3` CAD (`cad/v6p3_mechanical_packaging.step`, `0.000000 mm³` / `63` pairs), `v6p3_rotor_lamination_8pole_doubleV.dxf`, and `ASSEMBLY_AND_TEST_MANUAL_V6P3.md`. Verify with modal tap & unenergized `14,040 rpm` spin test. *(Step B `Ø50/Ø45` retained as backup if gearbox `k_brg <= 1.0×10⁸ N/m`.)* | 9 | 4 | 2 | 18 | **CLOSED (PASS — digital)** |

---

## 3. Mandatory Pre-Prototype Engineering Actions (Priority Order)
1. ~~Execute `v6.3` shaft & hub revision (`FM-09`)~~ — **CLOSED digitally in `v6.3`** (Step A `239.5 mm` span → `18,933 rpm`, `H6/r6` + `8× Ø5` `DIN 6325` pins → `SF_hub = 2.11`, `1.0 mm SS 304` shim, `0.000 mm³` / `63` pairs).
2. Complete **hardware ASC + HV SiC voltage rating** (`>= 750 V`) design covering **`567.2 V` nominal / `591.6 V` `3σ`** cold `E_ll,pk` @ `14,040 rpm` (demag at `-838 A` digitally closed at `0.098%`).
3. Define **IEC 60664-1 / AIS-038 (Rev. 2)** creepage & clearance drawings on the `v6.3` housing, bus rings, and HV terminal box CAD.
4. Execute prototype build & commissioning per [`docs/ASSEMBLY_AND_TEST_MANUAL_V6P3.md`](ASSEMBLY_AND_TEST_MANUAL_V6P3.md) (`150 °C` magnet coupon, high-Tg epoxy shear, VPI/hipot, `2.5 bar` hydrostatic, `G2.5` balancing, `14,040 rpm` containment spin, `400 V` dyno + ASC test).
