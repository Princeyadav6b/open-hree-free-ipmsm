# Safety Analysis & Design FMEA (`v5.2.1` Active Core — `14,040 rpm` Envelope)

> **Scope:** Active-core engineering DFMEA grounded strictly in verified `v5.2` 2D-FEM, FEMM 4.2, ADI LTspice, and 5-node thermal JSON outputs inside [`docs/results_json/`](results_json/) and [`pareto_study_v5p3/v5p3_rib_swap_screen.json`](../pareto_study_v5p3/v5p3_rib_swap_screen.json). This is **not** an ISO 26262 ASIL safety case or physical dyno certification.

---

## 1. Uncontrolled Generation (UCG) Back-EMF Analysis (`p = 4` Pole Pairs)

Using `E_ph,pk = ω_e · ψ_pm` and `E_ll,pk = √3 · E_ph,pk` with `v5.2` open-circuit flux linkages:
- `150 °C` PM (`scikit-fem` P2 FEM): `ψ_pm = 42.966 mWb`
- `150 °C` PM (`FEMM 4.2` independent check): `ψ_pm = 43.777 mWb` (`+1.89%`)
- `20 °C` cold PM estimate (`Br20 / Br150 = 1 / (1 + α_Br · 130) = 1.17578`): `ψ_pm ≈ 50.519 mWb`

| Rotor Speed (rpm) | `ω_e` (rad/s) | `E_ph,pk` 150 °C (V) | `E_ll,pk` 150 °C `skfem` (V) | `E_ll,rms` 150 °C `skfem` (V) | `E_ll,pk` 150 °C `FEMM` (V) | `E_ll,pk` 20 °C est. (V) | vs `400 V` DC Bus |
|---:|---:|---:|---:|---:|---:|---:|---|
| `5,280` (base) | `2,211.68` | `95.03` | `164.59` | `116.39` | `167.70` | `193.53` | Safe (`< 400 V`) |
| `11,700` (nominal top) | `4,900.88` | `210.57` | `364.72` | `257.90` | `371.61` | **`428.84`** | **Cold UCG > 400 V** |
| **`14,040` (certified overspeed)** | **`5,881.06`** | **`252.69`** | **`437.67`** | **`309.48`** | **`445.93`** | **`514.60`** | **UCG mandatory ASC** |
| `14,798` (`SF = 2.0` bonded) | `6,198.57` | `266.33` | `461.30` | `326.19` | `470.00` | `542.38` | **UCG mandatory ASC** |
| `15,000` (FW sim point) | `6,283.19` | `269.97` | `467.60` | `330.64` | `476.42` | `549.79` | **UCG mandatory ASC** |
| `18,000` (Pareto wall ref.) | `7,539.82` | `323.96` | `561.11` | `396.77` | `571.70` | `659.75` | **UCG mandatory ASC** |

**Exact UCG onset speeds (`E_ll,pk = V_dc`):**
- **`400 V` nominal bus:** `12,832 rpm` (`150 °C` `skfem`) · `12,594 rpm` (`150 °C` `FEMM`) · **`10,913 rpm`** (`20 °C` cold est.)
- **`430 V` peak bus:** `13,794 rpm` (`150 °C` `skfem`) · `13,538 rpm` (`150 °C` `FEMM`) · **`11,732 rpm`** (`20 °C` cold est.)

> **Verdict — Active Short-Circuit (ASC) Protection Is MANDATORY:** At **`14,040 rpm`**, peak line-to-line back-EMF exceeds the `400 V` DC bus by **`+37.7 V` (`150 °C` `skfem`) / `+45.9 V` (`150 °C` `FEMM`) / `+114.6 V` (`20 °C` cold est.)**, and exceeds even `430 V` peak bus in all three cases. If gate drives disable (`PWM-off` / freewheeling rectification) above `~10,900 rpm` cold (`~12,600 rpm` hot), uncontrolled regeneration charges DC-link capacitors and battery pack. Hardware must provide **fail-safe 3-phase ASC** (`>= 750 V`-class SiC recommended for transient margin).  
> **Important LTspice fault-current finding:** While steady-state `15,000 rpm` ASC settles at `id_ss = -419.7 A` (`0.000%` demag vs `0.90·Hcj`) and `1.6 × id_ss = -671.6 A` causes only `0.043%` demag, the synced dq LTspice transient starting from loaded `15,000 rpm` FW current hits **`-838.0 A` peak negative `I_d`** (exceeding `-671.6 A`). **Prototype action:** re-run 2D FEM demagnetization directly at `-838 A` (`150 °C`) before final magnet-grade freeze.

---

## 2. Active-Core Design FMEA Table (`v5.2.1` Baseline)

Severity (`S`), Occurrence (`O`), Detection (`D`) are qualitative preliminary engineering ratings (`1–10`) pending prototype validation (`RPN = S × O × D`).

| ID | Subsystem / Failure Mode | Potential Effect | Quantitative `v5.2` Basis | Mitigation / Control (Design & Verification) | S | O | D | RPN | Status |
|---|---|---|---|---|---:|---:|---:|---:|---|
| **FM-01** | **Rotor overspeed burst** (`> 14,040 rpm`) | Yielding of L1 inter-rib / L2 d-rib, catastrophic rotor/housing liberation | `14,040 rpm`: `247.6 MPa` bonded (`SF = 2.22`), `273.9 MPa` split (`SF = 2.01`) on `550 MPa` steel. `18,000 rpm`: `406.9 MPa` (`SF = 1.35`, `v5.3` Pareto wall). Total 1-pole magnet radial load = `65.90 kN` @ `14,040 rpm` (`108.32 kN` @ `18k`). | Lock inverter/MCU overspeed trip at `<= 14,040 rpm` (`8.0:1` GB, `11,700 rpm` nominal); enforce `>= 550 MPa` HS CRNO incoming cert; wire-EDM prototype `r = 2.0 mm` fillets; dual-channel resolver/speed plausibility; spin-burst containment test prior to vehicle release. | 10 | 2 | 2 | 40 | Open (HW spin test) |
| **FM-02** | **150 °C irreversible demagnetization** (HREE-free `0% Ce` NdPrFeB) | Permanent torque/power loss, degraded back-EMF balance | `Hcj(150 °C) = 726.25 kA/m`, `0.90·Hcj = 653.63 kA/m`. `0.6 mm` FEM demag area vs `0.90·Hcj`: loaded `5,280 rpm` = `0.051%` (`min H = -768.6`, `p01 = -460.8 kA/m`), `15k` ASC = `0.000%`, `1.6×id_ss` (`-671.6 A`) = `0.043%`. **Gap:** LTspice loaded-to-ASC swing = `-838.0 A`. | Cap continuous/transient `T_mag <= 150 °C` via NTC/observer; verify coupon `Hcj(150 °C) >= 726 kA/m`; run follow-on 2D FEM demag check at `-838 A` + `160 °C` margin; use axial magnet segmentation (`>= 4–6` pcs) to suppress eddy heating. | 8 | 3 | 3 | 72 | Open (`-838 A` check) |
| **FM-03** | **Magnet adhesive shear / debonding** (`0.20 mm/side` bondline) | Magnet shift/impact against cavity end, switch from bonded (`247.6 MPa`) to split-end (`273.9 MPa`) load | Single L1 sub-magnet (`8.5 × 6.0 × 210 mm`) generates `~11.5 kN` radial load (`~6.42 MPa` nominal outer-wall pressure) @ `14,040 rpm`. Even full unbonded split load still keeps `SF = 2.01 >= 2.00` @ `14,040 rpm`. | High-Tg (`>= 180 °C`) structural epoxy vacuum-cured with controlled `0.20 mm/side` bondline; design outer ribs for **unbonded** split-end case (`SF = 2.01` @ `14,040 rpm`); thermal-shock + spin cycling coupon shear tests. | 7 | 3 | 4 | 84 | Open (coupon test) |
| **FM-04** | **Uncontrolled Generation (UCG)** (inverter fault / PWM-off at speed) | DC-link overvoltage, SiC/capacitor breakdown, BMS contactor arc or abrupt braking | `E_ll,pk` @ `14,040 rpm` = `437.7 V` (`150 °C` `skfem`), `445.9 V` (`150 °C` `FEMM`), `514.6 V` (`20 °C` est.) — exceeds `400 V` DC bus above `10,913 rpm` (cold) / `12,594 rpm` (hot). | Hardware-autonomous **fail-safe 3-phase ASC** on gate-driver fault/UVLO above UCG onset; `>= 650–750 V`-class SiC + active clamp/crowbar; verify HV contactor opening interlock and brake-torque stability in HIL. | 9 | 3 | 2 | 54 | Open (HIL / dyno) |
| **FM-05** | **Coolant loss / thermal runaway** (jacket glycol or `14 mm` shaft oil loss) | Winding insulation degradation (`> 180 °C`), magnet demagnetization (`> 150 °C`) | Normal (`air h=50`): `100 kW` SS `Tw=86.1 °C, Tm=77.5 °C`; `30 s 210 kW` `Tw=96.4 °C, Tm=78.4 °C`. **Worst-case adiabatic Cu rise** (`12.427 kg × 385 J/kg·K`): **`0.76 °C/s`** @ `210 kW` (`3,621 W` Cu → `96.4 → 180 °C` in `~110 s`), **`0.28 °C/s`** @ `100 kW` (`1,354 W` Cu → `86.1 → 180 °C` in `~332 s`). | Redundant stator RTD/NTCs (`>= 2` phases), jacket flow/pressure sensor + inlet/outlet ΔT monitor, derate at `Tw > 150 °C` / shutdown at `175 °C` (`Tm` model limit `140 °C`); verify rotor thermal transient after oil-loss in 3D CHT/dyno. | 8 | 2 | 2 | 32 | Open (3D CHT / dyno) |
| **FM-06** | **HV insulation breakdown / partial discharge / creepage & clearance** | Phase-to-phase or phase-to-ground arc, HV chassis hazard | `400 V` nom / `430 V` peak LFP bus (`>= 750 V` SiC switching `dV/dt`, worst-case cold UCG `514.6 V pk` @ `14,040 rpm`). `0.35 mm` Class-H Nomex/Kapton slot liner (`k = 0.25 W/m·K`). | Size solid slot liner + phase separator paper for Class-H (`180 °C`), PDIV `> 2×` peak switching voltage; follow **IEC 60664-1** (Pollution Degree 2–3, OVC II–III, Material Group I–II) and **AIS-038 (Rev. 2) / ISO 6469-3** reinforced creepage/clearance for `<= 430 V` DC (+ transient margin) in end-windings, bus rings, and terminal box; 100% routine hipot + surge test. | 10 | 2 | 2 | 40 | Open (housing & hipot) |
| **FM-07** | **2-step axial skew assembly / clocking error** (`3.75°` mech) | Return of `32.7%` unskewed slot ripple, elevated NVH & torque-sensor noise | Correct `±1.875°` two-stack clocking cuts `5,280 rpm` ripple `32.70% → 2.23%` (`4,000 rpm`: `34.86% → 3.15%`). | Keyway/pin-indexed rotor core sub-stacks (`±0.1°` clocking fixture tolerance); verify back-EMF harmonic THD on EOL spin bench. | 4 | 2 | 2 | 16 | Open (prototype tooling) |
| **FM-08** | **Hollow shaft unbalance / rotary oil-seal leak** (`14 mm` bore) | Bearing wear, oil ingress into airgap/windings, vibration | `44 mm` OD / `14 mm` ID oil shaft, `2 L/min` `65 °C` oil, `14,040 rpm` overspeed. | Dynamic balance to **`ISO 1940 G2.5` at `14,040 rpm`**; double-lip/PTFE rotary union seal + weep drain cavity; pressure-decay leak test before spin test. | 6 | 3 | 3 | 54 | Open (mechanical CAD) |

---

## 3. Mandatory Pre-Prototype Engineering Actions (Priority Order)
1. Run 2D nonlinear FEM demagnetization check at the LTspice transient peak **`I_d = -838 A`** (`150 °C` & `160 °C` sensitivity).
2. Complete **hardware ASC + HV SiC voltage rating** (`>= 750 V`) design covering `514.6 V` cold `E_ll,pk` @ `14,040 rpm`.
3. Define **IEC 60664-1 / AIS-038 (Rev. 2)** creepage & clearance drawings once the outer housing, bus rings, and HV terminal box CAD are frozen.
4. Execute **wire-EDM rotor prototype**, high-Tg epoxy shear coupon tests, VPI/hipot testing, `G2.5` balancing, and spin-burst qualification.
