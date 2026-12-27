# Assembly, Inspection & Commissioning Manual (`v6.3` Turnkey Reference)

> **Scope:** Workshop build, QA, electrical-safety, and commissioning SOP for the **`v6.3` HREE-Free `210 kW / 380 Nm` EV Traction IPMSM** (frozen `v5.2` active core + `v6.3` Step A recessed bearings, `H6/r6` + `8× Ø5.0 mm` `DIN 6325` dowel pin lock, and `1.0 mm` `SS 304` mid-stack skew separator shim). **Always execute inside an EHS-approved HV / spin-containment facility.**

---

## 1. Incoming Quality Assurance (IQA) Checklist

| Part / Lot | Acceptance Criterion | Inspection Method / Instrument | Record / Gate |
|---|---|---|---|
| **Stator & Rotor Laminations** (`0.27 mm` HS CRNO, `3.0–3.2 wt% Si`) | Wire-EDM/stamping burr **`< 0.02 mm`**; thickness `0.27 ± 0.015 mm`; coating resistance per **ASTM A717 / IEC 60404-11** (C5/C6 varnish intact); mill cert **`σ_y >= 550 MPa`** (rotor critical!) | Optical micrometer, digital micrometer (10-point), Franklin tester, mill cert review | Hold lot if `σ_y < 550 MPa` |
| **Rotor Pocket Fillets & Pin Holes** | `r = 2.0 ± 0.05 mm` circular fillets (no EDM recast cracks); `8× Ø5.0 H7` dowel holes @ `PCD Ø73.0 ± 0.02 mm` (`22.5° + k·45°` q-axis); `Ø44.0 H6` bore (`+0.016 / 0 mm`) | CMM / optical comparator, calibrated go/no-go pin gauges | **100% inspection** on prototypes |
| **HREE-Free Nd-Pr Magnets** (`48` pcs equiv., Zero Dy/Tb) | `0.75 mm × 45°` chamfer intact, zero chipping/delamination; `B_r(20 °C) = 1.42 T ± 2.5%`, `H_cj(20 °C) >= 1,750 kA/m`, **`H_cj(150 °C) >= 726 kA/m`** | Helmholtz coil fluxmeter + hysteresigraph coupon (**1 sample per sintering batch**); visual magnifier | Quarantine batch if `H_cj(150 °C) < 726 kA/m` |
| **Hollow `EN24` Rotor Shaft** (`L = 386.0 mm`) | `Ø44.0 r6 (+0.034 / +0.050 mm)` rotor seat; `Ø40` bearing journals **`TIR < 0.005 mm`** (`5 µm`) between centers; `DIN 5480 W36×1.5×22` spline gauge pass; `Ø14 mm` oil bore clean & debris-free; `6× Ø3.5 mm` radial jets deburred | V-block dial indicator / CMM, spline ring gauge, borescope, ultrasonic NDT (batch) | Mandatory borescope sign-off |
| **`Al 6061-T6` Housing & Recessed End-Bells** | Stator bore `Ø232.8 H7`, end-bell spigot-to-bearing-bore **coaxiality `<= Ø0.030 mm`**, cooling channels pressure-clean & zero machining chips, `4×` EPDM O-ring groove finish `Ra <= 1.6 µm` | CMM, borescope, profilometer | Zero debris pre-shrink |
| **Hybrid Bearings (`6208-HYB`, `6008-HYB`)** | Genuine `Si₃N₄` ceramic ball grade, `C3` radial clearance, `P5` precision, sealed packaging intact until assembly | Cert of conformance + visual spin | Keep sealed (cleanroom bench) |

---

## 2. Two-Step `3.75°` Skew Rotor Stacking & `SS 304` Shim Alignment

1. **Stacking mandrel:** Mount Step 1 (`105.0 mm`, `~373` laminations at `k_stk = 0.96`) on a hardened **`Ø44.0 g6` stacking mandrel** using `2` dummy indexing pins (`Ø4.98 mm`) through q-axis holes at `22.5°` and `202.5°`.
2. **Preload & laser-tack Step 1:** Compress uniformly to `2.5–3.5 MPa` axial clamping pressure; verify stack height `105.0 ± 0.3 mm` and perpendicularity `<= 0.03 mm` to bore. Apply `8` shallow exterior laser-tack welds (or interlock dimples) **strictly on the outer q-axis ribs**, avoiding magnet pockets and bridge roots.
3. **Mid-stack separator shim:** Place the **`1.0 mm` non-magnetic `SS 304` separator shim** (`Ø150.0 / Ø44.0 mm`) flat on Step 1 — verify `1.0 mm` radial recess inside `Ø152.0 mm` rotor OD so it never contacts the airgap.
4. **Clock Step 2 by exact `+3.75°` mechanical:** Use the dual-index stacking plate (`+3.75° ± 0.1°` angular vernier / CNC-dowelled fixture) to stack Step 2 (`105.0 mm`), compress, measure total height **`211.0 ± 0.5 mm`** (`105 + 1 + 105 mm`), and tack q-axis outer ribs. Record measured skew angle with CMM (`3.75° ± 0.10°`).

---

## 3. `H6/r6` Thermal/LN₂ Shrink-Fit & Keyless `DIN 6325` Pin Lock

> **Critical safety note:** Never heat assembled magnet-loaded rotors above **`180 °C`**. Perform shaft shrink-fit **before** magnet insertion (recommended) or use **LN₂ shaft cooling**.

1. **Verify fit pair:** Measure actual rotor bore (`Ø44.000..44.016 mm`) and shaft seat (`Ø44.034..44.050 mm`); confirm **diametral interference `δ ∈ [18, 50] µm`** (`H6/r6`). Degrease both surfaces with acetone/IPA.
2. **Thermal slip check:** Cool hollow `EN24` shaft in **LN₂ (`−196 °C`, `−114 µm` dia shrinkage)** and/or warm bare rotor stack to **`150 °C`** (`+66 µm` dia expansion) → **`~180 µm` total diametral clearance** (`>= 130 µm` slip margin over `50 µm` max interference!).
3. **Rapid seated press:** Slide shaft up to the **integral DE `Ø84 × 6 mm` torque flange** (`Z = −6.5 to −0.5 mm`), aligning the `8× Ø5.0 mm` flange dowel holes with Step 1's q-axis pinholes using temporary guide pins. Hold `>= 5 kN` axial seating force until temperatures equalize (`>= 30 min`).
4. **Install torque-lock pins & NDE collar:** Drive **`8× Ø5.0 × 26 mm` `DIN 6325` (`100Cr6`)** hardened dowel pins into the DE flange (`6 mm` flange + `20 mm` Step 1). Slide the **NDE `Ø84 × 6 mm` `EN24` torque collar** (`+3.75°` clocked!) onto `Z = 210.5..216.5 mm`, drive the second **`8× Ø5.0 × 26 mm` `DIN 6325`** pins into Step 2 (`20 mm` Step 2 + `6 mm` collar), and torque the **`KM8` / `M40×1.5` bearing locknut** (or snap-ring spacer) to preload the collar cleanly.

---

## 4. Magnet Insertion, Polarity Audit & High-`T_g` Epoxy Cure

1. **Pre-sort & mask:** Pre-assemble axial magnet segments (`4–6` pcs per `210 mm` length recommended for eddy loss suppression). Mask rotor OD lightly with Kapton tape; use **non-magnetic brass/PEEK pusher tools** and wear ANSI impact goggles + pinch-hazard gloves.
2. **Bondline & insertion:** Apply vacuum-degassed **high-`T_g` (`>= 180 °C`) structural epoxy** thinly inside each cavity (target **`0.20 mm/side` radial/tangential clearance** — `0.75 mm` corner chamfers prevent epoxy wipe-out and rib scratching). Slide magnets cleanly into place keeping alternating **`N–S–N–S–N–S–N–S`** pole orientation across all 8 poles (both Layer 1 and Layer 2 of a pole share radial polarity!).
3. **100% Polarity Verification:** Scan the rotor OD with a calibrated **digital Gaussmeter / magnetic-flux viewing film** over all 48 magnet segments across both Step 1 and Step 2; sign off **8 alternating poles** with **`3.75°` angular step** visibly offset.
4. **Cure:** Vacuum-bag or oven-cure per epoxy TDS (e.g., `120–150 °C` ramp/soak; never exceed magnet `T_max`). Wipe excess squeeze-out flush below `Ø152.0 mm` OD and finish-grind rotor OD to **`Ø152.0 f6 (−0.025 / −0.050 mm)`** if required for TIR `<= 0.02 mm`.

---

## 5. Stator Winding, NTC Placement, VPI & Housing Shrink-Fit

1. **Slot insulation:** Insert **`0.35 mm` Class-H Nomex/Kapton slot liners** into all `48` slots (`+3 mm` axial cuff overhang at both ends).
2. **Winding (`48s/8p`, double-layer, `5/6` pitch, `4` parallel paths):** Wind `48` coils (`N_coil = 3`, `5`-slot span, `fill = 0.65`, `end_copper_extra = 30.0 mm/side`) per verified `v5_common.py` table (`k_w1 = 0.933013`). Insert Class-H phase-separator papers between differing phases in every slot and end-turn bundle.
3. **Bus rings & sensors:** Braze/TIG-terminate the `4` rotationally symmetric parallel paths per phase (`N_series = 12`) onto insulated copper bus rings leading to the top `3× M10` ETP Cu studs. Embed **`>= 2` redundant `PT1000`/NTC Class-H sensors** (1 per phase in hot end-winding + 1 spare) before lacing.
4. **VPI & cure:** Perform **vacuum-pressure impregnation (VPI)** using Class-H (`>= 180 °C`) resin, drain, and oven-cure. Verify stator OD clean & burr-free.
5. **Housing shrink-fit:** Install **`4×` EPDM O-rings** into inner-housing grooves and slide the outer cooling jacket sleeve over with silicone grease. Heat the `Al 6061-T6` inner housing uniformly to **`110–130 °C`**, drop in the room-temp stator aligning top leads with the HV box aperture, and hold seated until cooled. Confirm stator-to-housing radial TIR `<= 0.03 mm`.

---

## 6. Bearings, Seals, Resolver Alignment & `G2.5` Balancing

1. **Dynamic balancing BEFORE final close-up:** Mount the finished rotor-shaft assembly (with bearings/collars/resolver target hub!) on a hard-bearing dynamic balancer. Balance in **two planes** (DE & NDE `EN24` flange faces — **never drill into magnets or rotor ribs!**) to **`ISO 1940-1 G2.5` @ `14,040 rpm`**. Record residual g·mm imbalance.
2. **Bearings & seals:** Press/thermally mount **`6208-HYB`** (DE fixed, `Z = −24.5..−6.5 mm`, `80–100 °C` induction heater) and **`6008-HYB`** (NDE floating, `Z = 216.5..231.5 mm`). Install **PTFE `40×55×8 mm` DE lip seal** (light film of ATF on lip).
3. **Close end-bells:** Bolt DE & NDE recessed end-bells (`12× M8` Class `10.9` SHCS each side, star pattern, `25 Nm` + Loctite `243` blue). Verify smooth manual shaft rotation (zero end-winding or shim rub; confirm `±1.5 mm` NDE wave-washer float before tightening resolver housing).
4. **Resolver & rotary oil union:** Mount VR resolver stator (`Z = 262..286 mm`), set rough mechanical zero aligned to `d`-axis (confirm exact electrical offset during `48 V` commissioning spin below), and install NDE rotary oil union (`Z = 286..308 mm`) feeding `Ø14 mm` shaft bore.

---

## 7. Electrical Safety, Pressure Testing & Commissioning SOP

| # | Test / Commissioning Step | Procedure & Spec | Pass Criterion |
|---:|---|---|---|
| **1** | **Winding R & L Balance** | 4-wire Kelvin micro-ohmmeter (`R_ph @ 20 °C`) + LCR meter (`1 kHz`, `L_d / L_q` vs rotor angle) | Phase-to-phase **`R` & `L` imbalance `< 2.0%`**; record `R_20C` & `L_d / L_q` |
| **2** | **Insulation Resistance (Megger)** | `1,000 V` DC for `60 s`, Phase U/V/W → Chassis (`Al` housing grounded) | **`>= 100 MΩ`** (new dry Class-H winding; **PI `>= 2.0`**) |
| **3** | **HV Hipot (IEC 60034-1 / AIS-038)** | `2·U_dc + 1,000 V` (`= 1,860 V` rms for `430 V` peak bus, or `2,200 V` rms reinforced target) AC `50 Hz`, `60 s`, ramp `500 V/s` | Zero flashover / breakdown, leakage **`< 5 mA`** |
| **4** | **Cooling-Jacket Hydrostatic Test** | Fill `50/50` water-glycol, vent air, pressurize to **`2.5 bar` gauge (`250 kPa`, `> 30×` nominal `0.8 kPa` `ΔP`)** for `30 min`; separately pressure-decay test `Ø14` oil union (`2.0 bar`, `15 min`) | **Zero visible weeping, `ΔP < 0.05 bar` drop** |
| **5** | **Containment Spin-Test (Unenergized)** | Motor-driven spin rig inside **steel containment bunker**; ramp `2k → 6k → 10k → 11.7k → 14,040 rpm` (`10 min` dwell at `14,040 rpm`); monitor `X/Y` bearing accelerometers, housing RTD, and **open-circuit back-EMF THD/balance** (disconnect bus! expect `~567 V pk` @ `20 °C / 14,040 rpm` — use HV differential probe!) | Vibration **`< 2.5 mm/s rms`** (zero 1X critical spike), `ΔT_brg < 40 K`, back-EMF balance **`< 1.5%`**, zero debris post-inspection |
| **6** | **Low-Voltage (`48 V`) FOC Bring-Up** | Connect VESC/OpenInverter (or SiC inverter at `48 V` limited PSU, `30 A` cap); run **auto-detect RL / flux linkage**, lock **resolver electrical zero offset** via open-loop `I_d`-only alignment, verify smooth forward/reverse spin | Positive `q`-axis torque, clean sinusoidal currents, NTC reads ambient |
| **7** | **`400 V` Dyno & ASC Fault Test** | Energize `400 V` DC bus (`>= 750 V` SiC inverter + hardware ASC!), step load to `100 kW` cont. (`4,000 rpm`, hold until thermal SS) → `30 s` `210 kW / 380 Nm` (`5,280 rpm`) → FW ramp to `14,040 rpm` → **intentional gate-trip ASC test** from `11,700` and `14,040 rpm` | `T_w <= 150 °C` cont / `<= 180 °C` pk, `T_mag <= 150 °C`, ASC settles cleanly (`I_d,pk <= 900 A`, zero post-ASC back-EMF drop `> 1%`!) |
