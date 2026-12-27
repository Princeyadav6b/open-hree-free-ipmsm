# Bill of Materials & Prototype Manufacturing Notes (`v5.2` Active Core)

Auto-aligned to [`docs/results_json/v5p2_em_results.json`](docs/results_json/v5p2_em_results.json), [`docs/results_json/v5p2_thermal_results.json`](docs/results_json/v5p2_thermal_results.json), and [`cad/v5p2_cad_report.json`](cad/v5p2_cad_report.json).

## 1. Active-Core Mass Breakdown (`<= 65.00 kg` Gate)

| Item | Material Specification | Qty / Sizing | Active Mass (kg) |
|---|---|---|---:|
| Stator Core | Indian HS CRNO, `0.27 mm`, `3.0–3.2 wt% Si`, `k_stk = 0.96` | 48 slots, `OD 232.8 / ID 154.0 / L 210.0 mm` | 25.354 |
| Rotor Core (Solid Hub) | Indian HS CRNO, `0.27 mm`, `>= 550 MPa` yield (`SF >= 2.0` @ `14,040 rpm`) | 8 poles, `OD 152.0 / ID 44.0 / L 210.0 mm`, zero hub holes | 20.937 |
| Permanent Magnets | `0% Ce` Indian-Monazite `(Nd0.50Pr0.50)2Fe14B` + Cu/Al GBD, **Zero Dy/Tb** | **48 sub-magnets** (6/pole × 8 poles, see Sec. 3) | 3.941 |
| Slot Copper | Class-H enameled Cu (`fill = 0.65`), `0.35 mm` Class-H slot liner | 48 double-layer coils, `A_slot = 148.23 mm²` | 8.702 |
| End-Winding Copper | Same Cu conductor, `end_copper_extra = 30.0 mm`/side | 48 coil overhangs, 4 parallel bus rings | 3.725 |
| Hollow Oil Shaft (Active Stack) | Alloy steel (`42CrMo4` / `EN19` class, verify torsional spline separately) | `OD 44.0 mm`, **`14.0 mm` ID bore**, `210.0 mm` active stack | 2.253 |
| **Total Active Core Mass** | — | — | **64.911** |

*(Excludes housing, cooling jacket, end-bells, bearings, seals, shaft extensions/splines, encoder/resolver, terminal box, potting resin, and magnet adhesive.)*

## 2. Electrical Steel & Thermal Material Data

- **Lamination Steel:** `0.27 mm` CRNO (`3.0–3.2 wt% Si`), density `7,650 kg/m³`, `E = 200 GPa`, `ν = 0.30`, stacking factor `k_stk = 0.96`.
- **Yield Requirement:** `>= 550 MPa` Indian HS CRNO (primary target). Clears `SF = 2.22` (bonded) / `2.01` (split) at `14,040 rpm` overspeed (`406.9 MPa`, `SF = 1.35` at `18,000 rpm`). Standard `420 MPa` CRNO is **not** sufficient for `SF = 2.00` above ~`12,280 rpm` bonded.
- **Slot Insulation:** `0.35 mm` Nomex/Kapton Class-H liner (`k = 0.25 W/m·K`), vacuum pressure impregnation (VPI) varnish rated `>= 180 °C`.

## 3. Magnet Grade & Pocket Tolerance Specifications

- **Composition & Properties (Zero Dy/Tb):** `0% Ce` `(Nd0.50Pr0.50)2Fe14B` with domestic Cu/Al grain-boundary diffusion (GBD).
  - `Br(20 °C) = 1.42 T`, `α_Br = -0.00115 /K` → `Br(150 °C) = 1.2077 T`, recoil `μ_r = 1.05`.
  - `Hcj(20 °C) = 1,750 kA/m`, `β_Hcj = -0.0045 /K` → `Hcj(150 °C) = 726.25 kA/m` (`0.90·Hcj` knee = `653.63 kA/m`).
  - Density `7,500 kg/m³`, `c_p = 440 J/(kg·K)`, `k = 9.0 W/(m·K)`.
- **Sub-Magnet Geometry (48 pcs total, 6 per pole, full `210.0 mm` stack or axially segmented):**
  - **Outer V-layer (Layer 1, `128°` included V-angle):** 2 sub-magnets/arm × 2 arms/pole × 8 poles = **32 pcs**, `8.5 mm × 6.0 mm` cross-section.
  - **Inner V-layer (Layer 2, `112°` included V-angle):** 1 magnet/arm × 2 arms/pole × 8 poles = **16 pcs**, `10.5 mm × 5.5 mm` cross-section.
  - **Axial segmentation:** Strongly recommended (`>= 4–6` axial segments/magnet, insulated epoxy bondline) to keep magnet eddy-current loss at or below the `300 W` (`5,280 rpm`) thermal-model assumption.
- **Cavity Fit, Chamfers & Structural Ligaments:**
  - Cavity clearance: **`0.40 mm` total (`0.20 mm/side`)** filled with high-Tg structural epoxy (`>= 180 °C` Tg).
  - Magnet corner chamfer: **`0.75 mm × 45°`** on all 4 axial edges.
  - Pocket root fillets: **`r = 2.0 mm` circular** (all 4 corners of every cavity).
  - End air-pocket reliefs: **`0.80 mm`** outer/d-axis ends + **`0.25 mm`** L1 inter-rib end (`l1_inter_relief`, ensures zero corner interference with `r = 2.0 mm` fillet).
  - Structural iron ribs/bridges: `d_rib L1/L2 = 2.00 / 2.00 mm`, `inter_rib_L1 = 1.00 mm`, `outer_bridge = 1.50 mm`, `inter_layer >= 6.33 mm`, `q_lig >= 12.52 mm`.

## 4. Winding Layout & Skew Specification

- **Slots / Poles:** `48 / 8` (`q = 2` slots/pole/phase, balanced integer-slot distributed winding).
- **Coil Topology:** `48` double-layer coils, **`5/6` short-pitch (`5`-slot span)**, `N_coil = 3` turns/coil, **`4` rotationally symmetric parallel paths** (`N_series = 12` turns/phase, `k_w1 = 0.933013`, max branch angle error `1.14e-13°`).
- **Winding Resistance (`150 °C` Cu):** `R_ac = 0.00365 Ω` @ `352 Hz` (`5,280 rpm`, `k_AC(f) = 1 + 0.25·(f/352)²`).
- **Axial Rotor Skew:** **2-step rotor skew**, `±1.875°` mechanical (`3.75°` total = `15°` electrical, two `105.0 mm` half-stacks clocked `3.75°` relative to each other). Reduces `5,280 rpm` pk-pk torque ripple from `32.70%` → **`2.23%`** (`4,000 rpm`: `34.86%` → **`3.15%`**).

## 5. Hollow Oil-Cooling Shaft & Prototype Manufacturing Notes

- **Hollow Shaft Bore:** `14.0 mm` ID bore inside `44.0 mm` OD shaft (`2 L/min` `65 °C` ATF/EV transmission oil, `h_bore = 1,200 W/m²K` assumed; verify gun-drilling runout, dynamic balance `G2.5` at `14,040 rpm`, and spline/press-fit interference).
- **Lamination Cutting & Annealing:** Use **wire-EDM** for initial prototypes (preserves `1.0 mm` inter-rib and `1.5 mm` outer-bridge dimensional accuracy within `±0.02 mm` without stamping burrs); progress to progressive stamping dies only after validating stress-relief annealing and edge-loss factor.
- **Magnet Assembly Safety:** `48` high-energy NdPrFeB blocks must be bonded **magnetized last** (in-fixture post-assembly pulse magnetization recommended) or loaded with non-magnetic brass/Al guide tooling and PPE. Check full vacuum/oven cure of structural epoxy to achieve bonded outer-wall load transfer.
- **CAD Verification:** [`cad/v5p2_ipmsm.step`](cad/v5p2_ipmsm.step) (`28.47 MB`) closes to `0.1802 mm³` (`< 1.0 mm³` gate).
- **Incoming Inspection Checklist:** Lamination thickness & coating resistance, `1.00 mm` airgap concentricity (`±0.05 mm`), `r = 2.0 mm` fillet radii via optical CMM, `Hcj(150 °C)` coupon check (`>= 726 kA/m`), VPI insulation resistance, and cold/hot hipot prior to spin-test balancing.

