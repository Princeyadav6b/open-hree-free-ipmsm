# EV Traction Motor Benchmark Comparison (`v6.3` vs Published OEM Reference Motors)

> **Honesty & Apples-to-Apples Caveat:** Published OEM motor specifications vary widely in boundary definition (**active core** vs **housing-packaged dry motor** vs **3-in-1 e-axle**), DC bus voltage, cooling fluid, and test duration (`10–30 s` peak vs WLTP). Values below for OEM motors are conservative publicly reported literature/teardown figures (**ranges where exact OEM datasheets are proprietary**); **`v6.3` numbers are digital simulation results ONLY — physical dyno certification is pending.**

| Metric | **`v6.3` Open HREE-Free IPMSM (This Repo)** | **Tesla Model 3 Rear IPM-SynRM** *(2018–2023 class)* | **Nissan Leaf EM57** *(2018+ 110 kW class)* | **Toyota Prius Gen-4 IPMSM** *(2016+ 1NM)* | **BMW iX / i4 EESM (SSM)** *(wound-rotor, ~250 kW class)* |
|---|---|---|---|---|---|
| **Verification Status** | **Digital Twin (Sim Only)** | Production / Dyno-Certified | Production / Dyno-Certified | Production / Dyno-Certified | Production / Dyno-Certified |
| **Magnet Chemistry** | **`0%` Dy/Tb (`0% Ce` NdPrFeB + Cu/Al GBD)** | NdFeB *(low-HREE GBD)* | NdFeB *(low/reduced Dy)* | NdFeB *(reduced Dy, V-mag)* | **Zero Rare-Earth (wound rotor)** |
| **Peak Power (kW)** | **`210.7 kW`** (`30 s`, `400 V`) | `~202–220 kW` (`350–400 V` class) | `110 kW` (`350–400 V`) | `53 kW` (`~600 V` boost) | `~200–250 kW` (`400 V` class) |
| **Peak Torque (Nm)** | **`381.1 Nm`** (`2.23%` rip, skewed) | `~350–420 Nm` | `320 Nm` | `163 Nm` | `~365–400 Nm` |
| **Max Speed (rpm)** | **`14,040 rpm`** *(bare steel, `SF >= 2.0`)* | `~18,000 rpm` *(sleeve/high-σy)* | `~10,390 rpm` | `~17,000 rpm` *(compact OD)* | `~17,000 rpm` |
| **DC Bus Voltage (V)** | `400 V` nom / `430 V` pk | `~350–400 V` | `~350–400 V` | `~201–600 V` (boosted) | `~400 V` |
| **Active Core Mass (kg)** | **`64.91 kg`** (`3.25 kW/kg`) | `~35–42 kg` *(est. teardown)* | `~32–36 kg` *(est. active)* | `~18–22 kg` *(est. active)* | `~40–50 kg` *(est. active)* |
| **Packaged Dry Mass (kg)** | **`84.87 kg`** *(`Al` billet proto, `2.48 kW/kg`)* | `~47–55 kg` *(HPDC e-axle share)* | `~58 kg` *(cast motor)* | `~30–35 kg` *(transaxle-int.)* | `~60–75 kg` *(est. motor)* |
| **Motor-Only Peak Eff. (%)** | **`98.34%`** *(FEM LUT, excl. inv/GB)* | `~97%` *(published/teardown)* | `~97%` *(published)* | `~96–97%` *(published)* | `~95–96%` *(slip-ring + rotor I²R)* |
| **Open-Source CAD / Solvers** | **YES** (MIT + CERN-OHL-P-2.0) | Proprietary | Proprietary | Proprietary | Proprietary |

---

## Where `v6.3` Stands Out vs Where Production OEMs Lead

### Strengths of `v6.3`
- **Zero Heavy Rare Earths (Zero `Dy/Tb`):** Achieves `210.7 kW / 381.1 Nm` at `150 °C` with `0.098%` demag area even at the `-838 A` LTspice ASC transient peak — eliminating `Dy/Tb` supply-chain exposure while retaining full PM torque density (vs larger rotor `I²R` copper loss in EESM).
- **Reproducible, Audited Open Verification:** Multi-solver digital twin (`scikit-fem` `P2` + independent `FEMM 4.2` + `ADI LTspice` + `gmsh 3D TetP1` + `44`-elem Timoshenko rotordynamics + `1,800 s` WLTP thermal + `N = 2,000` Monte Carlo + `0.000 mm³` OCCT interference audit).
- **Low Torque Ripple & High Motor-Only Efficiency:** `2.23%` skewed pk-pk ripple (`2`-step `3.75°` skew) and `98.34%` peak / `96.91%` WLTP cycle motor-only efficiency (excluding inverter switching & gearbox loss).

### Honest Gaps Where Production OEMs Lead
1. **Mass (`84.87 kg` packaged vs `~47–55 kg` Tesla Class):** `v6.3` uses a conservative `210 mm` long stack with `6.2 mm`-equivalent parallel tooth/`Al 6061` billet wall thicknesses (`8 mm` inner + `6 mm` outer jacket) and zero high-voltage/boosted `800 V` reduction — HPDC cast `AlSi10Mg` thin-wall housings, `800 V` hairpin stators, and higher `18,000 rpm` gear ratios reduce OEM active & housing mass by `~25–35%`.
2. **Overspeed Ceiling (`14,040 rpm` bare steel vs `~17,000–18,000 rpm`):** `v5.3` proved a hard bare-steel Pareto wall on `550 MPa` Indian HS CRNO inside the `65 kg / Ø152 mm` rotor envelope. Reaching `18,000 rpm` requires higher-yield lamination steel (`>= 814 MPa` bonded) or an orthotropic carbon-fiber retention sleeve.
3. **Physical Validation Pending:** OEM numbers are backed by thousands of dynamometer hours, thermal/vibration life qualification, and fleet mileage; `v6.3` requires prototype build, spin-pit burst testing, `400 V` dyno efficiency mapping, and `AIS-038 / IEC 60034-1` compliance testing before any vehicle deployment.
