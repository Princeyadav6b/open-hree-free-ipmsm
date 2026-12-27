# v5.3 Rib-Redistribution Pass — Hard Pareto Wall Note

**Decision:** `NO PROMOTION — HARD PARETO WALL` (`0 / 4` candidates clear `>= 380.0 Nm` @ `400 V` AND `<= 275.0 MPa` @ `18,000 rpm`)  
**Recommended Baseline Retained:** **`v5.2` (`y129_tw58_s240_L210`)** paired with **`10.5:1` single-speed reduction gearbox** (`14,040 rpm` overspeed → `SF = 2.22` bonded / `2.01` split on `550 MPa` Indian HS CRNO).

> `v5`, `v5p1`, and `v5p2` remain completely untouched.

## 1. `v5.3` Rib-Swap Pre-Screen Results (`0.6 mm` Structural + 2-Step `3.75°` Skewed 6-Step EM)

Locked envelope identical to `v5.2`: `D_so = 232.8 mm`, `D_si = 154.0 mm`, `D_ro = 152.0 mm`, `g = 1.00 mm`, `L_stack = 210.0 mm`, `yoke = 12.9 mm`, `tooth = 5.8 mm`, `slot_depth = 24.0 mm`, `tip = 2.5 mm`, zero hub holes, `N_coil = 3, paths = 4`, `I_pk <= 919.24 A`, `J_pk <= 15.0 A/mm²`.

| Candidate (`bridge / inter / d1 / d2`, mm) | `r_fil` (mm) | Mass (kg) | `T_sk` 400 V (Nm / kW) | `V_pk` 400 V (V) | `T_sk` 430 V (Nm) | Skew Rip (%) | `B_t / B_y` (T) | `VM_18k` Bonded (MPa) | `VM_18k` Split (MPa) | Outer Br. VM (MPa) | `SF_550` Bonded | Peak `r` (mm) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`v5.2` ref (`1.5 / 1.0 / 2.0 / 2.0`)** | 2.0 | 64.911 | **381.07** / 210.7 | 229.86 | **383.56** | 2.23 | 1.325 / 1.208 | 406.9 | 450.2 | 165.0 | 1.35 | 65.4 (L1i) |
| R1 (`1.2 / 2.0 / 2.0 / 1.8`) | 2.4 | 64.930 | 364.82 / 201.7 | 229.45 | 366.95 | 1.91 | 1.329 / 1.207 | 348.3 | 338.5 | 213.0 | 1.58 | 47.3 (L2d) |
| R2 (`1.2 / 2.2 / 2.0 / 1.6`) | 2.4 | 64.930 | 359.48 / 198.8 | 229.61 | 361.35 | 1.47 | 1.330 / 1.208 | 359.8 | 349.9 | 217.4 | 1.53 | 46.7 (L2d) |
| R3 (`1.3 / 2.0 / 2.2 / 1.8`) | 2.4 | 64.930 | 358.99 / 198.5 | 229.25 | 361.03 | 1.54 | 1.328 / 1.206 | 345.3 | 336.1 | 182.4 | 1.59 | 46.7 (L2d) |
| R4 (`1.2 / 1.8 / 2.0 / 1.6`) | 2.4 | 64.930 | 370.12 / 204.6 | 229.35 | 372.49 | 2.28 | 1.328 / 1.206 | 363.2 | 352.8 | 218.8 | 1.51 | 47.3 (L2d) |

### Fillet Radius Sweep (`0.6 mm` Bonded `VM_18k`, MPa)

| Candidate | `r_f = 2.0 mm` (`rel=0.25`) | `r_f = 2.2 mm` (`rel=0.40`) | `r_f = 2.4 mm` (`rel=0.55`) |
|---|---:|---:|---:|
| R1 | 369.5 | 355.0 | **348.3** |
| R2 | 389.3 | 373.5 | **359.8** |
| R3 | 370.4 | 359.3 | **345.3** |
| R4 | 394.8 | 378.0 | **363.2** |

## 2. Why This Is a Hard Physical Pareto Wall (Zone-by-Zone Proof)

| Config @ RPM | `q_max` Bonded (SF) | `q_max` Split (SF) | Hub (elem) | L2 d-rib (elem) | L1 d-rib (elem) | L1 inter-rib (elem) | Pure Outer Bridge |
|---|---:|---:|---:|---:|---:|---:|---:|
| `v5.2` (`r_f=2.0`) @ `18,000` | 406.9 (1.35) | 450.2 (1.22) | 165.7 | **342.7** | 242.3 | **369.3** | 165.0 |
| `v5.2` (`r_f=2.4`) @ `18,000` | 417.0 (1.32) | 435.4 (1.26) | 164.1 | **318.0** | 223.4 | **375.2** | — |
| `R1` (`r_f=2.4`) @ `18,000` | 348.3 (1.58) | 338.5 (1.62) | 162.9 | **317.1** | 212.4 | **289.2** | 213.0 |
| `R3` (`r_f=2.4`) @ `18,000` | 345.3 (1.59) | 336.1 (1.64) | 163.2 | **312.5** | 216.2 | **293.2** | 182.4 |
| **`v5.2` @ `14,040` (10.5:1 GB)** | **247.6 (2.22)** | **273.9 (2.01)** | 100.8 | 208.5 | 147.4 | 224.7 | 100.4 (scaled) |

**Key takeaways:**
1. **Leakage asymmetry:** Widening `inter_rib_L1` from `1.0 → 1.8–2.2 mm` adds `+1.6 to +2.4 mm`/pole of saturated leakage steel across both V-arms, while thinning `outer_bridge` from `1.5 → 1.2 mm` only removes `-0.6 mm`/pole. Net `psi_pm` falls from `42.97 mWb` (`v5.2`) to `35.63–38.81 mWb` (`R1`–`R4`), cutting 400 V skewed torque by **`-11.0` to `-22.1 Nm`** (every candidate drops below `380.0 Nm`).
2. **Multi-zone structural wall at `18,000 rpm`:** Even in `v5.2` with `d_rib_L2 = 2.0 mm`, the L2 d-rib element peak is already `342.7 MPa` (`r_f = 2.0`) / `318.0 MPa` (`r_f = 2.4`) — well above `275.0 MPa`. Thickening `inter_rib_L1` to `2.0 mm` (`R1`/`R3`) cures the L1 inter-rib only partially (`289.2–293.2 MPa` elem, still `> 275 MPa`), shifts the global peak inward to the L2 d-rib (`345.3–348.3 MPa` q-max, `r = 46.7–47.3 mm`), and pushes pure outer bridge stress up to `182.4–218.8 MPa`. Increasing `r_fillet` to `2.4 mm` helps `L2d` (`-21` to `-32 MPa`), leaving `R3` at `345.3 MPa` (`SF = 1.59`, `min yield = 690.6 MPa`, `max RPM for SF=2.00 = 16,064 rpm`).
3. **No un-fudged promotion:** None of `R1`–`R4` kept `>= 380.0 Nm` at `400 V` (best was `R4` at `370.12 Nm`), so per the honesty rule no candidate replaces `v5.2`.

## 3. Recommended System-Level Solution: `v5.2` + `10.5:1` Single-Speed Gearbox

- **Verified directly in 2D plane-stress FEA (`0.6 mm` mesh, `k_stk = 0.96`, zero magnet tension) at `14,040 rpm` overspeed:**
  - Bonded outer-wall load: **`247.6 MPa`** (**`SF = 2.22` >= `2.00` PASS** on `550 MPa` Indian HS CRNO).
  - Unbonded split-end load: **`273.9 MPa`** (**`SF = 2.01` >= `2.00` PASS**).
  - Max certified overspeed RPM for `SF = 2.00`: **`14,798 rpm`** (bonded) / **`14,068 rpm`** (split).
- **Illustrative SUV vehicle speeds at `10.5:1` (`R_tire = 0.365 m` reference):**
  - `11,700 rpm` nominal top speed ≈ `153.3 km/h` (20% overspeed margin = **`14,040 rpm`** ≈ **`184.0 km/h`**).
  - `14,068 rpm` split `SF = 2.00` limit ≈ `184.4 km/h`; `14,798 rpm` bonded `SF = 2.00` limit ≈ `193.9 km/h`.
- **All other `v5.2` gates already PASS (`20 / 21` @ `18k`, effectively `21 / 21` at `14,040 rpm` gearbox overspeed):** `64.911 kg`, `381.07 Nm / 210.7 kW` (`400 V`, `2.23%` skewed ripple), `383.56 Nm / 212.1 kW` (`430 V`), `242.53 Nm / 101.6 kW` continuous, `<= 0.051%` demag @ `150 °C`, `96.4 / 78.4 °C` thermal transient (`air h=50`), FEMM 4.2 `+1.89% / -1.07%`, LTspice `<= 0.041%`, STEP CAD closure `0.1802 mm³`.

*(Note: To reach `SF >= 2.00` at a full `18,000 rpm` direct overspeed without lowering RPM, either upgrade lamination yield to `>= 814 MPa` bonded / `900 MPa` split, add `>= 10–15 mm` stack/OD mass above `65 kg`, or raise magnet `Br` / bus voltage to allow wider ribs.)*
