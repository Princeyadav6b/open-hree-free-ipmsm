# Contributing to `open-hree-free-ipmsm-210kw`

Thank you for helping push open-source, heavy-rare-earth-free (Zero Dy/Tb) EV traction motors from digital active-core validation toward build-ready open hardware.

## Ground Rules
- **Zero fabricated numbers:** Never edit solver JSONs by hand or invent supplier prices, test curves, or safety factors. Regenerate outputs directly from reproducible scripts.
- **Keep `v5.2` active-core baseline auditable:** Geometric changes belong in a new versioned branch/folder (or PR updating audit JSONs + `pytest` thresholds transparently).
- **CI must pass:** All PRs run `pytest -v` and static path/syntax checks via `.github/workflows/ci.yml`.
- **Licensing:** Code contributions fall under `LICENSE-CODE` (MIT); CAD/hardware contributions fall under `LICENSE-HARDWARE` (`CERN-OHL-P-2.0`).

---

## Engineering Contribution Tracks (Phases 1–6)

### Phase 1 — Active-Core Electromagnetic & Demagnetization Refinement
- Re-run 2D nonlinear FEM demagnetization at the LTspice loaded-to-ASC peak fault current **`I_d = -838.0 A`** (`150 °C` and `160 °C` corner check).
- Add skew-angle optimization (continuous / 3-step skew) and iron-loss PWM carrier harmonic refinement.
- Explore higher-voltage (`800 V`) winding variants (`N_coil`, parallel paths) while holding `48s / 8p` stator laminations.

### Phase 2 — Mechanical Housing, Cooling Jacket & Shaft Assembly CAD
- Design outer aluminum housing & spiral water-glycol cooling jacket (`50/50` glycol, `65 °C` inlet, `h_jacket >= 3,500 W/m²K`).
- Add end-bells, bearing seats, `14 mm` hollow-shaft rotary oil-union & seals, resolver mount, and HV terminal box with **IEC 60664-1 / AIS-038 (Rev. 2)** creepage/clearance callouts.

### Phase 3 — 3D Multiphysics & Structural Extended-Speed Work
- 3D electromagnetic end-winding/skew FEA & axial force check.
- 3D conjugate heat transfer (CHT) CFD for water jacket + enclosed air vs. direct oil-spray end-windings.
- **Extended `18,000 rpm` target (`v5.3` Pareto wall):** Orthotropic 2D/3D carbon-fiber retention sleeve modeling or `>= 814 MPa` high-strength electrical-steel trade study + cyclic fatigue life (`S-N`) assessment.

### Phase 4 — Inverter Controls, HIL & Functional Safety
- Complete `750 V`-class SiC inverter integration model with hardware-autonomous **fail-safe 3-phase ASC** protecting against `437.7–514.6 V` UCG back-EMF at `14,040 rpm`.
- Open-source FOC/MTPA + field-weakening lookup-table generator from `docs/results_json/v5p2_em_results.json`.

### Phase 5 — Reproducibility, CI, BOM & Documentation
- Expand `tests/test_repo_integrity.py`, add optional Gmsh/FEMM nightly smoke workflows, gather real **quoted** Indian CRNO / magnet / winding supplier data (replacing `TBD_QUOTE` in `bom/bom_v5p2.csv`), and maintain `CITATION.cff` & verbatim `LICENSE-HARDWARE`.

### Phase 6 — Physical Prototyping & Dyno Certification
- Wire-EDM `v5.2` rotor prototype & `2-step` skewed stack assembly.
- High-Tg epoxy shear coupon testing (`150 °C`), incoming `Hcj(150 °C)` coupon verification, VPI hipot/PDIV testing, `ISO 1940 G2.5` balancing, spin-burst containment test, and dynamometer efficiency/thermal-map publication.

---

## Submitting a Pull Request
1. Fork and create a descriptive branch (`phase1/asc-838a-demag`, `phase2/housing-cad`, etc.).
2. Run locally:
   ```bash
   pytest -v
   ```
3. Document assumptions, mesh resolution, material constants, and before/after diffs in your PR description.
