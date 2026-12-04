# Design6 (8-Port) — YQuantum-Size (`37.5 × 45.7 mm`) Cryogenic Sample Holder Specification

**Target Chip:** `Design6` (`10.0 × 10.0 × 0.50 mm` Si, $\varepsilon_r = 11.45$, 2Q + Tunable Coupler CZ, 8 ports: 2× XY, 3× Flux, 2× Readout, 1× Spare)  
**Architecture:** YQuantum-Size Monolithic-Back Clamshell Option B (Opposite-Side 4+4 Non-Magnetic SMP Columns + 1-Piece Seamless OFHC Cu Cold-Plate Back Shell w/ `3.0 mm` Integrated Mounting Flanges + Recessed High-Purity `Al 1100` Superconducting Qubit Cap)  
**Footprint & Mounting:** **`37.5 × 45.7 × 6.10 mm`** (matches YQuantum 8-Port `37.5 × 45.7 mm` footprint, thinner than `7.0 mm`), `3.0 mm` thick top/bottom mounting flanges at `Y = ±20.0 mm` with **6× `Ø3.4 mm` M3 holes (`-15, 0, +15 mm`) + 4× `3.4 mm` M3 slots (`±5.0 .. ±10.5 mm`)** — universal fit for **YQuantum (`30×40`)**, **Bluefors MXC (`20×20`)**, and **QMC-CRYOBRD-03 (`10×10`)**!  
**Verified Total Mass:** **`50.36 g`** (`-67.2%` vs solid OFHC Cu block) — Bottom Cu Base `20.64 g` + 1-Piece Monolithic Cu Back Shell `27.93 g` + High-Purity `Al 1100` Cap `1.79 g`  
**DFM Real CNC R-Fillets:** `R 2.5` outer, `R 2.0` PCB pocket & wide `1.50 mm` outer step, `R 1.5` `Al 1100` cap / cavity / Indium groove, `R 1.0` backside relief, `R 0.8` SMP relief pockets — 100% standard 3-axis endmills, zero thin walls, zero islands  
**3D B-Rep Interference & DFA Audit:** **PASS — `0 issues` (`0.00000 mm³` overlap across all 16 solid pairs)**  
**Empty Cavity Box Mode (`TM110`):** **`17.38 GHz`** (`12.2 × 12.2 × 2.2 mm` chip cavity)

---

## 1. Commercial Technical Datasheet, 3D PBR Views & Cross-Section

![Design6 8-Port Commercial Technical Datasheet](fig/design6_datasheet.png)

![Design6 YQuantum-Size Photorealistic PBR 3D Studio Render](fig/design6_pbr_studio_4panel.png)

![Design6 Macro CNC & Cryogenic Feature Callouts](fig/design6_pbr_macro_details.png)

![Design6 YQuantum-Size Precision X-Z Cross-Section](fig/design6_v2_cross_section_detail.png)

---

## 2. IR Light-Tightness Features (#6 — Quasiparticle Suppression)

| Feature | Exact Geometry / Coordinates | Function & Cryogenic Benefit |
|---|---|---|
| **Perimeter Stepped IR Labyrinth Lip** | Back Shell tongue: `X = ±15.10..±15.80`, `Y = ±13.85..±14.45 mm` (`Z = -1.08..-0.508 mm`)<br>Base Plate groove: `0.05 mm` radial & vertical clearance (`Z = -1.13..-0.508 mm`) | Eliminates line-of-sight butt-joint IR leakage (`> 60 dB` double-90° attenuation) and provides **self-centering alignment** between top and bottom Cu shells without separate dowel pins. |
| **Central Double-90° Al Cap Skirt + Cu Baffle** | `Al 1100` Cap outward skirt: `19.0 × 19.0 mm`, `Z = 0.0..+0.80 mm` (`0.50 mm` flange)<br>Cu Back Shell downward baffle lip: `±9.10..±9.80 mm`, `Z = +0.95..+2.70 mm` (`0.15 mm` vertical clearance) | Turns the `0.10 mm` radial gap around the recessed `Al 1100` cap into a **double-90° optical trap**, while keeping the Al cap `0.10 mm` recessed below the `+3.30 mm` Cu cold-plate face. |
| **Indium Wire Gasket Seal** | `0.50 mm` W × `0.28 mm` D perimeter groove on `Al 1100` cap bottom (`Z = 0.0`, `13.6 × 13.6 mm` centerline) | Compresses `Ø0.40 mm` pure Indium wire directly onto PCB L1 GND for a light-tight and RF-tight seal around the `12.2 × 12.2 mm` qubit cavity. |
| **Corner Eccosorb IR-Absorber Pockets** | 4× `Ø1.8 × 0.35 mm` pockets at `(±5.1, ±5.1) mm` on cavity ceiling (`Z = +2.20..+2.55 mm`) | Local `Eccosorb CR-110 / CR-124` reservoirs positioned **away from qubit E-field maxima** to absorb `> 100 GHz` IR photons without degrading `4–7 GHz` $T_1$. |

---

## 3. 10 mK Thermalization, Magnetic Cleanliness & Cryo-Mechanical Features (#7)

| Feature | Exact Geometry / Process Spec | Function & Cryogenic Benefit |
|---|---|---|
| **1-Piece Seamless OFHC Cu Cold-Plate Back Shell** | `37.5 × 45.7 mm`, `Z = +3.30 mm` (`0.60 mm` continuous top skin milled downward from `-Z` to all 4 outer walls down to `Z = -0.508 mm`, plus `3.0 mm` thick YQuantum mounting flanges) | Maximizes direct flat copper contact to the 10 mK cold plate with **zero exposed PCB** on top or sides and ultra-low `51.65 g` total thermal mass. |
| **Ni-Free Soft Au Plating & High-Pressure Seam** | `2–3 µm` **Soft Au directly over OFHC Cu (zero Ni underplate)**; mating seam (`Z = -0.508 mm`) lapped `< 10 µm` (`Ra < 0.4 µm`) + **4× M1.6 high-pressure clamping screws** at `(±7.5, ±16.05) mm` (flush bottom counterbores; optional `50 µm` In foil) | Minimizes Cu–Cu Kapitza contact resistance across the seam without breaking the top cold-plate face or adding a bulky bottom thermal strap. |
| **High-Purity Superconducting `Al 1100` Cap** | `Al 1100` (`≥ 99.0%` purity, bare non-anodized, $T_c \approx 1.2\text{ K}$) | Eliminates `Al 6061` alloying impurities (`Mg/Si/Cu/Cr`) that trap magnetic flux vortices near the 3 flux lines. |
| **4+4 Parallel Non-Magnetic SMP Columns** | 8× Non-Magnetic Vertical SMD SMP (`Au-over-Cu/BeCu`, Ni-free, `5.0×5.0 mm` base, `H = 4.1 mm`) at `X = ±11.6 mm`, `Y = -9.0, -3.0, +3.0, +9.0 mm` (`6.0 mm` pitch) + **ImAg** PCB finish | Matches YQuantum's compact 4+4 column layout while eliminating ferromagnetic Ni-P near the flux lines. |
| **Differential Thermal Contraction Protection** | 4× `R 0.6 mm` corner stress-relief notches at `(±4.0, ±4.0) mm` on chip pedestal shelf + `10.4 × 10.4 mm` PCB cutout | Accommodates `~30.4 µm` Si-vs-Cu differential contraction (`300 K → 10 mK`). Mount chip with minimal corner GE Varnish / Apiezon N + 2× diagonal non-magnetic BeCu micro clips. |

---

## 4. Verification & Deliverable Files

- **CAD Build Script:** `sample_holder/design6_8port/build_sample_holder.py`
- **Package Parameters:** `pcb/design6_8port/package_params.json`
- **Mass & Box-Mode Reports:** `sample_holder/design6_8port/output/mass_report.json`, `sample_holder/design6_8port/output/box_modes.json`
- **3D STEP Assemblies:** `sample_holder/design6_8port/output/full_assembly.step`, `sample_holder/design6_8port/output/pcb_and_box_only.step`
- **Automated 3D B-Rep Audit (`sample_holder/audit_mechanical_dfm.py`):** **0 issues (`0.00000 mm³`)** across all 16 solid pairs.
