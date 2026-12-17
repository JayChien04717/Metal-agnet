# Cryogenic Superconducting Qubit Sample Holder Family — Master Specification

Complete, DFM-optimized, real-CNC-filleted (`R 2.5 / R 2.0 / R 1.5 / R 1.0 / R 0.8 mm`) cryogenic sample holder product line covering **2-Port, 8-Port, 24-Port, and 52-Port Flip-Chip** superconducting quantum processors.

All four designs share the unified **DFM Low-Cost CNC Monolithic-Back Clamshell Architecture** ([`skill/holder/sample_holder_design.md`](../skill/holder/sample_holder_design.md)):
- **1-Piece Seamless OFHC Cu Back Shell** (`2–3 µm` Ni-free Soft Au) with a single clean flat-bottom PCB pocket (`R 2.0`) and wide `1.50 mm` outer rabbet step (`R 2.0`, `0.05 mm` slip fit) — zero thin walls, zero internal islands, zero micro-endmill grooves (`~50–60%` lower CNC cost).
- **High-Purity Bare `Al 1100` Superconducting Cap** (`0.10 mm` recessed below `+Z` Cu cold-plate face, `R 1.5` fillets) with rounded Indium wire gasket groove (`0.50 × 0.28 mm`) and 4× off-qubit corner Eccosorb CR-110/124 IR-absorber pockets (`Ø1.8 × 0.35 mm`).
- **Opposite-Side Bottom Non-Magnetic Vertical SMD SMP Array** (`5.50 × 5.50 R 0.80` stepped CNC bores) + Ni-free **ImAg** RO4350B PCB.
- **Verified 3D B-Rep Audit (`sample_holder/scripts/audit_mechanical_dfm.py`):** **PASS — `0 issues` (`0.00000 mm³` overlap across every solid pair on all 4 designs)**.

---

## 1. Master Comparison Table

| Model | Chip Size | Outer Dimensions (mm) | Cold-Plate Mounting (M3) | Cu Base | 1-Pc Cu Back Shell | `Al 1100` Cap | **Total Mass (Saving)** | Cavity Box Mode | 3D Audit |
|---|---|---|---:|---:|---:|---:|---:|---|---|
| **Design5 (2-Port)** | `10×10 mm` | `48.0 × 30.0 × 6.10` | `40×20` (Bluefors / QMC) | `25.68 g` | `28.77 g` | `2.18 g` | **`56.64 g` (`-56.1%`)** | `12.50 GHz` (HFSS) | **0 issues** |
| **Design6 (8-Port, YQ)** | `10×10 mm` | **`37.5 × 45.7 × 6.10`** | `6H+4S` (YQ / Bluefors / QMC) | `20.64 g` | `27.93 g` | `1.79 g` | **`50.36 g` (`-67.2%`)** | `17.38 GHz` (Empty) | **0 issues** |
| **Chip10mm (24-Port Light-Tight)** | `10×10 mm` | `68.0 × 64.0 × 6.50` | `60×20` (Bluefors / QMC) | `68.32 g` | `67.89 g` | `2.57 g` | **`138.78 g` (`-64.4%`)** | `15.59 GHz` (Empty) | **0 issues** |
| **Design14 (52-Port d=3)** | `24×24 + 12×12` | `108.0 × 98.0 × 7.30` | `100×60` (Bluefors MXC) | `251.10 g` | `138.75 g` | `5.65 g` | **`395.50 g` (`-65.2%`)** | `7.14 GHz` (8 Posts) | **0 issues** |

---

## 2. 4K Photorealistic PBR 3D Master Showcases

![All 4 Sample Holders Top & Bottom PBR Showcase](fig/all4_pbr_studio_top_bottom.png)

![All 4 Sample Holders Exploded PBR Showcase](fig/all4_pbr_studio_exploded.png)

---

## 3. Individual Commercial Technical Datasheets

### 3.1 Design5 (2-Port Purcell Readout)
![Design5 2-Port Datasheet](design5_2port/fig/datasheet.png)

### 3.2 Design6 (8-Port 2Q+TC, YQuantum Size)
![Design6 8-Port Datasheet](design6_8port/fig/datasheet.png)

### 3.3 Chip10mm (24-Port Light-Tight)
![Chip10mm 24-Port Light-Tight Datasheet](chip10mm_24port_lighttight/fig/datasheet.png)

### 3.4 Design14 (d=3, 52-Port Flip-Chip Surface-17)
![Design14 52-Port Datasheet](design14_d3_52port/fig/datasheet.png)

---

## 4. Deliverable CAD & Scripts

- **Rebuild all 4 STEP/STL assemblies:** `sample_holder/scripts/run_all.py`
- **3D B-Rep Interference & DFA Audit:** `sample_holder/scripts/audit_mechanical_dfm.py`
- **4K PBR Studio Showcase Renderer:** `sample_holder/scripts/render_all4_pbr_studio.py`
- **Commercial Datasheet Generators:** `sample_holder/design6_8port/render_design6_datasheet.py`, `sample_holder/scripts/render_other3_datasheets.py`
- **STEP Assemblies (local):** `sample_holder/<design>/output/full_assembly.step` and `pcb_and_box_only.step`
