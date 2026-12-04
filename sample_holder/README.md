# `sample_holder` — 3-Piece IBM-Inspired Cryogenic Qubit Sample Holder CAD Suite

This folder provides an **AI-agent-friendly, Python-driven open-source 3D CAD pipeline** (`build123d` / OpenCASCADE) for **lightweight, zero-interference 3-piece cryogenic superconducting qubit sample holders** using **Surface-Mount (SMD) Vertical SMP connectors**, synchronized 1-to-1 with [`../pcb/`](../pcb/).

## 3-Piece Hybrid Architecture (Inspired by IBM `US 2020/0404806 A1`)

Instead of making the entire upper enclosure superconducting (which degrades cryogenic thermalization of the PCB and flux lines and increases magnetic flux-trapping volume), the upper cover is split into two specialized components:

1. **Base (`sample_holder_base.step/.stl`) — Au-plated OFHC Copper ($\rho = 8.96\,\text{g/cm}^3$):** High cryogenic thermal conductivity at 10–20 mK, milled PCB recess (`+0.15 mm` per side, `4.85 mm` outer Cu wall), coplanar chip pedestal at `Z = 0`, backside substrate-mode relief cavity, underside weight-relief pockets, and **4 × blind M3 dilution-refrigerator cold-finger mounting holes**.
2. **PCB Clamp / SMP Frame (`pcb_clamp_frame.step/.stl`) — Lightened Au-plated OFHC Copper:** `3.2 mm` thick frame with:
   - **Zero exposed PCB** (light-tight / Faraday-shielded): all top weight-relief pockets are **blind pockets** leaving a continuous `1.0 mm` solid OFHC Cu floor over the PCB.
   - **Internal PCB screw clearance**: blind underside counterbores (`Ø4.2 × 1.45 mm`) accommodate internal M2 PCB mounting screw heads with zero top-surface holes.
   - **Stepped SMD SMP bores**: `5.15 × 5.15 × 1.32 mm` underside square-base relief pockets transitioning to `Ø5.10 mm` upper barrel bores (`0.00000 mm^3` interference with `4.75 × 4.75 mm` SMP solder bases).
   - **Dedicated perimeter flange**: all M2 frame-to-base bolts and keyed dowel alignment pins sit strictly in solid OFHC Copper outside the PCB recess.
3. **Removable Local Superconducting Qubit Cap (`superconducting_qubit_cap.step/.stl`) — Superconducting Al 6061-T6 ($T_c \approx 1.2\,\text{K}$, $\rho = 2.70\,\text{g/cm}^3$):** Covers **ONLY** the central qubit cavity (`17.4×20.6 mm` for Design5; `21×21 mm` for Design6; `35×35 mm` with 8 grounded mode-suppression posts for Design14 `d=3`), sealed with an **Indium wire gasket groove** and 4 × M1.6 bolts positioned cleanly outside the gasket groove.

## Final Audited Mass & Zero-Interference QA Summary

| Folder | Enclosure Size | Solid Cu Ref. | **Base (Cu)** | **Clamp Frame (Cu)** | **SC Qubit Cap (Al)** | **Total Mass** | **Mass Saved** | **3D B-rep Audit** |
|---|---|---:|---:|---:|---:|---:|---:|---|
| [`design5_2port/`](design5_2port/) | `40×30×8.6 mm` | `112.36 g` | `35.97 g` | `22.06 g` | **`1.79 g`** | **`59.83 g`** | **`-46.8%`** | **0 issues** (`0.00000 mm³`) |
| [`design6_8port/`](design6_8port/) | `48×48×8.6 mm` | `208.55 g` | `73.04 g` | `40.92 g` | **`2.35 g`** | **`116.31 g`** | **`-44.2%`** | **0 issues** (`0.00000 mm³`) |
| [`design14_d3_52port/`](design14_d3_52port/) | `98×98×9.6 mm` | `1290.78 g` | `299.21 g` | `192.77 g` | **`9.05 g`** | **`501.03 g`** | **`-61.2%`** | **0 issues** (`0.00000 mm³`) |

Each `full_assembly.step` embeds STEP AP214/AP242 material colors (`COLOUR_RGB`), semi-transparency (`SURFACE_STYLE_TRANSPARENT`), actual Design GDS superconducting circuit layers, gold CPW launch pads, and 3D parabolic-arch GSG Al wirebonds (6 on Design5, 24 on Design6, 156 on Design14 `d=3`).

## Cleanroom Assembly Sequence (SOP)

1. Mount the Au-plated OFHC Cu **Base** onto the wirebond fixture (or directly onto the dilution-fridge cold finger via bottom M3 tapped holes after wirebonding).
2. Seat the **PCB** (with pre-reflowed SMD vertical SMP connectors) into the Base recess (`0.15 mm` slip fit) and fasten internally using M2 pan-head screws.
3. Place the **Qubit Chip** (or pre-bonded Flip-Chip stack) onto the central coplanar pedestal (`Z = 0`) using cryogenic varnish (GE 7031 / Apiezon N) or perimeter clips.
4. Perform **GSG Al wirebonding** with 100% unobstructed tool clearance (neither Clamp Frame nor Qubit Cap is installed yet).
5. Slide the **OFHC Cu PCB Clamp Frame** straight down over the vertical SMP barrels onto the keyed dowel pins and torque the perimeter M2 bolts.
6. Lay `Ø0.5 mm` Indium wire into the gasket groove of the **Superconducting Al Qubit Cap**, seat onto the central stepped recess, and torque the 4 × M1.6 bolts.

## Quick Rebuild & Automated 3D Audit

```powershell
C:\Users\zx123\miniforge3\envs\qmetal\python.exe sample_holder\run_all.py
C:\Users\zx123\miniforge3\envs\qmetal\python.exe sample_holder\audit_mechanical_dfm.py
```
