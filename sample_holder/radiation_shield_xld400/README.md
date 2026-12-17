# `radiation_shield_xld400` — Professional Lightweight Lowered 3-Layer Cryogenic Radiation & Magnetic Shield for Bluefors XLD400

Parametric `build123d` / OpenCASCADE 3D CAD suite for a **lightweight (`6.16 kg`, `-37.1%` vs `9.79 kg` baseline), minimized-MXC-footprint, lowered 3-layer nested radiation & magnetic shield** tailored to the **Bluefors XLD400-SDL-EXT-CP** dilution refrigerator (`so01144_asm.stp`):

- **Monolithic Vacuum-Vented OFHC Copper Lowering Pedestal (`01_mxc_lowering_pedestal_cu`, `890.6 g`):**
  - **Minimized MXC Contact Foot:** **`Ø100 × 7 mm`** (`-76%` MXC footprint area vs `Ø206 mm` flange), bolted with **8/8 exact XLD400 MXC M4 holes** distributed 360° around `(u = -140, v = +60) mm` (`R = 38.7..44.7 mm`).
  - **Integral `Ø58/48 × 72 mm` Lowering Cylinder:** Eliminates an entire bolted cryogenic joint (`832.5 mm²` OFHC Cu cross-section → `23.1 mW/K` at 20 mK), includes **`4× Ø8 mm` radial vacuum pump-out vent holes** (zero trapped air / virtual leaks) + `4×` radial M3 coax-clamp holes, and provides an **unobstructed 360° × 72 mm RF coax routing & mounting zone** with **100% open overhead access** above all 4 coax entry slots.
- **Ribbed & Pocketed 14 mm 3-Can Hub (`02_shield_hub_flange_cu`, `1841.9 g`, `-42.6%`):** 4 continuous full-thickness (`14 mm`) OFHC Cu radial thermal spokes directly feed the 4 tubular thermal columns (`R = 61.5 mm`), with blind top-face weight-relief pockets leaving a continuous light-tight floor and stepped seats for all 3 cans.
- **Precision Thin-Wall Nested Cans with Reinforced Top Mounting Collars:**
  - **L1 Inner (`09`, `1024.8 g`):** Au-plated OFHC Cu + IR-black interior — `1.2 mm` body wall, `1.5 mm` bottom, `2.4 mm × 12 mm` reinforced top collar.
  - **L2 Middle (`10`, `430.3 g`):** Superconducting Al 6061-T6 ($T_c \approx 1.2\,\text{K}$) — `1.5 mm` body wall (`30,000×` London penetration depth), `2.0 mm` bottom, `2.4 mm × 12 mm` reinforced top collar.
  - **L3 Outer (`11`, `995.5 g`):** H₂-annealed Cryoperm 10 — `1.0 mm` standard sheet wall, `1.0 mm` bottom, `2.0 mm × 12 mm` reinforced top collar.
- **True 3D Zero Line-of-Sight Coax Labyrinth (`03`, `04`, `491.1 g`):** `2.0 mm` IR-black OFHC Cu baffles, **`8.0 mm` vertical coax bend channels**, hollow `Ø34 mm` central IR-black blocker post, and `4×` `1.5 mm` quadrant cross-fins (100% diagonal cross-axis optical isolation).
- **Full Inverted 52-Port Sample Holder + 8 Demo RF Coax Assemblies (`12_demo_rf_coax_cables`):**
  - **Direct mount:** [`design14_d3_52port`](../design14_d3_52port/) (`108×98 mm`, full 4-layer PCB + 52 gold SMD vertical SMPs + C-tier/Q-tier Flip-Chip + Local SC Al Qubit Cap).
  - **8× Demo UT-047 (`Ø1.19 mm`) Semi-Rigid RF Coax Assemblies:** 2 per quadrant (1 outer-row + 1 inner-row SMP), exact `R = 2.6 mm` filleted 3D bends from gold SMP female plugs through the labyrinth into the 72 mm open lowering zone to gold SMA connectors (`>= 2.81 mm` verified 3D clearance to all labyrinth/hub walls).
  - **Bolt-in Sub-Adapters (`07`, `08`):** Also supports [`chip10mm_24port_lighttight`](../chip10mm_24port_lighttight/), [`design6_8port`](../design6_8port/), and [`design5_2port`](../design5_2port/).

## 1. Bluefors XLD400 Integration & 20 mK Thermal Summary

| Parameter | Value | Notes |
|---|---|---|
| Mount Center on XLD400 MXC | `(u = -140.0, v = +60.0) mm` (`X = -56.6, Z = -141.4 mm`) | **8/8 exact MXC M4 holes** matched on `Ø100 mm` foot |
| MXC Contact Foot | **`Ø100.0 × 7.0 mm`** (`-76%` area vs `Ø206 mm`) | Clears `A02441` by **`+62.0 mm`** at MXC (`+25.5 mm` at lowered hub), Still wall by **`+23.2 mm`** |
| Open RF Cable Mounting Zone | **`72.0 mm` tall × 360° open** (`Z = -7.0 .. -79.0 mm`) | Zero overhead flange blocking the `R = 50..62 mm` coax slots |
| Total Shield Height | **`250.0 mm`** (`Y = -1056.7` to `-1306.7 mm`) | **`285.0 mm`** clearance to Still bottom, **`+120.0 mm`** extra slide-off margin |
| Total Mass (52-Port Config) | **`6.16 kg`** (`6155.2 g`) | **`-37.1%` lighter** (`-3.63 kg` saved vs `9.79 kg` un-lowered baseline!) |
| 20 mK Thermal Conductance (OFHC Cu, $k = 2.0\,\text{W/(m·K)}$) | Pedestal **`23.1 mW/K`**, 4× Columns **`6.0 mW/K`**, Series **`4.73 mW/K`** | $\Delta T = 0.21\,\text{mK}$ @ `1 µW` (`2.11 mK` @ heavy `10 µW` load); 1 fewer bolted joint |

## 2. Automated 3D B-Rep Audit Summary (`output/audit_report.json`)

- **21 / 21 structural 3D B-rep pairs:** **`0.00000 mm³`** overlap (**0 issues**).
- **7 / 7 demo RF coax 3D clearance checks:**
  - `16.92 mm` to Monolithic MXC Lowering Pedestal
  - `2.81 mm` to Shield Hub Flange, Mid Baffle, and Bot Baffle + Cross-Fins
  - `7.20 mm` to Carrier Ring, `14.91 mm` to Inner Cu Can, `27.69 mm` to Thermal Columns

## 3. Key Output Files

- **Full 3D Assembly (52-Port Holder + 52 SMPs + 8 Demo RF Cables):** [`output/full_assembly_52port.step`](output/full_assembly_52port.step)
- **Monolithic Vented MXC Pedestal:** [`output/01_mxc_lowering_pedestal_cu.step`](output/01_mxc_lowering_pedestal_cu.step)
- **Ribbed 3-Can Hub Flange:** [`output/02_shield_hub_flange_cu.step`](output/02_shield_hub_flange_cu.step)
- **Engineering & 3D Cutaway Figures:**
  - [`fig/shield_engineering_views.png`](fig/shield_engineering_views.png)
  - [`fig/xld400_fridge_integration.png`](fig/xld400_fridge_integration.png)
  - [`fig/shield_3d_cutaway_rf_demo.png`](fig/shield_3d_cutaway_rf_demo.png)

## 4. Rebuild & Automated 3D Audit

```powershell
C:\Users\zx123\miniforge3\envs\qmetal\python.exe sample_holder\radiation_shield_xld400\build_radiation_shield.py
C:\Users\zx123\miniforge3\envs\qmetal\python.exe sample_holder\radiation_shield_xld400\audit_and_render.py
```
