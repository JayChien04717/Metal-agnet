# Chip10mm 24-Port Light-Tight Cryogenic Package (Holder + RF PCB)

Unified 24-port light-tight cryogenic sample holder & 4-layer RF interposer PCB for `10.0 × 10.0 mm` superconducting qubit chips (`10 mK` operation).

## Key Specifications

| Category | Parameter | Value |
|---|---|---|
| **Sample Holder** | Outer Dimensions / Mass | `68.0 × 64.0 × 6.50 mm` · **`138.78 g`** (`-64.4%` vs. solid Cu) |
| **Housing & Cap** | Materials | Au-plated OFHC Cu monoblock + `0.60 mm` Cu flush cover + bare Al 1100 SC cap (`-0.10 mm` recessed) |
| **RF Cavity** | Dimensions & Box Mode | `13.6 × 13.6 × 2.2 mm`, empty `TM110 = 15.59 GHz` |
| **RF PCB** | Stackup & Finish | 4-layer `1.05 mm` Rogers RO4350B buried stripline, strict Ni-free **ImAg** |
| **Connectors** | Bottom Vertical Launch | `24×` Non-Mag Vertical SMD SMP (`JyeBao SMP34TM-SB00`) |
| **Light-Tight Seal** | Double-Row Via Fence + Plated Cutout | `0.25 mm` VIPPO vias at `|x|, |y| = 6.95 / 8.05 mm` (`TE10 ~ 156 / 218 GHz`) + `25 µm` plated cutout (`0.075 mm`/side to `10.50 mm` pedestal) + `Ø0.40 mm` Indium wire gasket |
| **Fridge Mount** | Cold-Plate Grid | `4× Ø3.4 mm` M3 thru-holes (`60 × 20 mm`: Bluefors MXC & `QMC-CRYOBRD-03`) |
| **Verification** | 3D Audit & HFSS | **0 issues** (`0.00000 mm³` B-rep & FreeCAD); HFSS via-fence reflection `< -51 dB` (`Δφ < 0.06°` @ 12 GHz) |

---

## 1. Dimensions & Technical Datasheet

![24-Port Light-Tight Datasheet and Orthographic Dimensions](fig/datasheet.png)

## 2. 3D PBR Exploded View (Top-Down & Bottom-Up)

![24-Port Light-Tight 3D Exploded View](fig/exploded_view.png)

## 3. Mechanical & Cryogenic Cross-Section

![24-Port Light-Tight Cross-Section](fig/cross_section.png)

## 4. RF PCB Layout, Double-Row Via Fence & Indium Gasket Section

![24-Port Light-Tight PCB Layout](fig/pcb_layout.png)

![Light-Tight Double-Row Via Fence Zoom](fig/lighttight_fence_zoom.png)

![Indium Gasket and Double-Row Via Fence Cross-Section](fig/section_fence_indium.png)

## 5. FreeCAD Assembly & HFSS Stripline-Through-Fence Verification

![FreeCAD Full Assembly](fig/freecad_1_full_assembly.png)

![FreeCAD Pedestal Gap Section](fig/freecad_5_section_y0_pedestal_gap.png)

![HFSS Fence Stripline S-Parameters](results/20261208T080239Z_hfss_fence_stripline/figures/fence_stripline_sparams.png)

> Notes: Cutout edge plating (`25 µm` GND) and VIPPO fill on both fence and coax-cage vias are fabrication requirements recorded in `output/fab_notes_lighttight.md`. Upstream Eccosorb / IR coax line filters are still required for TEM modes along the 24 striplines. Auxiliary STEP / FreeCAD / HFSS scripts live in [`scripts/`](scripts/).

## 6. Rebuild (`qmetal` environment)

```powershell
python sample_holder/chip10mm_24port_lighttight/build_pcb.py
python sample_holder/chip10mm_24port_lighttight/build_sample_holder.py
python sample_holder/scripts/audit_mechanical_dfm.py
```
