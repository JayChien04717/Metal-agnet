# Chip10mm 24-Port Light-Tight Cryogenic Sample Holder

24-port light-tight cryogenic sample holder for `10.0 × 10.0 mm` superconducting qubit chips (`10 mK` operation), paired with [`pcb/chip10mm_24port_lighttight/`](../../pcb/chip10mm_24port_lighttight/).

## Key Specifications

| Parameter | Value | Notes |
|---|---|---|
| Outer Dimensions | `68.0 × 64.0 × 6.50 mm` | Au-plated OFHC Cu monoblock base + `0.60 mm` Cu flush cover + bare Al 1100 SC cap |
| Total Mass | `138.78 g` (`-64.4%` vs. solid Cu) | Cu body `68.32 g` + flush cover + bare Al 1100 cap (`0.10 mm` recessed) |
| Ports / Connectors | `24×` bottom Non-Mag Vertical SMD SMP | JyeBao SMP34TM-SB00 (`-Z` bottom launch) |
| Chip Cavity & Mode | `13.6 × 13.6 × 2.2 mm` | Empty `TM110 = 15.59 GHz` |
| Light-Tight Sealing | Indium wire gasket + double-row VIPPO via fence + plated cutout | Pedestal `10.50 mm` (`0.075 mm`/side clearance to `25 µm` plated cutout wall) |
| Fridge Mount | `4× Ø3.4 mm` M3 thru-holes (`60 × 20 mm`) | Direct Bluefors MXC & `QMC-CRYOBRD-03` grid |
| Matching PCB | [`pcb/chip10mm_24port_lighttight/`](../../pcb/chip10mm_24port_lighttight/) | 4-layer RO4350B buried stripline, Ni-free ImAg |

## 1. Dimensions & Technical Datasheet

![24-Port Light-Tight Datasheet and Orthographic Dimensions](fig/datasheet.png)

## 2. 3D PBR Exploded View (Top-Down & Bottom-Up)

![24-Port Light-Tight 3D Exploded View](fig/exploded_view.png)

## 3. Mechanical & Cryogenic Cross-Section

![24-Port Light-Tight Cross-Section](fig/cross_section.png)

> Detailed FreeCAD assembly views, Indium gasket / double-row via-fence sections, and HFSS stripline-through-fence S-parameters are documented in [`pcb/chip10mm_24port_lighttight/README.md`](../../pcb/chip10mm_24port_lighttight/README.md).

## Rebuild (`qmetal` environment)

```powershell
python sample_holder/chip10mm_24port_lighttight/build_sample_holder.py
python sample_holder/scripts/audit_mechanical_dfm.py
```
