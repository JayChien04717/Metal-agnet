# Design6 — 8-Port Cryogenic Sample Holder (YQuantum Footprint)

Compact 8-port cryogenic sample holder matching the `37.5 × 45.7 mm` YQuantum footprint (`10 mK` operation), paired with [`pcb/design6_8port/`](../../pcb/design6_8port/). Full engineering specification lives in [DESIGN6_8PORT_SPEC.md](DESIGN6_8PORT_SPEC.md).

## Key Specifications

| Parameter | Value | Notes |
|---|---|---|
| Outer Dimensions | `37.5 × 45.7 × 6.10 mm` | Au-plated OFHC Cu monoblock + bare Al 1100 SC cap (`0.10 mm` recessed) |
| Total Mass | `50.36 g` (`-67.2%` vs. solid Cu) | Real 3-axis CNC R-fillets, `0.00000 mm³` interference verified |
| Ports / Connectors | `8×` bottom Non-Mag Vertical SMD SMP | `4 + 4` parallel columns at `6.0 mm` pitch |
| Cavity Box Mode | `17.38 GHz` empty `TM110` (`12.35 GHz` loaded) | `4×` corner Eccosorb IR-absorber pockets + Indium wire gasket |
| Fridge Mount | Integrated multi-grid M3 holes/slots | Fits `10×10`, `20×20`, and `30×40 mm` cold-plate grids |
| Matching PCB | [`pcb/design6_8port/`](../../pcb/design6_8port/) | 4-layer RO4350B buried stripline, Ni-free ImAg |

## 1. Dimensions & Technical Datasheet

![Design6 8-Port Datasheet and Orthographic Dimensions](fig/datasheet.png)

## 2. 3D PBR Exploded View (Top-Down & Bottom-Up)

![Design6 8-Port 3D Exploded View](fig/exploded_view.png)

## 3. Mechanical & Cryogenic Cross-Section

![Design6 8-Port Cross-Section](fig/cross_section.png)

## 4. Studio PBR & Macro Detail Views

![Design6 4-Panel PBR Studio](fig/design6_pbr_studio_4panel.png)

![Design6 Macro Details](fig/design6_pbr_macro_details.png)

## Rebuild (`qmetal` environment)

```powershell
python sample_holder/design6_8port/build_sample_holder.py
python sample_holder/scripts/audit_mechanical_dfm.py
```
