# Design14 (`d = 3`) — 52-Port Flip-Chip Surface-17 Sample Holder

High-density 52-port cryogenic sample holder for the `d = 3` Surface-17 flip-chip processor (`24 × 24 mm` C-tier + `12 × 12 mm` Q-tier), paired with [`pcb/design14_d3_52port/`](../../pcb/design14_d3_52port/) and directly compatible with [`../radiation_shield_xld400/`](../radiation_shield_xld400/).

## Key Specifications

| Parameter | Value | Notes |
|---|---|---|
| Outer Dimensions | `108.0 × 98.0 × 7.30 mm` | Au-plated OFHC Cu monoblock + bare Al 1100 SC cap (`0.10 mm` recessed) |
| Total Mass | `395.50 g` (`-65.2%` vs. solid Cu) | Real 3-axis CNC R-fillets, `0.00000 mm³` interference verified |
| Ports / Connectors | `52×` bottom Non-Mag Vertical SMD SMP | 2-row staggered perimeter array (`9.0 mm` min pitch) |
| Cavity & Mode Posts | `28.0 × 28.0 × 2.0 mm` | `8×` grounded Al mode-suppression posts + Indium wire gasket |
| Fridge Mount | `4× Ø3.4 mm` M3 thru-holes (`100 × 60 mm`) | Direct Bluefors MXC grid & XLD400 radiation shield carrier ring |
| Matching PCB | [`pcb/design14_d3_52port/`](../../pcb/design14_d3_52port/) | 4-layer RO4350B CPWG + buried stripline, Ni-free ImAg |

## 1. Dimensions & Technical Datasheet

![Design14 52-Port Datasheet and Orthographic Dimensions](fig/datasheet.png)

## 2. 3D PBR Exploded View (Top-Down & Bottom-Up)

![Design14 52-Port 3D Exploded View](fig/exploded_view.png)

## 3. Mechanical & Cryogenic Cross-Section

![Design14 52-Port Cross-Section](fig/cross_section.png)

## Rebuild (`qmetal` environment)

```powershell
python sample_holder/design14_d3_52port/build_sample_holder.py
python sample_holder/scripts/audit_mechanical_dfm.py
```
