# Design5 — 2-Port Cryogenic Sample Holder

Compact 2-port cryogenic sample holder for `10.0 × 10.0 mm` Purcell-readout superconducting qubit chips (`10 mK` operation), paired with [`pcb/design5_2port/`](../../pcb/design5_2port/).

## Key Specifications

| Parameter | Value | Notes |
|---|---|---|
| Outer Dimensions | `48.0 × 30.0 × 6.10 mm` | Au-plated OFHC Cu monoblock + bare Al 1100 SC cap (`0.10 mm` recessed) |
| Total Mass | `56.64 g` (`-56.1%` vs. solid Cu) | Real 3-axis CNC R-fillets (`R 2.5 / 2.0 / 1.5 / 1.0 / 0.8 mm`) |
| Ports / Connectors | `2×` bottom Non-Mag Vertical SMD SMP | Opposite-side `-Z` launch |
| Cavity Box Mode | `12.50 GHz` (HFSS) | Clean `6–7 GHz` passband (`|S21| = -1.04 dB` end-to-end) |
| Fridge Mount | `4× Ø3.4 mm` M3 thru-holes (`40 × 20 mm`) | Bluefors MXC & `QMC-CRYOBRD-03` grid |
| Matching PCB | [`pcb/design5_2port/`](../../pcb/design5_2port/) | 2-layer `0.508 mm` RO4350B CPWG, Ni-free ImAg |

## 1. Dimensions & Technical Datasheet

![Design5 2-Port Datasheet and Orthographic Dimensions](fig/datasheet.png)

## 2. 3D PBR Exploded View (Top-Down & Bottom-Up)

![Design5 2-Port 3D Exploded View](fig/exploded_view.png)

## 3. Mechanical & Cryogenic Cross-Section

![Design5 2-Port Cross-Section](fig/cross_section.png)

## Rebuild (`qmetal` environment)

```powershell
python sample_holder/design5_2port/build_sample_holder.py
python sample_holder/scripts/audit_mechanical_dfm.py
```
