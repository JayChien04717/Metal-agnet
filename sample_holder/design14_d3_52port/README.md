# Design14 (`d = 3`) — 52-Port Flip-Chip Cryogenic Package (Holder + RF PCB)

Unified 52-port cryogenic sample holder & 4-layer `Rogers RO4350B` hybrid CPWG/stripline RF interposer PCB for the `d = 3` Surface-17 flip-chip processor (`24 × 24 mm` C-tier + `12 × 12 mm` Q-tier), directly compatible with [`../radiation_shield_xld400/`](../radiation_shield_xld400/).

## Key Specifications

| Category | Parameter | Value |
|---|---|---|
| **Sample Holder** | Outer Dimensions / Mass | `108.0 × 98.0 × 7.30 mm` · **`395.50 g`** (`-65.2%` vs. solid Cu) |
| **Housing & Cap** | Materials | Au-plated OFHC Cu monoblock + bare Al 1100 SC cap (`8×` grounded mode posts) |
| **RF PCB** | Stackup & Finish | 4-layer `1.05 mm` RO4350B (`88 × 88 mm`), `L1 CPWG + L3 stripline`, Ni-free **ImAg** |
| **Connectors** | Bottom Vertical Launch | `52×` Non-Mag Vertical SMD SMP (2-row staggered perimeter, `9.0 mm` min pitch) |
| **Fridge Mount** | Cold-Plate Grid | `4× Ø3.4 mm` M3 thru-holes (`100 × 60 mm`: Bluefors MXC & XLD400 shield carrier) |

## 1. Dimensions & Technical Datasheet

![Design14 52-Port Datasheet](fig/datasheet.png)

## 2. 3D PBR Exploded View

![Design14 52-Port 3D Exploded View](fig/exploded_view.png)

## 3. Mechanical & Cryogenic Cross-Section

![Design14 52-Port Cross-Section](fig/cross_section.png)

## 4. RF PCB Layout & 4-Layer Stackup

![Design14 52-Port PCB Layout](fig/pcb_layout.png)

![Design14 4-Layer Stackup Schematic](fig/stackup_4layer_schematic.png)

## 5. Rebuild (`qmetal` environment)

```powershell
python sample_holder/design14_d3_52port/build_pcb.py
python sample_holder/design14_d3_52port/build_sample_holder.py
python sample_holder/scripts/audit_mechanical_dfm.py
```
