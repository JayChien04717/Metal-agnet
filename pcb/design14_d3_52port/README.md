# Design14 (`d = 3`) — 52-Port Flip-Chip Cryogenic RF PCB

4-layer `Rogers RO4350B` (`1.05 mm`, Ni-free **ImAg**) hybrid CPWG + buried-stripline RF interposer PCB for the `d = 3` Surface-17 flip-chip processor (`24 × 24 mm` C-tier + `12 × 12 mm` Q-tier), paired with [`sample_holder/design14_d3_52port/`](../../sample_holder/design14_d3_52port/).

## Key Specifications

| Parameter | Value |
|---|---|
| Substrate & Stackup | 4-layer Rogers RO4350B (`1.05 mm`, `88 × 88 mm`), alternating `L1 CPWG` + `L3 buried stripline` |
| Surface Finish | Immersion Silver (ImAg), strict Ni-free |
| Ports / Connectors | `52×` bottom Non-Mag Vertical SMD SMP (2-row staggered perimeter, `9.0 mm` min pitch) |
| Chip Cutout | `24.4 × 24.4 mm` (`0.20 mm`/side thermal contraction clearance) |
| Matching Holder | [`sample_holder/design14_d3_52port/`](../../sample_holder/design14_d3_52port/) |

## 1. PCB Layout

![Design14 52-Port PCB Layout](fig/pcb_layout.png)

## 2. 4-Layer Stackup Schematic

![Design14 4-Layer Stackup Schematic](fig/stackup_4layer_schematic.png)

## Rebuild (`qmetal` environment)

```powershell
python pcb/design14_d3_52port/build_pcb.py
```
