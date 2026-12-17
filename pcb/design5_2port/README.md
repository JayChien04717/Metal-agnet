# Design5 — 2-Port Cryogenic RF PCB

2-layer `Rogers RO4350B` (`0.508 mm`, Ni-free **ImAg**) CPWG RF interposer PCB for `10.0 × 10.0 mm` Purcell-readout superconducting qubit chips, paired with [`sample_holder/design5_2port/`](../../sample_holder/design5_2port/).

## Key Specifications

| Parameter | Value |
|---|---|
| Substrate & Stackup | 2-layer Rogers RO4350B (`0.508 mm`), `50 Ω` CPWG (`W = 0.88 mm`, `G = 0.22 mm`) |
| Surface Finish | Immersion Silver (ImAg), strict Ni-free |
| Ports / Connectors | `2×` bottom Non-Mag Vertical SMD SMP (`-Z` launch) |
| HFSS Verification | Full package `6–7 GHz |S21| = -1.04 dB`, cavity box mode `12.50 GHz` ([`../hfss_sim/`](../hfss_sim/)) |
| Matching Holder | [`sample_holder/design5_2port/`](../../sample_holder/design5_2port/) |

## PCB Layout

![Design5 2-Port PCB Layout](fig/pcb_layout.png)

## Rebuild (`qmetal` environment)

```powershell
python pcb/design5_2port/build_pcb.py
```
