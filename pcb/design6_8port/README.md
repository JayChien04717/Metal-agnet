# Design6 — 8-Port Cryogenic RF PCB (YQuantum Footprint)

4-layer `Rogers RO4350B` (`1.05 mm`, Ni-free **ImAg**) buried-stripline RF interposer PCB for `10.0 × 10.0 mm` superconducting qubit chips, paired with [`sample_holder/design6_8port/`](../../sample_holder/design6_8port/).

## Key Specifications

| Parameter | Value |
|---|---|
| Substrate & Stackup | 4-layer Rogers RO4350B (`1.05 mm`), `L1 GND / L2 GND / L3 50 Ω buried stripline / L4 GND` |
| Surface Finish | Immersion Silver (ImAg), strict Ni-free |
| Ports / Connectors | `8×` bottom Non-Mag Vertical SMD SMP (`4 + 4` columns at `6.0 mm` pitch) |
| HFSS Verification | Adjacent-port crosstalk & box-mode verified ([`../hfss_sim/`](../hfss_sim/)) |
| Matching Holder | [`sample_holder/design6_8port/`](../../sample_holder/design6_8port/) |

## PCB Layout

![Design6 8-Port PCB Layout](fig/pcb_layout.png)

## Rebuild (`qmetal` environment)

```powershell
python pcb/design6_8port/build_pcb.py
```
