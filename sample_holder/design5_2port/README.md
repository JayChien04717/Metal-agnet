# Design5 — 2-Port Cryogenic Package (Holder + RF PCB)

Unified 2-port cryogenic sample holder & 2-layer `Rogers RO4350B` CPWG RF interposer PCB for `10.0 × 10.0 mm` Purcell-readout superconducting qubit chips (`10 mK` operation).

## Key Specifications

| Category | Parameter | Value |
|---|---|---|
| **Sample Holder** | Outer Dimensions / Mass | `48.0 × 30.0 × 6.10 mm` · **`56.64 g`** (`-56.1%` vs. solid Cu) |
| **Housing & Cap** | Materials | Au-plated OFHC Cu monoblock + bare Al 1100 SC cap (`-0.10 mm` recessed) |
| **RF PCB** | Stackup & Finish | 2-layer `0.508 mm` RO4350B CPWG (`50 Ω`), strict Ni-free **ImAg** |
| **Connectors** | Bottom Vertical Launch | `2×` Non-Mag Vertical SMD SMP (`-Z` launch) |
| **HFSS Verification** | Broadband `S21` & Box Mode | Full package `6–7 GHz |S21| = -1.04 dB`, cavity box mode `12.50 GHz` ([`../hfss_sim/`](../hfss_sim/)) |
| **Fridge Mount** | Cold-Plate Grid | `4× Ø3.4 mm` M3 thru-holes (`40 × 20 mm`: Bluefors MXC & `QMC-CRYOBRD-03`) |

## 1. Dimensions & Technical Datasheet

![Design5 2-Port Datasheet](fig/datasheet.png)

## 2. 3D PBR Exploded View

![Design5 2-Port 3D Exploded View](fig/exploded_view.png)

## 3. Mechanical & Cryogenic Cross-Section

![Design5 2-Port Cross-Section](fig/cross_section.png)

## 4. RF PCB Layout

![Design5 2-Port PCB Layout](fig/pcb_layout.png)

## 5. Rebuild (`qmetal` environment)

```powershell
python sample_holder/design5_2port/build_pcb.py
python sample_holder/design5_2port/build_sample_holder.py
python sample_holder/scripts/audit_mechanical_dfm.py
```
