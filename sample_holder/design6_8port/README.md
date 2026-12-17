# Design6 — 8-Port Cryogenic Package (YQuantum Footprint, Holder + RF PCB)

Unified 8-port cryogenic sample holder (`37.5 × 45.7 mm` YQuantum footprint) & 4-layer `Rogers RO4350B` buried-stripline RF interposer PCB (`10 mK` operation). Detailed engineering spec lives in [DESIGN6_8PORT_SPEC.md](DESIGN6_8PORT_SPEC.md).

## Key Specifications

| Category | Parameter | Value |
|---|---|---|
| **Sample Holder** | Outer Dimensions / Mass | `37.5 × 45.7 × 6.10 mm` · **`50.36 g`** (`-67.2%` vs. solid Cu) |
| **Housing & Cap** | Materials | Au-plated OFHC Cu monoblock + bare Al 1100 SC cap (`-0.10 mm` recessed) |
| **RF PCB** | Stackup & Finish | 4-layer `1.05 mm` RO4350B buried stripline, strict Ni-free **ImAg** |
| **Connectors** | Bottom Vertical Launch | `8×` Non-Mag Vertical SMD SMP (`4 + 4` columns at `6.0 mm` pitch) |
| **Cavity & Thermal** | Box Mode & Thermal Sim | Empty `TM110 = 17.38 GHz` (`12.35 GHz` loaded); FEniCSx thermal sim in [`../thermal_test/`](../thermal_test/) |
| **Fridge Mount** | Multi-Grid M3 Flanges | Fits `10×10`, `20×20`, and `30×40 mm` cold-plate grids |

## 1. Dimensions & Technical Datasheet

![Design6 8-Port Datasheet](fig/datasheet.png)

## 2. 3D PBR Exploded View

![Design6 8-Port 3D Exploded View](fig/exploded_view.png)

## 3. Mechanical & Cryogenic Cross-Section

![Design6 8-Port Cross-Section](fig/cross_section.png)

## 4. RF PCB Layout

![Design6 8-Port PCB Layout](fig/pcb_layout.png)

## 5. Studio PBR & Macro Detail Views

![Design6 4-Panel PBR Studio](fig/design6_pbr_studio_4panel.png)

![Design6 Macro Details](fig/design6_pbr_macro_details.png)

## 6. Rebuild (`qmetal` environment)

```powershell
python sample_holder/design6_8port/build_pcb.py
python sample_holder/design6_8port/build_sample_holder.py
python sample_holder/scripts/audit_mechanical_dfm.py
```
