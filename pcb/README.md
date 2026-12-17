# Cryogenic Superconducting Qubit RF PCB Suite

Parametric Python-driven cryogenic RF interposer PCBs (`Rogers RO4350B`, Ni-free **ImAg** finish, bottom-side Non-Magnetic Vertical SMD SMP launches) + Ansys HFSS 3D Driven Modal / Eigenmode verification. Operating and folder-standard rules live in [`skill/pcb/pcb_design.md`](../skill/pcb/pcb_design.md).

## Package Catalog (Click Any Package for Layout, Specs & Figures)

| Package | Ports | Chip Size | Stackup | Matching Sample Holder |
|---|---:|---|---|---|
| [`design5_2port/`](design5_2port/) | 2 | `10 × 10 mm` | 2-layer `0.508 mm` RO4350B CPWG | [`sample_holder/design5_2port/`](../sample_holder/design5_2port/) |
| [`design6_8port/`](design6_8port/) | 8 | `10 × 10 mm` | 4-layer `1.05 mm` buried stripline | [`sample_holder/design6_8port/`](../sample_holder/design6_8port/) |
| [`chip10mm_24port_lighttight/`](chip10mm_24port_lighttight/) | 24 | `10 × 10 mm` | 4-layer `1.05 mm` buried stripline + double-row VIPPO via fence + plated cutout | [`sample_holder/chip10mm_24port_lighttight/`](../sample_holder/chip10mm_24port_lighttight/) |
| [`design14_d3_52port/`](design14_d3_52port/) | 52 | `24×24 + 12×12 mm` | 4-layer `1.05 mm` hybrid CPWG + buried stripline | [`sample_holder/design14_d3_52port/`](../sample_holder/design14_d3_52port/) |

## Standard Directory Layout

```text
pcb/
├── common/rf_pcb_utils.py            # Shared KiCad / DXF / DRC PCB engine
├── scripts/run_all.py                # Rebuild all 4 PCB layouts
├── <package>/
│   ├── README.md                     # Embedded layout, stackup/fence figs, specs & build command
│   ├── build_pcb.py                  # Parametric KiCad / DXF / DRC builder
│   ├── package_params.json           # Single source of truth shared with sample_holder/<package>/
│   ├── fig/                          # Tracked layout & cross-section figures (pcb_layout.png, ...)
│   ├── scripts/                      # Optional auxiliary STEP / FreeCAD / HFSS helper scripts
│   └── output/                       # Local only (gitignored: .kicad_pcb, .dxf, DRC, manifests)
└── hfss_sim/                         # Shared HFSS 3D box-mode, S21, crosstalk & EM field runs
```

## Quick Commands (`qmetal` environment)

```powershell
# Rebuild all 4 PCB layouts (.kicad_pcb, .dxf, ports_manifest.json, fig/pcb_layout.png)
python pcb/scripts/run_all.py

# Run full 2-port Design5 end-to-end HFSS S21 & 6.5 GHz EM field map
python -I pcb/hfss_sim/sim_design5_full_package_s21_field.py
```

## Latest HFSS 3D EM Verification (`silicon_eps11p45`, εr = 11.45)

![Full 2-Port Design5 Package S21 and 6.5 GHz EM Fields](hfss_sim/results/fig_design5_full_package_s21_field.png)

![Option B Single-Transition PCB-to-Chip S21 and 6.5 GHz EM Fields](hfss_sim/results/fig_pcb_to_chip_s21_and_field.png)

- **Single-Transition PCB-to-Chip (`6–7 GHz`):** `|S21| = -0.34 dB @ 6.5 GHz` (`min -0.40 dB`), `|S11| = -11.6 dB` (`pcb/hfss_sim/results/optionB_pcb_to_chip.s2p`).
- **Full 2-Port Design5 Package (`SMP1 → PCB → Chip → PCB → SMP2`, `6–7 GHz`):** `|S21| = -1.04 dB`, smooth passband with zero cavity box modes (`pcb/hfss_sim/results/design5_full_package_2port.s2p`).
- **24-Port Light-Tight Via Fence (`6–12 GHz`):** `< -51 dB` reflection floor, `< 0.06°` phase shift (`pcb/chip10mm_24port_lighttight/results/20261208T080239Z_hfss_fence_stripline/`).
- **HFSS Cavity Box Modes:** Design5 `12.50 GHz`, Design6 `12.35 GHz` (`17.38 GHz` empty `TM110`), Design14 `7.14 GHz` with 8 mode-suppression posts (`pcb/hfss_sim/results/fig_box_modes_hfss.png`).
