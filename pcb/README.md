# Cryogenic Superconducting Qubit RF PCB Suite

Parametric Python-driven cryogenic RF interposer PCBs (`Rogers RO4350B`, Ni-free **ImAg** finish, bottom-side Non-Magnetic Vertical SMD SMP launches) + Ansys HFSS 3D Driven Modal / Eigenmode verification. Operating rules live in `skill/pcb/pcb_design.md`.

## Directory Structure

```text
pcb/
├── common/rf_pcb_utils.py        # Shared KiCad / DXF / DRC PCB engine
├── scripts/run_all.py            # Rebuild all 4 PCB layouts
├── design5_2port/                # 2-Port (10×10 mm chip, 2-layer RO4350B CPWG)
├── design6_8port/                # 8-Port (10×10 mm chip, YQuantum 4+4 bottom SMP)
├── chip10mm_24port/              # 24-Port (10×10 mm chip, 4-layer buried stripline)
├── design14_d3_52port/           # 52-Port d=3 Flip-Chip (24×24 + 12×12 mm, 4-layer)
└── hfss_sim/                     # HFSS 3D box-mode, S21, crosstalk, and 6.5 GHz EM field runs
```

## Quick Commands (`qmetal` environment)

```powershell
# Rebuild all PCB layouts (.kicad_pcb, .dxf, ports_manifest.json, fig/pcb_layout.png)
python pcb/scripts/run_all.py

# Run full 2-port Design5 end-to-end HFSS S21 & 6.5 GHz EM field map
python -I pcb/hfss_sim/sim_design5_full_package_s21_field.py
```

## Latest HFSS 3D EM Verification (`silicon_eps11p45`, εr = 11.45)

![Full 2-Port Design5 Package S21 and 6.5 GHz EM Fields](hfss_sim/results/fig_design5_full_package_s21_field.png)

![Option B Single-Transition PCB-to-Chip S21 and 6.5 GHz EM Fields](hfss_sim/results/fig_pcb_to_chip_s21_and_field.png)

- **Single-Transition PCB-to-Chip (`6–7 GHz`):** `|S21| = -0.34 dB @ 6.5 GHz` (`min -0.40 dB`), `|S11| = -11.6 dB` (`pcb/hfss_sim/results/optionB_pcb_to_chip.s2p`).
- **Full 2-Port Design5 Package (`SMP1 → PCB → Chip → PCB → SMP2`, `6–7 GHz`):** `|S21| = -1.04 dB`, smooth passband with zero cavity box modes (`pcb/hfss_sim/results/design5_full_package_2port.s2p`).
- **HFSS Cavity Box Modes:** Design5 `12.50 GHz`, Design6 `12.35 GHz` (shrunk to `17.38 GHz` empty `TM110`), Design14 `7.14 GHz` with 8 mode-suppression posts (`pcb/hfss_sim/results/fig_box_modes_hfss.png`).
