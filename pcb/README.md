# `pcb` — Superconducting Qubit SMD-SMP RF PCB & HFSS EM Verification Suite

This folder provides an **AI-agent-friendly, Python-driven open-source RF PCB design, DRC, and Ansys HFSS 3D EM verification pipeline** for superconducting qubit packaging using **Surface-Mount (SMD) Vertical SMP connectors** across all three target chips (`Design5`, `Design6`, and `Design14 d=3`).

## Tools & Environment

- **Python environment:** `qmetal` (`C:\Users\zx123\miniforge3\envs\qmetal\python.exe`)
- **PCB generation & DRC:** `kiutils` (native KiCad 8 `.kicad_pcb` with real SMD Vertical SMP footprints), `ezdxf` (layered `.dxf`), `shapely` + `scipy` (analytical Wadell/Ghione CPWG & Stripline $Z_0$ solver, smooth circular-arc bends $R \ge 3W$, curve-following via fences, automated microwave DRC), `gdstk` + `matplotlib`.
- **3D EM Verification:** Ansys **AEDT 2021 R2 (HFSS 3D)** via native COM (`pyEPR.ansys.HfssApp`, `D:/HFSS_temp` scratch, `silicon_eps11p45` $\varepsilon_r = 11.45$, Rogers RO4350B $\varepsilon_r = 3.66$, $\tan\delta = 0.0037$).

## Design Comparison Matrix (All SMD Vertical SMP — Zero Board Overhang)

| Folder | Target Chip | Ports (All SMD Vertical SMP) | Stackup | Board Size | $Z_0$ (Ω) | Vias | Wirebonds | DRC |
|---|---|---|---|---|---|---:|---:|---|
| [`design5_2port/`](design5_2port/) | Design5 Purcell (`10×10 mm`, 6–7 GHz) | 2× SMD Vertical SMP at `(±11.5, 0) mm` | 2-layer RO4350B 20 mil (`0.508 mm`) | `30×20 mm` | `49.86` | 87 | 32 | **PASS** |
| [`design6_8port/`](design6_8port/) | Design6 2Q+TC CZ (`10×10 mm`, 4.4–7.0 GHz) | 8× SMD Vertical SMP (2/side, `12.3 mm` min pitch) | 2-layer RO4350B 20 mil (`0.508 mm`) | `38×38 mm` | `49.86` | 279 | 44 | **PASS** |
| [`design14_d3_52port/`](design14_d3_52port/) | Design14 `d=3` Surface-17 Flip-Chip (`24×24` C-tier + `12×12` Q-tier) | 51 active / 52× SMD Vertical SMP (2-row staggered, `9.00 mm` min pitch, `11.31 mm` corners) | 4-layer RO4350B (`1.05 mm`: L1 CPWG + L2 GND + L3 Stripline + L4 GND) | `88×88 mm` | `50.25 / 50.33` | 910 | 158 | **PASS** |

## Ansys HFSS 3D EM Verification Summary ([`hfss_sim/`](hfss_sim/))

1. **3D Eigenmode Box-Mode Verification** ([`hfss_sim/sim_box_modes.py`](hfss_sim/sim_box_modes.py), [`hfss_sim/results/fig_box_modes_hfss.png`](hfss_sim/results/fig_box_modes_hfss.png)):
   - **Design5 (2-port, perimeter-bonded chip GND):** `12.50, 14.20, 14.27, 15.12 GHz` — cleanly clear of 6–7 GHz readout (nearly 2× margin).
   - **Design6 (8-port, perimeter-bonded chip GND + Cu RF septa):** `12.35, 14.18, 14.29, 15.07 GHz` — cleanly clear of 4.4–7.0 GHz qubit & readout bands.
   - **Design14 `d=3` Flip-Chip (`24×24 mm` C-tier):** Open `28×28 mm` cavity puts two modes right in the readout band (`7.04, 7.11 GHz`). Adding 4 grounded top corner posts pushes the top cavity mode to `7.55 / 8.08 / 8.12 GHz`, while HFSS reveals a `7.14 GHz` backside relief cavity mode (and proves that removing backside relief creates a `2.57 GHz` Si parallel-plate mode — demonstrating why `≥ 20 mm` interposers require C-tier TSVs for `> 9 GHz` backside clearance).
   - *Key finding:* Without perimeter ground wirebonds tying the chip GND to the enclosure, a floating `10×10 mm` chip ground creates a `4.79 GHz` patch-antenna mode.
2. **3D Driven Modal: Design5 SMD SMP + PCB + 2× JEDEC4 Wirebonds + Si Chip** ([`hfss_sim/results/fig_design5_s21_s11.png`](hfss_sim/results/fig_design5_s21_s11.png), [`design5_2port_thru.s2p`](hfss_sim/results/design5_2port_thru.s2p)):
   - Broadband `0 dB` transmission from 1–5 GHz, `min |S21| = -1.6 dB` across 6–7 GHz (`|S11| = -30 dB` at 2 GHz and 8.1 GHz), with mild `-5.3 dB` mid-band reflection dominated by the 1.1 mm wirebond series inductance (`~0.55 nH`).
3. **3D Driven Modal 4-Port Crosstalk: Design6 Adjacent West Pair (`P1 Q1_XY` & `P2 Q1_Flux`)** ([`hfss_sim/results/fig_design6_crosstalk.png`](hfss_sim/results/fig_design6_crosstalk.png), [`design6_crosstalk.s4p`](hfss_sim/results/design6_crosstalk.s4p)):
   - **Through transmission (`1–7 GHz`):** Flat **`-0.01 dB` at 1 GHz** and **`-0.35 dB` worst-case across 4–7 GHz** (3× parallel JEDEC4 wirebonds + grounded SMD SMP coax + 45° CPWG fan-out).
   - **Return loss (`|S11|`):** `-31 dB` at 1 GHz, **`< -14.5 dB` across 4.4–4.8 GHz**, **`< -13.8 dB` across 6.7–7.0 GHz**.
   - **Adjacent-port crosstalk (with 2 mm Cu RF septum + centerline via wall):** **`-51 dB` at 1 GHz**, **`-35 dB` in the 4.4–4.8 GHz qubit band**, and **`-19.8 dB` NEXT / `-20.9 dB` FEXT** at 7.0 GHz.

## Quick Rebuild

```powershell
C:\Users\zx123\miniforge3\envs\qmetal\python.exe pcb\run_all.py
C:\Users\zx123\miniforge3\envs\qmetal\python.exe pcb\hfss_sim\sim_box_modes.py
C:\Users\zx123\miniforge3\envs\qmetal\python.exe pcb\hfss_sim\sim_design6_crosstalk_clean.py
```
