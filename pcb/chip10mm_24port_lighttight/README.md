# Chip10mm 24-Port Light-Tight Cryogenic RF PCB

Status: **draft, HFSS stripline-through-fence verified; optical / qubit T1 test pending**.

4-layer `Rogers RO4350B` (`1.05 mm`, Ni-free **ImAg**) buried-stripline RF interposer PCB for `10.0 × 10.0 mm` superconducting qubit chips, featuring a **double-row VIPPO via fence** flanking the Indium gasket groove and **25 µm plated cutout sidewalls** to block IR / mm-wave light propagation through the PCB dielectric. Paired with [`sample_holder/chip10mm_24port_lighttight/`](../../sample_holder/chip10mm_24port_lighttight/).

## 1. Key Light-Tight Design Features (`package_params.json → pcb.light_tight`)

| Item | Value | Notes |
|---|---|---|
| Gasket via fence | 2 rows at `|x|, |y| = 6.95` and `8.05 mm` | Flanking the Indium groove (`7.25–7.75 mm`), under the cap wall |
| Fence vias | `0.25 mm` drill / `0.50 mm` pad, L1–L4 GND, VIPPO | `0.55–0.60 mm` pitch; total board vias = `460` |
| Slot TE10 cutoff estimate | `~156 GHz` (`6.95 mm` row) / `~218 GHz` (`8.05 mm` row) | Analytic `c / (2 a √εr)` (`εr = 3.48`); max gaps `0.515 / 0.368 mm` |
| Trace clearance | Via centre `≥ 0.475 mm` from stripline centerline | `0.25 mm` drill wall to trace edge; DRC passes |
| Cutout edge plating | `25 µm` plated `10.7 × 10.7 mm` cutout sidewall to GND | Leaves `0.075 mm`/side gap to `10.50 mm` Cu pedestal (FreeCAD verified) |
| Surface finish | Immersion Silver (ImAg), strict Ni-free | Plus VIPPO resin-fill & cap on both fence and coax-cage vias |

## 2. PCB Layout, Via-Fence Zoom & Indium Cross-Section

![24-Port Light-Tight PCB Layout](fig/pcb_layout.png)

![Light-Tight Double-Row Via Fence Zoom](fig/lighttight_fence_zoom.png)

![Indium Gasket and Double-Row Via Fence Cross-Section](fig/section_fence_indium.png)

## 3. FreeCAD Full Assembly & Section Checks (0 Volume Overlap)

![FreeCAD Full Assembly](fig/freecad_1_full_assembly.png)

![FreeCAD Open Lid Fence Zoom](fig/freecad_4_open_lid_zoom_fence.png)

![FreeCAD Pedestal Gap Section](fig/freecad_5_section_y0_pedestal_gap.png)

## 4. HFSS Verification: Stripline Through Via Fence (`results/20261208T080239Z_hfss_fence_stripline/`)

Model: L2–L4 stripline sandwich (`b = 0.543 mm`, `εr = 3.48`, `tan δ = 0.0037`, `0.200 × 0.035 mm` trace, AEDT 2021 R2, converged pass 3, `ΔS ≈ 6.7e-4`):

| Case | `S11` re port `Zo` (6 GHz) | `S21` phase vs. bare (12 GHz) | `|S21|` re 50 Ω (4–8 GHz min) |
|---|---:|---:|---:|
| Bare line (numerical floor) | `-51.1 dB` | `0°` | `-0.067 dB` |
| Coax-cage vias only | `-54.6 dB` | `-0.045°` | `-0.065 dB` |
| **Light-tight (+ fence vias)** | **`-65.0 dB`** | **`-0.054°`** | **`-0.064 dB`** |

- **Via fence RF impact:** negligible (`< -51 dB` numerical floor, `< 0.06°` phase shift at 12 GHz).
- **Note on trace `Zo`:** `0.200 mm` trace has wave-port `Zo = 54.85 Ω` at `εr = 3.48` (`~53.5 Ω` at design `εr = 3.66`).
- **Limitation:** Each of the 24 striplines carries a TEM mode through the fence; upstream Eccosorb / IR coax line filters are still required. Cutout edge plating is a fab note in `output/fab_notes_lighttight.md`.

![HFSS Fence Stripline S-Parameters](results/20261208T080239Z_hfss_fence_stripline/figures/fence_stripline_sparams.png)

## 5. Reproduce (`qmetal` environment & FreeCAD)

```powershell
python pcb/chip10mm_24port_lighttight/build_pcb.py
python sample_holder/chip10mm_24port_lighttight/build_sample_holder.py
# Auxiliary STEP / FreeCAD / HFSS helper scripts live in scripts/
python pcb/chip10mm_24port_lighttight/scripts/export_pcb_step.py
python pcb/chip10mm_24port_lighttight/scripts/export_trace_step.py
```
