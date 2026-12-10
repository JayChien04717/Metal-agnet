# Chip10mm 24-Port PCB — Light-Tight Revision

Status: **draft, unvalidated**. No optical test, HFSS run, or qubit T1 / quasiparticle comparison has been done.

Parent: [`../chip10mm_24port/`](../chip10mm_24port/) (`Chip10mm_24Port_OptionB`). The chip, port positions, SMP ring, and L3 (`In2.Cu`) stripline routing are unchanged. Matching holder: [`../../sample_holder/chip10mm_24port_lighttight/`](../../sample_holder/chip10mm_24port_lighttight/).

## Why

In the parent design, the cap's Indium gasket seals only the PCB **surface copper**. Below it, the 1.05 mm RO4350B dielectric is a path for IR / mm-wave light. Light can enter at the board edge, the mounting and cap-bolt holes, the SMP pockets, or the 0.1 mm cap-to-cover slot, and reach the chip through the bare cutout sidewall. The parent board had GND vias only around each coax via, around each SMP, and every 4 mm at the board perimeter.

## Changes (all in `package_params.json` → `pcb.light_tight`)

| Item | Value | Type |
|---|---|---|
| Gasket via fence | 2 rows at \|x\|,\|y\| = 6.95 and 8.05 mm, on either side of the Indium groove (7.25–7.75 mm), under the cap wall, not under the Indium wire | input |
| Fence via | 0.25 mm drill / 0.50 mm pad, L1–L4 GND, resin-filled and capped (VIPPO); spacing 0.55–0.60 mm | input |
| Trace clearance | via centre ≥ 0.475 mm from the stripline centerline (0.25 mm drill wall to trace edge) | input |
| Cutout edge plating | plate the 10.7 × 10.7 mm chip-cutout sidewall to GND | input (fab note only; the KiCad exporter does not model edge plating) |
| Finish | Immersion Silver (ImAg), Ni-free (parent said ENIG) | input |

## Build results (`output/drc_report.json`)

| Row | Vias in band (fence + coax cage) | Max gap between vias, no trace | Slot TE10 cutoff estimate | Stripline crossings (max opening) |
|---|---|---|---|---|
| 6.95 mm | 64 | 0.515 mm | ~156 GHz | 24 (1.05 mm) |
| 8.05 mm | 80 | 0.368 mm | ~218 GHz | 24 (1.05 mm) |

Total vias 460 (parent 344). Min SMP pitch 6.5 mm. DRC check passes.

The cutoffs are an analytic estimate, `c / (2 a √εr)` with εr = 3.48, not a simulation.

## Limitations

- Each of the 24 striplines still crosses both fence rows. A stripline carries a TEM mode with no cutoff, so out-of-band radiation along the signal lines must be filtered upstream (Eccosorb / IR line filters).
- Cutout edge plating appears only in `output/fab_notes_lighttight.md`. Add it to the fab order by hand.
- The parent `build_pcb.py` has a broken import path (`" common\)`) and does not run. This copy fixes it to `"common"`.

## HFSS: stripline through the via fence (2026-12-08)

Run `results/20261208T080239Z_hfss_fence_stripline/` (`hfss_fence_stripline.py`, AEDT 2021 R2). Model: the L2–L4 stripline sandwich only (b = 0.543 mm, εr 3.48, tan δ 0.0037, trace 0.200 × 0.035 mm), the east trace at y = 0.65 mm from x = 5 to 11 mm, wave ports at both ends. Three cases: bare line; parent (coax-cage vias at x = 7.195); light-tight (plus the new fence vias at x = 8.05, y = 0 and 1.30). Max 12 passes, ΔS ≤ 0.005. All three converged at pass 3 (ΔS ≈ 6.7e-4). This deviates from the 4-pass default because the quantity is a weak reflection.

| Case | S11 re port Zo, 6 GHz | S21 phase vs bare, 12 GHz | |S21| re 50 Ω, 4–8 GHz min |
|---|---|---|---|
| bare (numerical floor) | −51.1 dB | 0 | −0.067 dB |
| parent | −54.6 dB | −0.045° | −0.065 dB |
| light-tight | −65.0 dB | −0.054° | −0.064 dB |

- **Via fence:** no resolvable RF effect. The via-only reflection sits below the −51 dB numerical floor of the bare line, and the phase shift is under 0.06° at 12 GHz.
- **Separate finding, from the parent design:** the 0.200 mm trace has a wave-port Zo of **54.85 Ω**. The closed-form estimate in `build_pcb.py` gives 50.33 Ω. Against 50 Ω, S11 reaches −20.4 dB on this 6 mm piece. This is not caused by the fence. A 50 Ω width would also change the trace-to-via clearance (0.475 mm minimum now).
- **Not modelled:** the coax via at x = 6.70 and its antipads, L1, and the neighbour striplines (replaced by PEC side walls at ±1.3 mm). εr 3.48 is the process Dk. With the 3.66 design Dk, Zo would be about 53.5 Ω (scaled by √εr, not simulated).

Figure: `results/20261208T080239Z_hfss_fence_stripline/figures/fence_stripline_sparams.png`.

## Reproduce (`qmetal` environment)

```powershell
python pcb/chip10mm_24port_lighttight/build_pcb.py
python sample_holder/chip10mm_24port_lighttight/build_sample_holder.py
python pcb/chip10mm_24port_lighttight/render_compare_3d.py
```

## FreeCAD assembly check (FreeCAD 1.1.4)

```powershell
python pcb/chip10mm_24port_lighttight/export_pcb_step.py
python pcb/chip10mm_24port_lighttight/export_trace_step.py
& "C:\Program Files\FreeCAD 1.1\bin\freecadcmd.exe" pcb/chip10mm_24port_lighttight/freecad_assembly_check.py
# run from pcb/chip10mm_24port_lighttight/
& "C:\Program Files\FreeCAD 1.1\bin\freecad.exe" freecad_screenshots.FCMacro
# colored copy to open by hand (freecadcmd cannot save view colors, so assembly_lighttight.FCStd opens grey)
& "C:\Program Files\FreeCAD 1.1\bin\freecad.exe" freecad_colorize.FCMacro
```

Via fence / Indium cross-sections: `freecad_section_fence.py` (freecadcmd, slices the assembly STEPs at y = 1.22 mm and y = 0.65 mm into `output/freecad/section_fence.json`), then `plot_section_fence.py` (qmetal) writes `fig/section_fence_indium.png`. The STEP via barrels are hollow. The VIPPO fill is a fab note only and is not modelled.

`freecad_colorize.FCMacro` writes `output/freecad/assembly_lighttight_color.FCStd`. It adds the L3 striplines, gives every part a color and a readable label, and makes the Cu cover (70 %) and the Al cap (60 %) see-through.

Parts in the assembly: Cu base, Cu cover, Al cap, RO4350B dielectric with every via drilled, 460 plated via barrels, 25 µm plated cutout wall, crushed In wire, Si chip, and 24 SMPs at `smp_pos_mm`. Result in `output/freecad/interference_report.json` (rerun 2026-12-07, after the pedestal change):

- **No volume overlap** between any two parts (`Part.common` per solid; parts that only touch face-to-face are not counted).
- SMP to Cu base bore/pocket: 0.022 mm minimum, the same for all 24.
- Plated cutout wall to the Cu chip pedestal: **0.075 mm side gap per side** (pedestal 10.50 mm, plated opening 10.65 mm). Measured in FreeCAD on the pedestal sidewall only. History: the first check (2026-12-05) used the parent pedestal (cutout − 0.10 = 10.60 mm) and found only 0.025 mm. The holder now sets `sample_holder.pedestal_shrink_mm = 0.20` (shared `cad_utils.build_monoblock_base`, default 0.10, so other designs are unchanged). The 10.0 mm chip still sits on the 10.50 mm pedestal.
- Verdict is `CHECK` only because of the next item; no part overlaps.
- The 24 existing coax GND-cage vias (r = 0.70 mm, unchanged from the parent) put their drill wall 0.06 mm inside the In footprint. The new fence vias stay clear of it. VIPPO fill and cap is required for the cage vias too.

Figures: `fig/freecad_1_full_assembly.png`, `freecad_2_bottom_24_smp.png`, `freecad_3_open_lid.png`, `freecad_4_open_lid_zoom_fence.png`, `freecad_5_section_y0_pedestal_gap.png`, `freecad_6_section_y3p25_signal_path.png`.

`render_compare_3d.py` writes `fig/compare_3d_old_vs_lighttight.png`: a 3D close-up and a y = 0 section of the parent PCB next to this revision. Vias come from both `.kicad_pcb` files. The Indium wire and the plated wall are drawn from `package_params.json`.

Outputs: `output/chip10mm_24port_lighttight.kicad_pcb`, `.dxf`, `ports_manifest.json`, `drc_report.json`, `fab_notes_lighttight.md`; figures `fig/pcb_layout.png`, `fig/lighttight_fence_zoom.png`.
