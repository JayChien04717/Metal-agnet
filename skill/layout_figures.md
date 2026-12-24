# Skill: Layout figures

`Design<N>/fig/` is rendered from the current GDS, so every Design looks the same and matches its revision.

## 1. Contents of `fig/`

| File | Content |
|---|---|
| `chip.png` | Whole chip, with each part window boxed and labelled |
| `<part>.png` | One close-up per part (`q1`, `coupler`, `readout`, `hammer`, …) |
| `README.md`, `.gitignore` | Generated: the figure index (revision, GDS SHA256, window) and the list of tracked files |

- Several chip variants: `chip_<variant>.png` and `<variant>_<part>.png`.
- The Design README shows the whole chip near the top (e.g. `![<Design> whole chip](fig/chip.png)`, or a table of the variants).
- Checks, before/after diffs, fab previews and one-off pictures are not tracked. Old figures go to the ignored `fig/previous/`.

## 2. Making figures

1. In [`code/layout/design_figures.json`](../code/layout/design_figures.json), set the source GDS, revision, optional chip window and part windows (`[x0, x1, y0, y1]` in µm, GDS frame).
2. Use the clean `*_sim.gds` (or an unnotched reference without cheese). In Stage 1 this is the only GDS to export ([skill.md §2.0](skill.md#20-three-stage-gate-rule-do-not-jump-ahead)).
3. From the repository root in `qmetal`, run `python -X utf8 -B code/layout/plot_design_figs.py [<Design>]` (no name = all Designs).
4. **Fixed style:**
   - Grey is layer-1 metal, white is substrate, and red is the `50/0` junction marks.
   - If present, crossover airbridges (`L20`, orange), ground airbridges (`L22`, purple) and indium bumps (`L30`/`L31`, green) are drawn with a legend.
   - Every figure has a scale bar and a title with the Design, revision and part. Very narrow windows are widened to an aspect ratio of at least 0.75.

**After a geometry change:** export the new GDS, update its entry in `design_figures.json`, re-render, and look at every PNG. Figures and the local GDS must be the same revision. To add a view, add a window to the JSON.

## 3. Other figures

Data plots, simulation overlays and method figures go in `Design<N>/notes/fig/`, next to the note that uses them. Junction-parameter overlays (e.g. `code/ebeam/plot_ebeam_junction_parameters.py`) take their sites from the QGeometry table. They state where L_J, E_J/h and I_c come from, and keep HFSS values separate from circuit or fab targets.

## 4. Checklist

- [ ] Rendered by `plot_design_figs.py` from the current revision in `design_figures.json`.
- [ ] Only the standard files are tracked, and every window still shows its part.
- [ ] Image links in READMEs and notes work.
