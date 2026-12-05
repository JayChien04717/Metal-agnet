# E-beam junction masks (Dolan and Manhattan)

Drawing, sizing (Dolan), and placing e-beam junction layers. Sections 1–5: Dolan (NCKU EBL standard); §6: Manhattan.

| File | Role |
|---|---|
| [`jj_resistance_model.py`](../code/qubit/jj_resistance_model.py) | **Dolan only:** EJ ↔ Rn ↔ area ↔ mask widths (stdlib only) |
| [`manhattan_jj_model.py`](../code/qubit/manhattan_jj_model.py) | **Manhattan:** EJ ↔ Rn ↔ area ↔ `jjN_square_size`, RA fitted from measured resistances (stdlib only) |
| [`fluxonium_junction_dolan.py`](../pattern%20design/ebeam_junction/fluxonium_junction_dolan.py), [`transmon_junction_dolan.py`](../pattern%20design/ebeam_junction/transmon_junction_dolan.py) | `FluxoniumJunctionDolan` ([options](../pattern%20design/ebeam_junction/fluxonium_junction_dolan.md)), `TransmonJunctionDolan` ([options](../pattern%20design/ebeam_junction/transmon_junction_dolan.md)) |
| [`transmon_junction_manhattan.py`](../pattern%20design/ebeam_junction/transmon_junction_manhattan.py) | `TransmonJunctionManhattan`: SQUID or single JJ ([options](../pattern%20design/ebeam_junction/transmon_junction_manhattan.md)) |
| [`ebeam_junction_placement.py`](../code/ebeam/ebeam_junction_placement.py), [`check_ebeam_junctions.py`](../code/ebeam/check_ebeam_junctions.py) | `add_ebeam_junctions()` placement & geometry verification (`plot_ebeam_junction_parameters.py` for parameter maps) |

## 1. Dolan geometry rules

| Rule | Spec |
|---|---|
| Orientation | Vertical finger always **left**, horizontal cross electrode **right** (single evaporation direction). SQUID branch 2 = branch 1 translated by `squid_spacing` (never mirrored). Fluxonium `side='right'` is rotated 180° + re-routed (not mirrored) |
| Fixed edges | Finger right edge & cross-electrode top edge stay fixed; `jj_cross_electrode_width` grows downward, finger grows left |
| Shadow & overlap | `shadow_clearance = 75 nm` from cross electrode; small-JJ main never overlaps shadow; small-JJ & array main only touch at shared edges |
| Bridge gaps | `jj_bridge_gap`: 248 nm (fluxonium), 249 nm (transmon); `array_bridge_gap`: 0.202 µm |
| Contacts | Cover base-metal hook/bay by +1 µm per side and +1 µm past hook bottom (`4 µm` body for 2 µm hook; `7.6 µm` for 5.6 µm bay); fluxonium funnel mouth `2 µm` |
| Layers | Component defaults: `1` small-JJ main, `2` shadow, `3` array main, `4` array shadow. On a chip with base metal on `1/0`, write to **`11–14`** (`layer_jj`, `layer_jj_shadow`, `layer_array`, `layer_array_shadow`). Never draw base metal |

## 2. Dolan sizing: EJ → Rn → area → mask width

Per single JJ (including each SQUID branch). EJ is a design input, never an HFSS output.

```text
Rn [kOhm] = 140.433954 / (EJ/h [GHz])               # Ambegaokar-Baratoff, Al Delta = 180 ueV, T -> 0
A_actual  = RA / Rn  (RA = 625 Ohm um^2)  =>  A_actual [um^2] = 0.0044505 * EJ/h [GHz]
A_actual  = (jj_finger_width + 30 nm) * (jj_cross_electrode_width + 70 nm)
```

- Fix `jj_finger_width = 80 nm` (110 nm predicted actual); vary only `jj_cross_electrode_width = A_actual / 110 nm - 70 nm` (1 nm grid; `jj1_/jj2_cross_electrode_width` on SQUIDs). Above the §5 limit, widen finger with `finger_from_ej(ej, cross_width)`. Never draw "actual" widths.
- **SQUID asymmetry** (ideal, loop L neglected): `EJ_sum = EJ1 + EJ2 = EJ(0)`, `d = (EJ1 - EJ2)/EJ_sum = EJ(Phi0/2)/EJ(0)`, `EJ1,2 = EJ_sum(1 ± d)/2`. Size each branch from its own EJ, never from an idle/CZ effective EJ.
- **Calibration status:** `RA = 625 Ω·µm²` is from one measured JJ and `+30/+70 nm` are process assumptions (estimates only). Refit from test-key resistances and pass `ra`, `finger_growth_nm`, `cross_growth_nm`, `delta_uev`.

| `jj_cross_electrode_width` (nm, finger 80 nm) | Actual area (µm²) | Rn (kΩ) | EJ/h (GHz) |
|---:|---:|---:|---:|
| 80 / 200 / 400 / 600 | 0.0165 / 0.0297 / 0.0517 / 0.0737 | 37.88 / 21.04 / 12.09 / 8.48 | 3.71 / 6.67 / 11.62 / 16.56 |

CLI: `python -I code/qubit/jj_resistance_model.py --sweep --finger 80` (or `--ej 4 --squid-flux 23.056 9.746`).

## 3. Dolan workflow

1. Get per-JJ EJ from the Design ([parameter_provenance.md](parameter_provenance.md)); compute options via `jj_resistance_model` (`size_from_ej`, `squid_sizes`, `squid_options`).
2. Inside `build_design(variant='fab')`, place junctions with `add_ebeam_junctions()` (`code/ebeam/ebeam_junction_placement.py`), which reads `contact_hooks()` from fab components automatically (checks vertical stems, 5 µm SQUID mouth gap, and sets `lower_contact_lead_offset` when ground-hook offset < 3 µm). For single test junctions use `squid=False` (`upper_contact_offset` if bay is offset).
3. Export per [gds_export.md §2.1](gds_export.md#21-fab-gds-workflow) with `datatype0_layers=(11, 12, 13, 14)`. Verify every hook is filled only by its own contact and base metal is unchanged.
4. Run `python -I -X utf8 code/ebeam/check_ebeam_junctions.py` (and `plot_ebeam_junction_parameters.py` if component geometry changed).

## 4. Scope limits (Dolan & Manhattan)

- Mask drawings only: no lumped JJ/inductance/EJ/EL model (never replace `FluxoniumArrayJJDolan` or HFSS lumped-L models). `num_array` is drawn cell count, not independently validated electrical JJ count.
- Chip masks stay junction-free by default (`jj_metal=False`); adding e-beam layers is an explicit Stage 3 choice. No evaporation/EM/process qualification is implied.

## 5. Dolan geometric limits (`ValueError` beyond these)

| Parameter | Limit |
|---|---|
| `jj_cross_electrode_width` | `< 0.687 µm` (finger spans electrode; ≈ EJ/h < 18.7 GHz at 80 nm); shadow floor `< 0.862 µm` |
| `array_row_width` / contact body | `array_row_width ≤ 2 µm`; `array_contact_body_width` covers funnel mouth; upper contact reaches finger right edge; SQUID branches non-overlapping |

## 6. Manhattan junctions (`TransmonJunctionManhattan`)

1. **Geometry (`junction_style='square'`, default, PCM v3):** 45° landing pads (`4 × 8 µm`, `0.5 µm` rounded corners), fixed fingers (`120 nm` horizontal / `100 nm` vertical) ending on a **junction square** `jjN_square_size` whose top-left corner is pinned at the crossing and grows to +x / −y; `5 × 9 µm` rounded pad undercut, no tip boxes. Legacy `junction_style='stub'`: sharp pads, fingers crossing at `(+2, −2) µm` with `1 µm` stubs and tip undercut boxes. SQUID JJ2 = JJ1 translated by `+squid_spacing` (never mirrored).
2. **Orientation:** mix `0°/90°/180°/270°` only (**never 45°**). `add_ebeam_junctions()` currently accepts `0°` only and raises for rotated devices (add a verified rotation-aware step before placing rotated sites).
3. **Sizing (`manhattan_jj_model.py`):** in `'square'` style the square sets the area, `A = (S + growth)²` (growth default 0, not calibrated); `Rn = RA / A`; EJ by Ambegaokar–Baratoff as in §2. Change only `jjN_square_size` (per branch; SQUID branches from `squid_branches()`), not the fingers. Legacy `'stub'`: `A = wx · wy`.
   - **Input / output:** the designer gives only EJ per JJ (or `--squid EJ_sum d`). The tool prints the fab request: the junction square side (the only edge the fab varies on the PCM), the `jjN_square_size` option, the nearest PCM test square, and an EJ band.
   - **Calibration status:** the built-in RA is the median `Rn · A` of the **T rows** (default; ≈ 2.7 kΩ·µm², IQR 2.5–3.2) of measured 4-probe resistances from a W/TiN FTF batch summary, with `A = W1 · W2` of the sheet's "Design JJ width". These are not Manhattan square junctions, and F rows give RA ≈ 10.2 kΩ·µm² (`--fit`). Transmon-range EJ needs squares below the smallest PCM square (0.6 µm), so the value is extrapolated. Treat EJ as an estimate. Refit (`--xlsx`, `--ra`, `--growth-nm`) from Manhattan PCM square resistances and record the source; else EJ → square is `NOT SET` for fab.
   - CLI: `python -I code/qubit/manhattan_jj_model.py --ej 12 18`, `--squid 30 0.3`, `--fit --sweep`.
4. **Base metal & placement:** Manhattan components use tapered 45° `manhattan_leads.py` (no Dolan hooks) and expose `manhattan_sites()` (including `ManhattanTestJunction`). Place via `add_ebeam_junctions(design, manhattan={'<comp>': dict(...)})` on layers `11` (main) / `12` (undercut; component defaults `1`/`2`; the PCM v3 GDS uses `13` / `18`). **If mixed with Dolan on one chip, `11–12` collide with Dolan main/shadow** — confirm layer map with fab and pass `manhattan_layers`.
5. Export per [gds_export.md §2.1](gds_export.md#21-fab-gds-workflow) and verify with `check_ebeam_junctions.py`.
6. **Base metal under Manhattan SQUIDs:** a fab build with `jj_metal=False` also removes the SQUID island/ground bars and 45° leads of Manhattan Xmon / coupler SQUIDs. When the e-beam file carries the JJs, export the base with those leads kept (Design `build_design('fab', squid_leads=True)` where available) and check every pad overlaps its lead (`code/fab/ncku_manhattan_ebeam.py` does this for wafer deliveries; `plot_manhattan_ebeam_sites.py` renders the sites with square size and EJ).
