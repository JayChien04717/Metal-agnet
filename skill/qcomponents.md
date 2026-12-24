# Shared QComponents (`pattern design/`)

Shared `QComponent` library. Chip assemblies stay in `Design<N>/layout/`; Design-specific forks stay in `Design<N>/layout/components/`. Coding rules: [skill.md](skill.md).

## Folders and imports

`pattern design/` (general parts) + subfolders `fluxonium/`, `transmon/`, `resonator/`, `marker/`, `ebeam_junction/`, `interconnect/`. Modules use flat names (e.g. `from tmon_coupler_dolan_nthu import TmonCouplerDolanNthu`), so put all subfolders on `sys.path` via `project_paths.configure(__file__)` (never insert only `pattern design/`).

## Rules for every component

1. **ASCII sketch** of geometry (`orientation=0`), pins, and option names in the module or class docstring.
2. **Minimum metal width & etch gap: hard min 3 µm, recommended ≥ 4 µm** ([chip_drc.md C12a/C12b](chip_drc.md)): enforce every option-defined ground strip with `metal_width.require_strip(..., recommended=recommended_metal_width(unit))` in `make()`. Stage 1 check: `require_strip()` / `check_component()`; full mask check is Stage 3 only.
3. **Mask vs. simulation:** `jj_metal='False'` drops junction metal; `*_fab.py` adds Dolan contact notches only (create in Stage 3 only); `flux_as_ground='True'` merges shorted flux lines into ground for Q3D.
4. **Labels:** die / design ID height `LABEL_SIZE_UM = 150 µm` (`marker/xmark.py`).
5. **Keep-outs:** marker and coupon components (`marker/*`, `junction_test_coupon.py`) must expose `keepouts()` (Shapely polygons in mm) for Stage 1 `check_keepouts` ([layout_structure.md](layout_structure.md)).
6. **Corner rounding at creation time (do not defer to GDS export):** round base-metal convex and concave corners inside `make()` using `corner_radius` (default `'5um'`; `'0um'` = square) via `round_corners(self)` ([`corner_rounding.py`](../pattern%20design/corner_rounding.py)), so simulation and fab share the exact same rounded geometry without running post-export `round_mask`:
   - `round_corners(self)` rounds the bare region (all etches minus metal), avoiding notches on grounded electrodes.
   - **Kept square:** junction sites (`corner_keep()` for stem ends/hooks/Manhattan leads), CPW pins, and `skip` prefixes (labels, junction metal).
   - **Crossing etches between components:** call `round_together([...])` once at the end of `build_design()` (a later `design.rebuild()` undoes it).
   - **Exempt:** markers, logos, e-beam masks, resonator parts (keep their own radius options), already-filleted `Qec*`, legacy `TmonDelft`, qiskit-metal library parts, and route-to-pocket junctions. Set `corner_radius='0um'` only to reproduce legacy square layouts.

## Component inventory

| File(s) | Class / helpers | Notes |
|---|---|---|
| `pcbport.py`, `wafer_pcbport.py` | `pcb_ports`, `wafer_pcb_ports` | PCB anchors; standard 8-port wafer ports at ±2 mm on all 4 sides (4 mm pitch) |
| `bondpad.py` | `BondPad`, `add_bond_pad` | [Standard wire-bond launch pad](gds_export.md#wire-bond-launch-pad-standard) |
| `junction_test_coupon.py` | `HookedTestJunction`, `ManhattanTestJunction` | Dolan (`F`/`T`) and 4-probe Manhattan (`M`) test coupons ([gds_export.md §6](gds_export.md#6-corner-test-junction-coupons)) |
| `metal_width.py`, `corner_rounding.py` | `require_strip`, `thin_metal`, `narrow_gaps`, `check_component`; `round_corners`, `round_together` | 3 µm min / 4 µm recommended metal-width & etch-gap checks; creation-time `R = 5 µm` base-metal corner rounding |
| `fluxonium/fluxonium_nthu_dolan{,_fab}.py` | `MyFluxoniumDolan`, `FluxoniumArrayJJDolan`, `MyFluxoniumDolanFab` | Planar NTHU fluxonium (`cl_sep - cpw_gap ≥ 4 µm`), sim model (`flux_as_ground`, array closure), and fab Dolan hooks (`contact_hooks()`) |
| `fluxonium/fluxonium_delft_dolan{,_fab}.py` | `FluxoniumDelftDolan`, `FluxoniumDelftDolanFab` | **Stage 1 draft:** round-pad Delft/Andersen fluxonium (`signal_leg` `'top'`/`'bottom'`), NTHU hairpin array, optional Dolan hooks; check `code/qubit/preview_fluxonium_delft.py` |
| `transmon/tmon_coupler_{dolan_nthu,dolan_nthu_fab,manhattan}.py` | `TmonCouplerDolanNthu`, `...Fab`, `TmonCouplerManhattan` | Grounded tunable transmon/coupler (flat paddles); flux/charge strips ≥ 4 µm; optional readout pad; Dolan `contact_hooks()` or 2-JJ Manhattan `manhattan_sites()` |
| `transmon/claw_coupler_{dolan,dolan_fab,manhattan}.py` | `ClawCouplerDolan`, `...Fab`, `ClawCouplerManhattan` | Grounded tunable coupler with U-shaped claw ends (Dolan / Fab / Manhattan) |
| `transmon/bracket_tmon_{dolan,manhattan}.py` | `BracketTmonCouplerDolan`, `...Fab`, `BracketTmonCouplerManhattan` | Tunable coupler with straight ㄈ bracket arms around fluxonium pads (Dolan / Fab / Manhattan) |
| `transmon/xmon_{dolan,manhattan}.py` | `XmonDolan`, `XmonManhattan` | Flux-tunable (or fixed Manhattan) Xmon + L flux line + tight U readout claw; `contact_hooks()` / `manhattan_sites()` |
| `transmon/tunable_transmon_pocket_{dolan,manhattan}.py` | `TunableTransmonPocketDolan`, `...Fab`, `TunableTransmonPocketManhattan` | Floating double-pad tunable transmon pocket (Dolan SQUID / 2-JJ Manhattan SQUID) |
| `transmon/fixed_transmon_pocket_{dolan,manhattan}.py` | `FixedTransmonPocketDolan`, `FixedTransmonPocketManhattan` | Floating double-pad fixed-frequency transmon pocket (single JJ, 5 µm `jj_cut` or Manhattan lead pair) |
| `transmon/qec_qubit.py`, `transmon/qec_coupler.py` | `QecQubit`, `QecCoupler` | Circular wide-gap QEC transmon (keyhole readout pad) & floating C-arc $C_2$ dual-rail notched-hub coupler (straight T flux line); both Manhattan (`manhattan_sites()`) |
| `transmon/manhattan_leads.py`, `transmon/fluxline.py`, `transmon/tmon_delft.py` | `manhattan_lead_pair`, `fluxline.geometry` (`B2_FLUX_OPTIONS`), `TmonDelft`/`B2` | Shared 45° tapered Manhattan leads (`3 µm` tip); L/T/U flux line (raises `< 4 µm` strip); legacy Delft coupler |
| `ebeam_junction/{fluxonium_junction_dolan,transmon_junction_dolan,transmon_junction_manhattan}.py` | `FluxoniumJunctionDolan`, `TransmonJunctionDolan`, `TransmonJunctionManhattan` | E-beam masks ([ebeam_junction.md](ebeam_junction.md)); Dolan finger-left (`jj*_cross_electrode_width`) or Manhattan 45° pads + x/y fingers + junction square (`jjN_square_size`) |
| `resonator/purcell_readout.py`, `hammer_geometry.py`, `enclosing_cap.py`, `tap_junction.py`, `res_end.py` | `PurcellReadout` (`hammer_coupon`), `hammer_shapes`, `EnclosingCap`, `TapJunction`, `ResEnd` | **Standard Purcell + readout pair:** λ/4 filter + λ/4 resonator joined only by hammer (`strap_points()`, `parallel_runs()`, `length_report`, [purcell_resonator_design.md](purcell_resonator_design.md)); hugger cap; CPW tee; open end |
| `marker/xmark.py`, `nthu_tiau_marker.py`, `tsri_a12_mark.py` | `XMark` (`add_corner_marks`), `TiAuChipMarker`/`TiAuWaferMarker`, `TSRIA12Mark` | Die ID (`150 µm`), NTHU TiAu (`L2`/`L3`, [note](../note/tiau_marker_alignment.md)), TSRI A12 (`L2`, [fab rules](fabrication_output.md#tsri-a12-marks)); verify with `check_marker_references.py` |
| `interconnect/indium_bump_launch.py` | `IndiumBumpLaunch` | 50 Ω flip-chip CPW-to-Indium-bump vertical GSG transition (`L1` UBM + `< 15°` taper + anti-pad + `L31`/`L30` bumps) |

Shared `code/` tools: see [`code/README.md`](../code/README.md).
