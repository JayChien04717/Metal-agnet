# Fabrication output: wafer assembly, streets, die IDs, tones, and e-beam markers

All fab deliveries go under `Fabrication output/<YYYYMMDD>/` by tool / e-beam site. Single-die masks: [gds_export.md](gds_export.md). Junction masks: [ebeam_junction.md](ebeam_junction.md).

---

## 1. Required content of every delivered wafer GDS

| # | Item | Rule |
|---|---|---|
| 1 | **Dicing streets** | One full street width around each **populated** die only (never extended to wafer edge), identical in both tones. NTHU grid: 200 µm streets (10 mm dies, 10.2 mm pitch). Standard 8 × 8 grid: 100 µm |
| 2 | **Die IDs** | Unique consecutive ID per populated die (`D00`, `D01`, …) in upper-right corner (§1.1) |
| 3 | **Positive & etch** | `*_positive.gds` (metal) and `*_etch.gds` (exposed) from **one** positive source; exact complements inside exposed scope; verify text polarity. Pass `--no-dxf` unless DXF is explicitly requested |
| 4 | **Site markers** | Site-required markers in **bare rectangles** (bbox + 50 µm/side, empty in positive, exposed in etch). Modify positive **before** inverting (§2) |

Junction layers go only in `<SITE> ebeam gds/` (§3), never in laser-writer files. Tools in `code/fab/`: `assemble_wafer.py` (8 × 8), `assemble_wafer_mask2_grid.py` (NTHU), `invert_wafer_tone.py`.

### 1.1 Placement IDs, dicing crosses, and tone inversion

<a id="4-inch-wafer-placement-ids"></a>

* **Die IDs:** sort occupied slots by descending `y`, then ascending `x`, numbering `D00`–last. Polygon text on process layer, `100 µm` high, `50 µm` inside die top/right edges (etched in solid ground, or positive metal on blank vendor corners). Share source cells + one wrapper per die; record ID, cell, region, centre, and text bounds in assembly JSON.
* **NTHU dicing crosses (required):** device-only NTHU wafers (`--devices-only`) require a **250 × 250 µm, 5 µm-stroke metal plus** (`ALIGNMENT_CROSS`) at every die-corner street intersection (metal in positive, unexposed in etch; outer edge arm may extend 25 µm past street ring). Recorded as `alignment_cross` in assembly JSON; verified by `invert_wafer_tone.py`. Never deliver an NTHU wafer without them (`STREET_FRAME` is retired).
* **Etch layers:** GDS `1/0` exposure, `99/0` wafer guide (requested DXF: closed µm polylines `L1D0`/`L99D0`).

| `invert_wafer_tone.py` option | Exposed | Kept metal | Suffix |
|---|---|---|---|
| `--dies-and-streets` (default) | Die etches + streets around populated dies (`--streets-to-edge` for legacy full lines) | Crosses, street-frame collar, rest of wafer | `_etch_dies_and_streets` (deliveries pass `--output-stem <date>_<source>_etch`) |
| `--dies-only` | Die etches only | Outside dies | `_etch_dies_only` |
| `--dies-and-crosses` | Die etches + 250 µm street crosses | Streets, wafer edge | `_etch_dies_and_crosses` |
| `--wafer` | Everything inside wafer guide | Alignment crosses | `_etch` |

---

## 2. Alignment markers by e-beam site

<a id="2-alignment-markers-by-e-beam-site"></a>

| Site | Markers | Status |
|---|---|---|
| **NTHU** | TiAu wafer (`3/0`) + chip (`2/0`) markers | Defined |
| **TSRI** | A12 marks (`A12mark_TSRI.gds`) | **Draft** (2026-11-24 plan; TSRI confirmation pending — review drafts only) |
| **NCKU** | None | Base unchanged |

Changing sites = new layout revision (`placement.json`, [layout_structure.md](layout_structure.md)). All Designs keep `≥ 100 µm` clearance from **both** NTHU TiAu and TSRI A12 bare rectangles ([chip_drc.md B11a](chip_drc.md)).

### NTHU: TiAu markers

Reuses fixed photomask on an odd 9 × 9, `10.2 mm`-pitch grid (die at `(0, 0)`). **Populate only the 45 dies in inner 7 × 7 minus corners `(±3, ±3)`** (outer 12 clamp slots `|ix|=4` / `|iy|=4` omitted). Full grid map & coordinates: [note/tiau_marker_alignment.md](../note/tiau_marker_alignment.md).

- **Wafer (`3/0`, 8 sites outside dies):** `TiAu_marker_wafer_4inch.gds`; bare rectangle `2400 × 3255 µm` (nearest street 55 µm away); check `8/8 outside_dies/clear`.
- **Chip (`2/0`, 4 sites/die at `(±2507.25, ±4100) µm`):** `TiAu_marker_chip_single_die.gds`; bare rectangle `184 × 168 µm` cut via `marker_ground_opening.py --margin 50`; check `4/die clear`, `0 µm²` metal left, no die ID touched.

### TSRI: A12 marks

<a id="tsri-a12-marks"></a>

Reference: `Template/TSRI ebeam gds/A12mark_TSRI.gds` (`0/0`, 12 × 12 mm): 4 fine-cross groups (`{±3100…±3400} µm`, `450 × 450 µm` bare rect), 4 coarse crosses (`(±3600, ±4200) µm`, `1300 × 1300 µm` bare rect), 2 diagonal corner L marks (`(±6000, ±6000) µm`, street artwork — list in `pending` until drawn).

- Inside each die (`2/0`): fine + coarse groups (`TSRIA12Mark` / `a12_groups()`, within ±4.8 mm). No wafer fields by default (`--wafer-field X,Y` adds `3/0` fields if requested).
- **Conflict check before opening:** `tsri_marker_overlay.py --classify-stem <raw>`; resolve any `conflict` in the Design layout before sending (else list in `pending`).
- **Procedure** (same as §4.1 with replacements): (1) `tsri_marker_overlay.py --write-references tmp/`; (2) `marker_ground_opening.py --mask tmp/A12_chip_single_die.gds --group-gap 60 --sites-per-die 8`; (3) `tsri_marker_overlay.py … --deliver-gds "<SITE> ebeam gds/<date>_<source>_ebeam_TSRI.gds"`; (4) `invert_wafer_tone.py … --dies-and-streets --no-dxf` (add `--tiau-wafer-mask tmp/A12_wafer_fields.gds --wafer-marker-gap 60 --wafer-marker-sites <10/field>` only with wafer fields).

**Marker QComponents** (`pattern design/marker/{nthu_tiau_marker,tsri_a12_mark}.py`): after any edit, run `python -I -X utf8 -B code/fab/check_marker_references.py` (must print `ALL MATCH`, XOR ≤ 10 nm).

---

## 3. E-beam GDS (per site)

- Written directly by script to `<SITE> ebeam gds/<date>_<source>_ebeam_<SITE>.gds` (never copy/rename).
- Junction layers: `1–4` or `11–14` when base is on `1/0` ([ebeam_junction.md](ebeam_junction.md)); record layer map, EJ inputs, and calibration in README/manifest.
- Base metal: reference layer only, vertex-identical to this delivery's positive (record positive SHA256 in `made_from`/`checks`), plus site marker layers (`2/0`, `3/0`).

---

## 4. Folder layout and marker references

<a id="4-folder-layout-and-marker-references"></a>

```text
Fabrication output/
  Template/                       tracked: site folders, marker refs, READMEs (never edit)
  <YYYYMMDD>/                     one delivery; local only (git-ignored; revisions use _r2)
    README.md, manifest.json, <date>_<source>_report.pdf, parameter_sheets.{json,_source.py}
    Laser writer gds/             README.md, <date>_<source>_positive.gds, _etch.gds (+ _etch.dxf if asked)
    Single die gds/               optional (if asked): README.md + source *_fab.gds copies
    <SITE> ebeam gds/             README.md, <date>_<source>_ebeam_<SITE>.gds
    tmp/                          build intermediates; delete before sending
```

- Build all intermediates in `tmp/` (`--out tmp/...`, `--assembly-dir tmp`), move final positive/etch into `Laser writer gds/`, copy all check results into `manifest.json` (`checks`/`grid`), then delete `tmp/`. Never store layout scripts or copy `Template/` marker files into a delivery. `<source>`: wafer stem or `<Design>_<rev>` (no spaces).

| Fixed marker reference (in `Fabrication output/Template/`) | SHA256 |
|---|---|
| `NTHU ebeam gds/TiAu_marker_wafer_4inch.gds` (3/0, 24 polys) | `7eafe6bec85db93ff614aa0e705673bcb0cdebd43cc3527b3315acddfe989f78` |
| `NTHU ebeam gds/TiAu_marker_chip_single_die.gds` (2/0, 36 polys) | `d66472dbaec88d81aa89b861ee7e23d2ec0519a2b73eac36d684c76958ab98fb` |
| `TSRI ebeam gds/A12mark_TSRI.gds` | `8d91a98d5b449c86eff7c0abfe6f32dea42ffd85907c6e938ab69a2629149aad` |

### 4.1 NTHU delivery procedure

<a id="41-nthu-delivery-procedure"></a>

From repo root in `qmetal` (`D = "Fabrication output/<date>"`, `T = "$D/tmp"`, scripts in `code/fab/`):

| # | Step | Command |
|---|---|---|
| 1 | Assemble 45 dies + crosses | `assemble_wafer_mask2_grid.py <folder> --out $T --stem <date>_<source>_raw --devices-only --input D2=… …` |
| 2 | Open chip-marker ground | `marker_ground_opening.py $T/<…>_raw.gds --out-stem <date>_<source>_positive` |
| 3 | E-beam GDS + marker check | `tiau_marker_overlay.py $D --out tmp/tiau_overlay --stem <…>_positive --assembly-dir $T --deliver-gds "$D/NTHU ebeam gds/<date>_<source>_ebeam_NTHU.gds"` |
| 4 | Etch tone | `invert_wafer_tone.py $T --source-stem <…>_positive --output-stem <date>_<source>_etch --dies-and-streets --no-dxf --tiau-wafer-mask "Fabrication output/Template/NTHU ebeam gds/TiAu_marker_wafer_4inch.gds"` |
| 5 | Move deliverables | Move `_positive.gds` and `_etch.gds` (and requested DXF) to `$D/Laser writer gds/` |
| 6 | Record & clean | Record SHA256s + step 1–4 checks in `manifest.json`; write READMEs & report (§5); delete `$T` |

**Expected:** 45 dies, 180/180 chip `die/clear`, 8/8 wafer `outside_dies/clear`, `0 µm²` metal in openings, complement pass, 60 dicing crosses retained, nothing exposed past die array.

---

## 5. Delivery README, `manifest.json`, and Report PDF

- **`README.md` (English, concise):** date, revision, replaced delivery, site, source Design/revision + `final_selection`, tone/layers, grid/die IDs, markers, checks, pending items.
- **`manifest.json`:** `date`, `revision`, `replaces`, `ebeam_site`, `source` (`gds`, `sha256`, `design_revision`, `final_selection`), `grid`, `markers`, `files` (`path`, `sha256`, `tone`/`scope`/`made_from`, `layers`, `ej_inputs_ghz`), `scripts`, `checks`, `pending`.
- **Report PDF** (`<date>_<source>_report.pdf`, required): built by `parameter_sheets_source.py` + `code/general/parameter_pdf.py` (keep `parameter_sheets.json` next to it with relative non-tmp image paths):
  - **Page 1:** wafer overview read from `manifest.json` + wafer map rendered from `grid.die_placement`.
  - **Design pages:** `fig/chip.png` (stop on revision mismatch with `fig/README.md` → re-render first per [layout_figures.md](layout_figures.md)), source fab GDS + SHA256, followed by the three tiers from [parameter_provenance.md §3.1](parameter_provenance.md#31-standard-three-tier-parameter-presentation-readme-and-delivery-pdf) (Tier 1 from `fab_junction_targets` at same revision, printing `NOT SET` if missing — never HFSS `L`; Tier 2 citing run ID/status; Tier 3 or `Not run`). Rebuild & update SHA256 after any change.

---

## 6. Checklist before sending

1. Streets, die IDs, tones, and complement check pass (§1); NTHU has all 60 dicing crosses.
2. Markers pass (§2): NTHU matches §4.1; TSRI has 0 unresolved `conflict`, all `clear`, and TSRI confirmation (else review draft); NCKU none.
3. E-beam file written directly with markers + junctions (or listed in `pending`) from this delivery's positive (§3).
4. Units `µm` (`1 nm`), new dated folder, `files` ↔ disk exact match, unique SHA256s (except requested `Single die gds/` copies), `tmp/` deleted.
5. Report PDF rebuilt, chip images match fab GDS revision, no `NOT SET` targets, PDF SHA256 in manifest.
6. Source version explicitly user-confirmed ([parameter_provenance.md §6](parameter_provenance.md#6-final-version-confirmation-before-commitpush)); unconfirmed items in `pending`. *(Manual file-list check until single-step delivery script exists.)*
