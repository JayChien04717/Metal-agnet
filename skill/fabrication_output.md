# Fabrication output: wafer assembly, streets, die IDs, tones, and e-beam markers

Every GDS sent to a fab goes under `Fabrication output/<YYYYMMDD>/`, in a folder for its tool or e-beam site. Single-die masks: [gds_export.md](gds_export.md). Junction masks: [ebeam_junction.md](ebeam_junction.md).

---

## 1. Required content of every delivered wafer GDS

| # | Item | Rule |
|---|---|---|
| 1 | **Dicing streets** | One full street width around each **populated** die, the same in both tones. Streets never continue past the die array, which would only add writing time. NTHU grid: 200 µm streets (10 mm dies, 10.2 mm pitch). Standard 8 × 8 grid: 100 µm |
| 2 | **Die IDs** | A unique ID per populated die, in addition to the design ID (§1.1) |
| 3 | **Positive and etch** | `*_positive.gds` (polygons = metal) and `*_etch.gds` (polygons = exposed), made from **one** positive. Inside the exposed area they are exact complements; check that text reads correctly in both. Use `--no-dxf` unless the user explicitly asks for DXF |
| 4 | **Site markers** | Where the site needs them, in **bare rectangles**. Change the positive **before** inverting it (§2) |

Junctions go only in the site's e-beam file (§3), never in laser-writer files. Assembly uses `assemble_wafer.py` (standard grid; optional `--output-stem`) or `assemble_wafer_mask2_grid.py` (NTHU grid). `invert_wafer_tone.py --source-stem …` makes the etch. All are in `code/fab/`.

### 1.1 4-inch wafer placement IDs and tone inversion

<a id="4-inch-wafer-placement-ids"></a>

* **Order:** highest y first, then lowest x first. Skip empty slots. Number from `D00` with at least two digits.
* **Text:** polygons on the process layer, 100 µm high, 50 µm inside the die's top and right edges. Etch it into solid ground, or draw it as metal if a vendor die's corner is blank. Check for collisions first, and keep the streets and alignment crosses intact.
* **Records:** the assembly JSON lists each die's ID, cell, region, centre and local text bounds. Share the source cells and use one wrapper per die.
* **Etch layers:** GDS `1/0` (exposure) and `99/0` (wafer guide). A requested DXF uses closed µm polylines on `L1D0` / `L99D0`. Read every output back and check the ID order and position, streets and text direction.

| `invert_wafer_tone.py` option | Exposed | Stays metal | Suffix |
|---|---|---|---|
| `--dies-and-streets` (default) | Die etches and the streets around populated dies, up to the die array edge. `--streets-to-edge` gives the old full-wafer lines | Crosses, street-frame collar, rest of the wafer | `_etch_dies_and_streets` + check JSON. Deliveries use `--output-stem <date>_<source>_etch` |
| `--dies-only` | Die etches | Everything outside the dies | `_etch_dies_only` |
| `--dies-and-crosses` | Die etches and 250 µm / 5 µm street crosses | Streets and wafer edge | `_etch_dies_and_crosses` |
| `--wafer` | Everything inside the wafer guide | Alignment crosses | `_etch` |

**NTHU dicing crosses (required).** Device-only NTHU wafers (`--devices-only`) need a **250 × 250 µm metal plus with 5 µm strokes** (`ALIGNMENT_CROSS`, same as NCKU) at **every die-corner street intersection**. The streets have no other metal.
* The crosses are metal in the positive and unexposed in the etch. The outer arm of an edge cross may extend 25 µm past the street ring.
* The assembly JSON records them as `alignment_cross` (`span_um`, `stroke_um`, `centres_um`). `invert_wafer_tone.py` checks that every cross survives, that none touches a die or wafer-marker rectangle, and that nothing past the die array is exposed.
* Never deliver an NTHU wafer without them. The old 800 µm `STREET_FRAME` is retired.

---

## 2. Alignment markers by e-beam site

| Site | Markers | Status |
|---|---|---|
| **NTHU** | TiAu wafer and chip markers | Defined |
| **TSRI** | A12 marks (`A12mark_TSRI.gds`) | **Draft:** plan chosen 2026-11-24, not yet confirmed by TSRI; review drafts only |
| **NCKU** | None | — |

* **Changing the site is a new layout revision:** put the site's marker component in `placement.json` ([layout_structure.md](layout_structure.md)).
* **All Designs stay clear of both sites' markers** ([chip_drc.md B11a](chip_drc.md)). Check this in Stage 1 and again on the mask.
* **Bare rectangles** are the marker group's bounding box + 50 µm per side. They are empty in the positive and exposed in the etch, including wafer markers outside the dies. Base metal has no marker artwork.

### NTHU: TiAu markers

NTHU reuses an existing TiAu mask with fixed positions, so the wafer must use its grid: odd 9 × 9, 10.2 mm pitch, one die at (0, 0). **Use only the 45 dies in the inner 7 × 7 without its corners `(±3, ±3)`.** The 12 outer slots (`|ix| = 4` or `|iy| = 4`) are used for clamping. A wafer on another grid cannot go to NTHU. The grid map and full coordinates are in [note/tiau_marker_alignment.md](../note/tiau_marker_alignment.md).

| | Wafer markers (`3/0`) | Chip markers (`2/0`) |
|---|---|---|
| Reference in `Template/NTHU ebeam gds/` | `TiAu_marker_wafer_4inch.gds` | `TiAu_marker_chip_single_die.gds` |
| Sites | 8 sites outside the dies. Boxes of 2300 × 3155 µm at `(±22500, +37547.5)`, `(±22500, −37432.5)`, `(±37350, +23297.5)` and `(±37350, −22702.5)` µm | 4 per die. Boxes of 84 × 68 µm at `(±2507.25, ±4100)` µm (40 µm cross at `(±2529.25, ±4102.5)` µm) |
| Bare rectangle | 2400 × 3255 µm, with no die, ID, street or metal inside (nearest street 55 µm away) | 184 × 168 µm, cut in every source cell by `marker_ground_opening.py --margin 50` |
| `tiau_marker_overlay.py` result | 8/8 `outside_dies/clear` | 4 per die `clear`; no metal in the opening and no die ID touched |

### TSRI: A12 marks

Reference: `Template/TSRI ebeam gds/A12mark_TSRI.gds` (layer 0/0, 12 × 12 mm). It has four 4 × 4 fine-cross groups at `{±3100…±3400}` µm, four 1200 µm coarse crosses at `(±3600, ±4200)` µm, and two 500 × 50 µm diagonal corner L marks at `(±6000, ±6000)` µm. Until TSRI confirms this plan, send review drafts only.

* **In each die (`2/0` in the e-beam file):** the fine groups and coarse crosses, centred on the die (`TSRIA12Mark` / `a12_groups()`) and within ±4.8 mm. Bare rectangles are 450 × 450 µm (fine) and 1300 × 1300 µm (coarse). Check launch pads, ID text and CPWs near `(±3.6, ±4.2)` mm.
* **Corner L marks** belong to the dicing-street artwork, not the chip component. `a12_groups(include_corners=True)` returns them for the reference check. List them in `pending` until they are drawn.
* **Wafer marks:** none by default. If TSRI asks, add complete fields on `3/0` with `tsri_marker_overlay.py --wafer-field X,Y`.
* **Check for conflicts before cutting the openings** (`tsri_marker_overlay.py --classify-stem <raw>`). `conflict` means an opening would cut a gap, trace, pad or text. Fix the Design layout before sending, and list the conflict in `pending` until then.
* **Procedure:** §4.1 with these changes:
  1. `tsri_marker_overlay.py --write-references tmp/` makes the single-die reference.
  2. `marker_ground_opening.py --mask tmp/A12_chip_single_die.gds --group-gap 60 --sites-per-die 8` cuts the openings.
  3. `tsri_marker_overlay.py … --deliver-gds "<SITE> ebeam gds/<date>_<source>_ebeam_TSRI.gds"` writes the e-beam file and site checks.
  4. `invert_wafer_tone.py … --dies-and-streets --no-dxf` writes the etch. Only with wafer fields, add `--tiau-wafer-mask tmp/A12_wafer_fields.gds --wafer-marker-gap 60 --wafer-marker-sites <10 per field>`.

**Marker components:** `nthu_tiau_marker.py` (`TiAuChipMarker`, `TiAuWaferMarker`) and `tsri_a12_mark.py` (`TSRIA12Mark`) in `pattern design/marker/` redraw the reference files, which stay fixed. After editing a component, run `python -I -X utf8 -B code/fab/check_marker_references.py`; it must print `ALL MATCH` (no XOR region wider than 10 nm).

---

## 3. E-beam GDS (per site)

- **File:** `<SITE> ebeam gds/<date>_<source>_ebeam_<SITE>.gds`. The script writes it there directly (NTHU: `tiau_marker_overlay.py --deliver-gds`); never copy or rename another file.
- **Junction layers:** 1–4, or 11–14 if the base metal is on 1/0 ([ebeam_junction.md](ebeam_junction.md)). Put the layer map in the README and manifest.
- **Base metal:** for reference only, built from this delivery's laser-writer positive with identical vertices. Record the positive's SHA256 in the manifest (`made_from` / `checks`).
- **Markers:** keep their reference layers (NTHU: chip `2/0`, wafer `3/0`).
- **Junction sizes:** calculated with `jj_resistance_model.py`. Record the EJ inputs and calibration in the README. For Manhattan, see the limits in [ebeam_junction.md §6](ebeam_junction.md).

---

## 4. Folder layout and marker references

```text
Fabrication output/
  Template/                          tracked: site folders, marker references, READMEs; never edit
    Laser writer gds/   NTHU ebeam gds/   TSRI ebeam gds/   NCKU ebeam gds/ (no marker)
  <YYYYMMDD>/                        one delivery; local only (git-ignored)
    README.md, manifest.json, <date>_<source>_report.pdf       required
    parameter_sheets.json, parameter_sheets_source.py          report spec and builder
    Laser writer gds/                README.md, <date>_<source>_positive.gds, _etch.gds (+ _etch.dxf if requested)
    Single die gds/                  only if requested: README.md + copies of the source *_fab.gds for inspection
    <SITE> ebeam gds/                README.md, <date>_<source>_ebeam_<SITE>.gds
    tmp/                             build files; deleted before sending
```

- **Deliverables only:** laser-writer and e-beam folders contain only the files above. Build raw assemblies, check files and figures in `tmp/` (`--out tmp/...`, `--assembly-dir tmp`). Run scripts that write next to their input in `tmp/`, then **move** the final positive and etch.
- **Before deleting `tmp/`,** copy its check results (etch complement, marker overlay, openings, dicing crosses / street frame, die placement) into the manifest's `checks` / `grid`. The README commands can recreate the rest.
- **GDS files in a delivery:** one positive, one etch, one e-beam file per site, and the optional `Single die gds/` copies ([gds_export.md §2.3](gds_export.md#23-which-gds-files-may-be-written)). Never copy marker references: the e-beam file already has the markers.
- **No layout scripts:** these stay in `Design<N>/layout/`. The manifest records the Design revision.
- **New deliveries:** create only the folders you need, and adapt the site READMEs from `Template/`. Never edit a sent delivery: make `<YYYYMMDD>_r2` and name the one it replaces. `<source>` is the wafer stem or `<Design>_<rev>`, without spaces.

| Fixed marker reference | SHA256 |
|---|---|
| `NTHU ebeam gds/TiAu_marker_wafer_4inch.gds` (3/0, 24 polygons) | `7eafe6bec85db93ff614aa0e705673bcb0cdebd43cc3527b3315acddfe989f78` |
| `NTHU ebeam gds/TiAu_marker_chip_single_die.gds` (2/0, ±5 mm, 36 polygons) | `d66472dbaec88d81aa89b861ee7e23d2ec0519a2b73eac36d684c76958ab98fb` |
| `TSRI ebeam gds/A12mark_TSRI.gds` | `8d91a98d5b449c86eff7c0abfe6f32dea42ffd85907c6e938ab69a2629149aad` |

### 4.1 NTHU delivery procedure

Run from the repository root in `qmetal`, with `D = "Fabrication output/<date>"` and `T = "$D/tmp"`. Scripts are in `code/fab/`. Each step writes its own files.

| # | Step | Command | Result |
|---|---|---|---|
| 1 | Place 45 dies and the crosses | `assemble_wafer_mask2_grid.py <folder> --out $T --stem <date>_<source>_raw --devices-only --input D2=… …` | `$T/<…>_raw.gds/.json/.png` |
| 2 | Cut chip-marker openings | `marker_ground_opening.py $T/<…>_raw.gds --out-stem <date>_<source>_positive` | `$T/<…>_positive.gds/.json` |
| 3 | Make the e-beam file and check markers | `tiau_marker_overlay.py $D --out tmp/tiau_overlay --stem <…>_positive --assembly-dir $T --deliver-gds "$D/NTHU ebeam gds/<date>_<source>_ebeam_NTHU.gds"` | Delivered e-beam GDS; checks in `$T` |
| 4 | Make the etch | `invert_wafer_tone.py $T --source-stem <…>_positive --output-stem <date>_<source>_etch --dies-and-streets --no-dxf --tiau-wafer-mask "Fabrication output/Template/NTHU ebeam gds/TiAu_marker_wafer_4inch.gds"` (drop `--no-dxf` only if DXF was requested) | `$T/<…>_etch.gds` and check JSON |
| 5 | Move the final files | Move `_positive.gds` and `_etch.gds` (and any requested DXF) to `$D/Laser writer gds/` | |
| 6 | Record and clean up | Add every file's SHA256 and the checks from steps 1–4 to the manifest (counts, gaps, openings, marker summary, complement, crosses, die placement). Write the READMEs, then delete `$T` | 3 GDS + READMEs, manifest and report (§5) |

**Expected:** 45 dies; 180/180 chip sites `die/clear`; 8/8 wafer sites `outside_dies/clear`; 0 µm² of metal in openings; complement check passed; all 60 dicing crosses kept; nothing exposed past the die array.

---

## 5. Delivery README and `manifest.json`

- **`README.md`** (short, in English): date, revision, replaced delivery, e-beam site, source Design and revision, `final_selection` status, tone and layers of each file, grid, die IDs, markers and margins, checks, and pending items.
- **`manifest.json`:** `date`, `revision`, `replaces`, `ebeam_site`, `source` (`gds`, `sha256`, `design_revision`, `final_selection`), `grid`, `markers`, `files` (`path`, `sha256`, `tone`/`scope`/`made_from`, `layers`, `ej_inputs_ghz`), `scripts`, `checks`, `pending`.
- **Report PDF** (`<date>_<source>_report.pdf`, required): built by `parameter_sheets_source.py` in the delivery folder with `code/general/parameter_pdf.py`.
  - **Page 1:** the wafer. Read all values (dies, grid, streets, crosses, markers, cheese, checks) from the manifest. Draw the map from `grid.die_placement` during rendering, without saving a figure file.
  - **Design pages:** start with that Design's `fig/chip.png`, revision, source fab GDS and SHA256. The script stops if the revision in `Design<N>/fig/README.md` differs from `source.<key>.design_revision`; in that case, re-render the figures first ([layout_figures.md](layout_figures.md)).
  - **Below the image:** the three tiers from [parameter_provenance.md §3.1](parameter_provenance.md#31-standard-three-tier-parameter-presentation-readme-and-delivery-pdf). Tier 1 comes from `fab_junction_targets` in `design.json` at the same revision (otherwise stop). Missing values print **NOT SET**, never HFSS lumped values. Tier 2 cites each run ID and status. A missing Tier 3 says `Not run`.
  - After any change to the dies, sources or cheese, rebuild the PDF and update its SHA256 in the manifest.
- **`parameter_sheets.json`:** stays next to the PDF, with relative image paths that do not point to temporary files.

---

## 6. Checklist before sending

1. **Streets, IDs and tones** follow §1; the complement check passed, and any DXF matches the GDS. NTHU also has every dicing cross in both tones.
2. **Markers** follow §2:
   - **NTHU:** all expected results in §4.1.
   - **TSRI:** no unresolved `conflict` before the openings, every group `clear` after them, and TSRI has confirmed the plan. Otherwise it is only a review draft.
   - **NCKU:** no markers.
3. **E-beam file** was written directly and has the markers. Its junctions are drawn, or listed in `pending` if the site draws them. Its base metal comes from this delivery's positive.
4. **Files:** µm with 1 nm precision, in a new dated folder. GDS/DXF files and the manifest's `files` match exactly, all SHA256 values are recorded, and no two delivered files share one (except requested `Single die gds/` copies of their source). `tmp/` and all intermediates are gone.
5. **Report** was rebuilt after the last change. Each chip image matches its source fab GDS revision, no junction target is `NOT SET`, and the PDF's SHA256 is in the manifest.
6. **Confirmation:** the user explicitly confirmed the source version ([parameter_provenance.md §6](parameter_provenance.md#6-final-version-confirmation-before-commitpush)). Unconfirmed items are in `pending`.

No script makes the whole delivery yet, so check the file list by hand.
