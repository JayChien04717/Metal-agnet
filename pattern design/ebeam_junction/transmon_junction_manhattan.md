# `TransmonJunctionManhattan`

Two-layer e-beam mask drawing for a Manhattan-style Josephson junction (single JJ or 2-JJ SQUID) on a transmon or tunable coupler. Two drawing styles:

| `junction_style` | Geometry | What sets the junction area |
|---|---|---|
| `'square'` (default; PCM `Allspice_PCM_PAD120_LineGap_v3`) | 4 × 8 µm pads at 45° with 0.5 µm rounded corners; fixed fingers (120 nm horizontal, 100 nm vertical) ending on a **junction square**; 5 × 9 µm undercut boxes with r = 0.5 µm corners; no tip boxes | `jjN_square_size` (PCM: 0.6–5.5 µm, 1.8 µm reference). Top-left corner pinned at the finger crossing `(cross_x − wy/2, cross_y + wx/2)`; the square grows to +x / −y |
| `'stub'` (legacy PCM) | Sharp 4 × 8 µm pads, fingers crossing at `(+2, −2) µm` with 1 µm stubs, sharp 5 × 9 µm undercut boxes, 1 µm finger-tip undercut boxes | Finger crossing `jjN_finger_x_width × jjN_finger_y_width` |

Size the square from EJ with [`code/qubit/manhattan_jj_model.py`](../../code/qubit/manhattan_jj_model.py). Rebuilt geometry matches the vendor PCM v3 GDS to an XOR of ≈ 0.01 µm² per JJ, for squares from 0.6 to 5.5 µm and for the legacy style.

## Orientation rule

All Manhattan junctions on a chip keep their fingers strictly along the chip `x` and `y` axes so one two-angle shadow evaporation covers every junction (0/90/180/270°, never 45°). When `squid='True'`, branch 2 (`jj2`) is branch 1 (`jj1`) translated along `+x` by `squid_spacing`, never mirrored.

## Options

| Option | Default | Role |
|---|---|---|
| `junction_style` | `'square'` | `'square'` (current) or `'stub'` (legacy) |
| `jj1_finger_x_width` | `'120nm'` | Horizontal finger width (y-extent) of JJ1 |
| `jj1_finger_y_width` | `'100nm'` | Vertical finger width (x-extent) of JJ1 |
| `jj2_finger_x_width`, `jj2_finger_y_width` | `'120nm'`, `'100nm'` | Same for JJ2 (when `squid='True'`) |
| `jj1_square_size`, `jj2_square_size` | `'1.8um'` | Junction square side per branch (`'square'` only; ≥ both finger widths) |
| `pad_corner_radius` | `'0.5um'` | Pad corner rounding (`'square'` only) |
| `finger_stub_length` | `'1.0um'` | Finger extension past the crossing (`'stub'` only) |
| `cross_x`, `cross_y` | `'2.0um'`, `'-2.0um'` | Centre of the finger crossing in the JJ local frame |
| `pad_length`, `pad_width` | `'8.0um'`, `'4.0um'` | Size of each 45°-rotated landing pad |
| `pad_inner_gap` | `'4.456um'` | Inner separation between the two pads along the +45° axis |
| `pad_undercut_margin` | `'0.5um'` | Undercut/bandage margin around each pad (→ 5 × 9 µm) |
| `tip_undercut_length`, `tip_undercut_overlap`, `tip_undercut_margin` | `'1.0um'`, `'0.1um'`, `'0.125um'` | Finger-tip undercut boxes (`'stub'` only) |
| `squid` | `'True'` | `'True'` draws two translated JJs (`jj1`, `jj2`); `'False'` draws one centred JJ |
| `squid_spacing` | `'30um'` | Centre-to-centre x separation between `jj1` and `jj2` |
| `layer_jj` | `'1'` | GDS layer for the main JJ polygon (PCM v3 uses `'13'`; chips often `'11'`) |
| `layer_jj_undercut` | `'2'` | GDS layer for undercut/bandage boxes (PCM v3 uses `'18'`; chips often `'12'`) |
| `jj_metal` | `'True'` | `'False'` omits all polygons |

## Pins

For each drawn branch `N` (`1`, and `2` when `squid='True'`):
- `top_jjN`: centre of the upper-right landing pad, outward normal along +45°.
- `bottom_jjN`: centre of the lower-left landing pad, outward normal along −135°.
