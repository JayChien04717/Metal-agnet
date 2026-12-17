# Cryogenic Superconducting Qubit Sample Holder Suite

Parametric `build123d` (OpenCASCADE) 3D CNC sample holder suite for **2-Port, 8-Port (YQuantum size), 24-Port Light-Tight, and 52-Port Flip-Chip** superconducting quantum processors. Operating and folder-standard rules live in [`skill/holder/sample_holder_design.md`](../skill/holder/sample_holder_design.md); full multi-model technical comparison lives in [SAMPLE_HOLDER_FAMILY_SPEC.md](SAMPLE_HOLDER_FAMILY_SPEC.md).

## Package Catalog (Every Folder Includes Datasheet, Exploded View & Cross-Section)

| Holder Package | Ports | Outer Size (mm) | Mass | Standard Figures (`fig/`) | Matching PCB |
|---|---:|---|---:|---|---|
| [`design5_2port/`](design5_2port/) | 2 | `48.0 × 30.0 × 6.10` | `56.64 g` | [Datasheet](design5_2port/fig/datasheet.png) · [Exploded](design5_2port/fig/exploded_view.png) · [Section](design5_2port/fig/cross_section.png) | [`pcb/design5_2port/`](../pcb/design5_2port/) |
| [`design6_8port/`](design6_8port/) | 8 | `37.5 × 45.7 × 6.10` | `50.36 g` | [Datasheet](design6_8port/fig/datasheet.png) · [Exploded](design6_8port/fig/exploded_view.png) · [Section](design6_8port/fig/cross_section.png) | [`pcb/design6_8port/`](../pcb/design6_8port/) |
| [`chip10mm_24port_lighttight/`](chip10mm_24port_lighttight/) | 24 | `68.0 × 64.0 × 6.50` | `138.78 g` | [Datasheet](chip10mm_24port_lighttight/fig/datasheet.png) · [Exploded](chip10mm_24port_lighttight/fig/exploded_view.png) · [Section](chip10mm_24port_lighttight/fig/cross_section.png) | [`pcb/chip10mm_24port_lighttight/`](../pcb/chip10mm_24port_lighttight/) |
| [`design14_d3_52port/`](design14_d3_52port/) | 52 | `108.0 × 98.0 × 7.30` | `395.50 g` | [Datasheet](design14_d3_52port/fig/datasheet.png) · [Exploded](design14_d3_52port/fig/exploded_view.png) · [Section](design14_d3_52port/fig/cross_section.png) | [`pcb/design14_d3_52port/`](../pcb/design14_d3_52port/) |
| [`radiation_shield_xld400/`](radiation_shield_xld400/) | up to 52 | `Ø170 × 245 mm` | `5.19 kg` | [Exploded + BOM](radiation_shield_xld400/fig/shield_exploded_assembly_demo.png) · [Engineering](radiation_shield_xld400/fig/shield_engineering_views.png) · [XLD400 Fit](radiation_shield_xld400/fig/xld400_fridge_integration.png) | All 4 holders above |

## Standard Directory Layout

```text
sample_holder/
├── README.md                             # Master catalog & quick links
├── SAMPLE_HOLDER_FAMILY_SPEC.md          # Complete family comparison spec
├── common/cad_utils.py                   # Shared build123d real-R-fillet CAD engine
├── scripts/
│   ├── run_all.py                        # Build all 4 STEP/STL assemblies
│   ├── audit_mechanical_dfm.py           # Automated 3D B-rep 0.00000 mm³ interference audit
│   ├── render_holder_standard_figs.py    # Generate fig/exploded_view.png & fig/cross_section.png for all 4 holders
│   ├── render_other3_datasheets.py       # Generate fig/datasheet.png for 2P / 24P-LT / 52P
│   └── render_all4_pbr_studio.py         # 4K PBR family showcases (sample_holder/fig/)
├── <package>/
│   ├── README.md                         # Embedded datasheet, exploded view, cross-section & specs
│   ├── build_sample_holder.py            # Parametric build123d builder
│   ├── fig/
│   │   ├── datasheet.png                 # 1-page commercial datasheet with mm dimensions
│   │   ├── exploded_view.png             # Dual-side (+Z & -Z) 3D PBR exploded view
│   │   └── cross_section.png             # Annotated X-Z mechanical & cryogenic cross-section
│   └── output/                           # Local only (gitignored: .step, .stl, mass_report.json)
└── radiation_shield_xld400/              # Bluefors XLD400 10 mK 3-layer radiation & magnetic shield
```

## Quick Commands (`qmetal` environment)

```powershell
# Rebuild all 4 sample holder STEP/STL assemblies (output/ stays local, gitignored)
python sample_holder/scripts/run_all.py

# Run exact OpenCASCADE 3D B-rep interference & DFM audit (must report 0 issues)
python sample_holder/scripts/audit_mechanical_dfm.py

# Regenerate all standard per-holder figures (datasheet, exploded view, cross-section)
python sample_holder/scripts/render_other3_datasheets.py
python sample_holder/scripts/render_holder_standard_figs.py
python sample_holder/scripts/render_all4_pbr_studio.py
```

## 4K Photorealistic PBR Family Showcase (All 4 Models — 0 Issues Verified)

![All 4 Sample Holders Top & Bottom PBR Showcase](fig/all4_pbr_studio_top_bottom.png)

![All 4 Sample Holders Dual-Side Exploded PBR Showcase](fig/all4_pbr_studio_exploded.png)
