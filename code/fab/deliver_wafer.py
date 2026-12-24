"""Single-command orchestrator for the 6-step NTHU / TSRI 4-inch wafer delivery pipeline.

Automates ``skill/fabrication_output.md`` §4.1:
  1. ``assemble_wafer_mask2_grid.py`` (45 dies + dicing crosses)
  2. ``marker_ground_opening.py`` (open bare rectangles around chip markers)
  3. ``tiau_marker_overlay.py`` / ``tsri_marker_overlay.py`` (site e-beam GDS + clearance checks)
  4. ``invert_wafer_tone.py --dies-and-streets --no-dxf`` (positive -> etch complement)
  5. Move final ``_positive.gds`` / ``_etch.gds`` into ``Laser writer gds/``
  6. Write ``manifest.json`` with SHA256 hashes and clean ``tmp/`` (unless ``--keep-tmp``).

Usage::

    python -B code/fab/deliver_wafer.py --date 20261224 --source batch1 --site NTHU \
        --input D2=path/to/d2_fab.gds --input D3=path/to/d3_fab.gds --dry-run
"""
from __future__ import annotations

import argparse
from datetime import datetime
import json
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
FAB_DIR = Path(__file__).resolve().parent
if str(FAB_DIR) not in sys.path:
    sys.path.insert(0, str(FAB_DIR))

from wafer_tone_helpers import sha256_file  # noqa: E402


def build_delivery_commands(
    *,
    python_exe: str,
    date: str,
    source: str,
    site: str,
    inputs: list[str],
    delivery_dir: Path,
    devices_only: bool = True,
    with_dxf: bool = False,
) -> list[tuple[str, list[str]]]:
    """Return ordered ``(step_name, argv)`` pairs for the delivery pipeline."""
    tmp = delivery_dir / 'tmp'
    raw_stem = f'{date}_{source}_raw'
    pos_stem = f'{date}_{source}_positive'
    etch_stem = f'{date}_{source}_etch'
    site_upper = site.upper()

    step1 = [python_exe, '-X', 'utf8', '-B', str(FAB_DIR / 'assemble_wafer_mask2_grid.py'),
             str(delivery_dir), '--out', str(tmp), '--stem', raw_stem]
    if devices_only:
        step1.append('--devices-only')
    for spec in inputs:
        step1 += ['--input', spec]

    if site_upper == 'NTHU':
        marker_ref = ROOT / 'Fabrication output' / 'Template' / 'NTHU ebeam gds' / 'TiAu_marker_wafer_4inch.gds'
        step2 = [python_exe, '-X', 'utf8', '-B', str(FAB_DIR / 'marker_ground_opening.py'),
                 str(tmp / f'{raw_stem}.gds'), '--out-stem', pos_stem]
        step3 = [python_exe, '-X', 'utf8', '-B', str(FAB_DIR / 'tiau_marker_overlay.py'),
                 str(delivery_dir), '--out', str(tmp / 'tiau_overlay'),
                 '--stem', pos_stem, '--assembly-dir', str(tmp),
                 '--deliver-gds', str(delivery_dir / 'NTHU ebeam gds' / f'{date}_{source}_ebeam_NTHU.gds')]
        step4 = [python_exe, '-X', 'utf8', '-B', str(FAB_DIR / 'invert_wafer_tone.py'),
                 str(tmp), '--source-stem', pos_stem, '--output-stem', etch_stem,
                 '--dies-and-streets', '--tiau-wafer-mask', str(marker_ref)]
    elif site_upper == 'TSRI':
        step2 = [python_exe, '-X', 'utf8', '-B', str(FAB_DIR / 'marker_ground_opening.py'),
                 str(tmp / f'{raw_stem}.gds'), '--mask', str(tmp / 'A12_chip_single_die.gds'),
                 '--group-gap', '60', '--sites-per-die', '8', '--out-stem', pos_stem]
        step3 = [python_exe, '-X', 'utf8', '-B', str(FAB_DIR / 'tsri_marker_overlay.py'),
                 str(delivery_dir), '--out', str(tmp / 'tsri_overlay'),
                 '--stem', pos_stem, '--assembly-dir', str(tmp),
                 '--deliver-gds', str(delivery_dir / 'TSRI ebeam gds' / f'{date}_{source}_ebeam_TSRI.gds')]
        step4 = [python_exe, '-X', 'utf8', '-B', str(FAB_DIR / 'invert_wafer_tone.py'),
                 str(tmp), '--source-stem', pos_stem, '--output-stem', etch_stem, '--dies-and-streets']
    elif site_upper == 'NCKU':
        step2 = []
        step3 = []
        step4 = [python_exe, '-X', 'utf8', '-B', str(FAB_DIR / 'invert_wafer_tone.py'),
                 str(tmp), '--source-stem', raw_stem, '--output-stem', etch_stem, '--dies-and-streets']
    else:
        raise ValueError(f'Unsupported site {site!r}; expected NTHU, TSRI, or NCKU')

    if not with_dxf:
        step4.append('--no-dxf')

    cmds = [('assemble_wafer', step1)]
    if site_upper == 'TSRI':
        cmds.append(('tsri_write_references', [
            python_exe, '-X', 'utf8', '-B', str(FAB_DIR / 'tsri_marker_overlay.py'),
            '--write-references', str(tmp),
        ]))
    if step2:
        cmds.append(('marker_ground_opening', step2))
    if step3:
        cmds.append(('marker_overlay_ebeam', step3))
    cmds.append(('invert_wafer_tone', step4))
    return cmds


def _record_manifest(delivery_dir: Path, date: str, source: str, site: str, inputs: list[str], cmds: list) -> dict:
    files = []
    for sub in ('Laser writer gds', f'{site.upper()} ebeam gds', 'Single die gds'):
        folder = delivery_dir / sub
        if not folder.is_dir():
            continue
        for f in sorted(folder.iterdir()):
            if f.is_file() and f.suffix.lower() in ('.gds', '.dxf'):
                files.append({
                    'path': f.relative_to(delivery_dir).as_posix(),
                    'sha256': sha256_file(f),
                    'bytes': f.stat().st_size,
                })
    manifest = {
        'date': date,
        'source': source,
        'ebeam_site': site.upper(),
        'created_at': datetime.now().isoformat(timespec='seconds'),
        'inputs': inputs,
        'scripts': [name for name, _ in cmds],
        'files': files,
        'pending': ['Rebuild and link parameter report PDF before sending (skill/fabrication_output.md §5).'],
    }
    (delivery_dir / 'manifest.json').write_text(json.dumps(manifest, indent=2), encoding='utf-8')
    return manifest


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description='Single-command NTHU/TSRI/NCKU wafer delivery pipeline.')
    ap.add_argument('--date', required=True, help='Delivery date tag (YYYYMMDD)')
    ap.add_argument('--source', required=True, help='Delivery source stem (no spaces)')
    ap.add_argument('--site', choices=('NTHU', 'TSRI', 'NCKU'), default='NTHU')
    ap.add_argument('--input', action='append', default=[], required=True, help='KEY=path/to/fab.gds (repeatable)')
    ap.add_argument('--out-root', type=Path, default=ROOT / 'Fabrication output')
    ap.add_argument('--grid-61', action='store_true', help='Use full 61-slot grid instead of 45-die devices-only')
    ap.add_argument('--with-dxf', action='store_true', help='Also emit DXF etch artwork')
    ap.add_argument('--keep-tmp', action='store_true', help='Retain tmp/ intermediates for debugging')
    ap.add_argument('--dry-run', action='store_true', help='Print commands without executing')
    args = ap.parse_args(argv)

    delivery_dir = args.out_root / args.date
    cmds = build_delivery_commands(
        python_exe=sys.executable,
        date=args.date,
        source=args.source,
        site=args.site,
        inputs=args.input,
        delivery_dir=delivery_dir,
        devices_only=not args.grid_61,
        with_dxf=args.with_dxf,
    )

    if args.dry_run:
        print(f'[DRY RUN] Delivery directory: {delivery_dir}')
        for name, argv_step in cmds:
            print(f'  [{name}] ' + ' '.join(argv_step))
        return 0

    (delivery_dir / 'Laser writer gds').mkdir(parents=True, exist_ok=True)
    if args.site != 'NCKU':
        (delivery_dir / f'{args.site} ebeam gds').mkdir(parents=True, exist_ok=True)
    tmp = delivery_dir / 'tmp'
    tmp.mkdir(parents=True, exist_ok=True)

    for name, argv_step in cmds:
        print(f'=== Step: {name} ===')
        res = subprocess.run(argv_step, cwd=str(ROOT))
        if res.returncode != 0:
            raise SystemExit(f'Step {name} failed with exit code {res.returncode}')

    pos_stem = f'{args.date}_{args.source}_{"raw" if args.site == "NCKU" else "positive"}'
    etch_stem = f'{args.date}_{args.source}_etch'
    lw_dir = delivery_dir / 'Laser writer gds'
    for src, dst_name in (
        (tmp / f'{pos_stem}.gds', f'{args.date}_{args.source}_positive.gds'),
        (tmp / f'{etch_stem}.gds', f'{etch_stem}.gds'),
        (tmp / f'{etch_stem}.dxf', f'{etch_stem}.dxf'),
    ):
        if src.is_file():
            shutil.move(str(src), str(lw_dir / dst_name))

    manifest = _record_manifest(delivery_dir, args.date, args.source, args.site, args.input, cmds)
    if not args.keep_tmp and tmp.is_dir():
        shutil.rmtree(tmp)
    print(f'Delivery complete: {delivery_dir} ({len(manifest["files"])} deliverable file(s))')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
