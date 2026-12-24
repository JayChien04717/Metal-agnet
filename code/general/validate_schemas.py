"""Validate Design JSON metadata, layout JSON files, and run records against ``schemas/*.schema.json``.

Usage::

    python -B code/general/validate_schemas.py --all-designs
    python -B code/general/validate_schemas.py --design Design11_Transmon2Q_Manhattan
    python -B code/general/validate_schemas.py --file path/to/run.json --schema run
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
SCHEMA_DIR = ROOT / 'schemas'
SCHEMA_FILES = {
    'design': 'design.schema.json',
    'placement': 'placement.schema.json',
    'routes': 'routes.schema.json',
    'run': 'run.schema.json',
}

CANONICAL_DESIGN_RECOMMENDED = (
    'schema_version',
    'design_id',
    'status',
    'geometry_revision',
    'airbridges',
    'adopted_results',
    'final_selection',
    'release_confirmation',
)


def load_schema(kind: str) -> dict:
    if kind not in SCHEMA_FILES:
        raise ValueError(f'Unknown schema kind {kind!r}; expected one of {sorted(SCHEMA_FILES)}')
    return json.loads((SCHEMA_DIR / SCHEMA_FILES[kind]).read_text(encoding='utf-8'))


def validate_object(obj: dict, kind: str) -> list[str]:
    """Return list of human-readable JSON Schema validation error strings."""
    import jsonschema

    schema = load_schema(kind)
    validator = jsonschema.Draft202012Validator(schema)
    errors = []
    for err in sorted(validator.iter_errors(obj), key=lambda e: list(e.absolute_path)):
        loc = '.'.join(str(p) for p in err.absolute_path) or '<root>'
        errors.append(f'{loc}: {err.message}')
    return errors


def validate_file(path: Path, kind: str) -> list[str]:
    try:
        obj = json.loads(Path(path).read_text(encoding='utf-8'))
    except Exception as exc:
        return [f'<parse>: {exc}']
    return validate_object(obj, kind)


def check_design_dir(design_dir: Path) -> dict:
    """Validate ``design.json`` plus optional ``layout/placement.json`` and ``layout/routes.json``."""
    errors = {}
    warnings = []
    dj = design_dir / 'design.json'
    if dj.is_file():
        errs = validate_file(dj, 'design')
        if errs:
            errors['design.json'] = errs
        data = json.loads(dj.read_text(encoding='utf-8'))
        missing_rec = [k for k in CANONICAL_DESIGN_RECOMMENDED if k not in data]
        if missing_rec:
            warnings.append(f'design.json missing recommended keys: {missing_rec}')
        if 'adopted_runs' in data and 'adopted_results' not in data:
            warnings.append("design.json uses legacy key 'adopted_runs'; prefer 'adopted_results'")
        if 'revision' in data and 'geometry_revision' not in data:
            warnings.append("design.json uses legacy key 'revision'; prefer 'geometry_revision'")
        if data.get('substrate') in ('silicon', 'Si'):
            warnings.append("design.json substrate is ambiguous ('silicon'); specify 'silicon_eps11p45' / eps_r=11.45")
    else:
        errors['design.json'] = ['missing design.json']

    pl = design_dir / 'layout' / 'placement.json'
    if pl.is_file():
        errs = validate_file(pl, 'placement')
        if errs:
            errors['layout/placement.json'] = errs

    rt = design_dir / 'layout' / 'routes.json'
    if rt.is_file():
        errs = validate_file(rt, 'routes')
        if errs:
            errors['layout/routes.json'] = errs

    return {
        'design': design_dir.name,
        'passed': len(errors) == 0,
        'errors': errors,
        'warnings': warnings,
    }


def all_design_dirs(root: Path = ROOT) -> list[Path]:
    return sorted(p for p in root.iterdir() if p.is_dir() and p.name.startswith('Design') and (p / 'design.json').is_file())


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description='Validate project JSON files against schemas/*.schema.json')
    ap.add_argument('--all-designs', action='store_true', help='Validate all Design*/ directories')
    ap.add_argument('--design', action='append', default=[], help='Specific Design directory name (repeatable)')
    ap.add_argument('--file', type=Path, help='Validate a single JSON file')
    ap.add_argument('--schema', choices=sorted(SCHEMA_FILES), help='Schema kind for --file')
    ap.add_argument('--json', action='store_true', help='Emit JSON report')
    ap.add_argument('--strict-warnings', action='store_true', help='Exit non-zero if warnings are present')
    args = ap.parse_args(argv)

    if args.file:
        if not args.schema:
            ap.error('--schema is required with --file')
        errs = validate_file(args.file, args.schema)
        if args.json:
            print(json.dumps({'file': str(args.file), 'schema': args.schema, 'passed': not errs, 'errors': errs}, indent=2))
        else:
            print(f'{args.file}: {"PASS" if not errs else "FAIL"}')
            for e in errs:
                print(f'  ERROR: {e}')
        return 0 if not errs else 1

    targets = [ROOT / name for name in args.design] if args.design else (all_design_dirs() if args.all_designs else [])
    if not targets:
        ap.error('Specify --all-designs, --design <name>, or --file <path> --schema <kind>.')

    reports = [check_design_dir(d) for d in targets]
    failed = any(not r['passed'] for r in reports)
    has_warn = any(r['warnings'] for r in reports)

    if args.json:
        print(json.dumps(reports, indent=2))
    else:
        for r in reports:
            status = 'PASS' if r['passed'] else 'FAIL'
            w_tag = f' ({len(r["warnings"])} warning(s))' if r['warnings'] else ''
            print(f'[{status}] {r["design"]}{w_tag}')
            for fname, errs in r['errors'].items():
                for e in errs:
                    print(f'  ERROR {fname}: {e}')
            for w in r['warnings']:
                print(f'  WARN  {w}')
    return 1 if (failed or (args.strict_warnings and has_warn)) else 0


if __name__ == '__main__':
    raise SystemExit(main())
