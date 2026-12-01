"""Backward-compatibility alias: the shared implementation lives in code/layout/round_mask.py."""
from pathlib import Path as _Path
import sys as _sys

_layout = str(_Path(__file__).resolve().parents[3] / 'code' / 'layout')
if _layout not in _sys.path:
    _sys.path.insert(0, _layout)

import importlib.util as _ilu

_spec = _ilu.spec_from_file_location('_shared_round_mask', _Path(_layout) / 'round_mask.py')
_mod = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(_mod)
round_mask = _mod.round_mask
rounded_ring = _mod.rounded_ring
rounded_region = _mod.rounded_region

if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=_Path)
    parser.add_argument('output', type=_Path)
    parser.add_argument('--radius-um', type=float, default=5.0)
    args = parser.parse_args()
    round_mask(args.source, args.output, args.radius_um)
