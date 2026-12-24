"""Pure, testable helpers for wafer tone inversion and delivery verification.

Extracted alongside ``code/fab/invert_wafer_tone.py`` so manifest checks, cross-reach
calculations, and die-ID ordering checks can be unit-tested without KLayout/pya.
"""
from __future__ import annotations

from collections import Counter
import hashlib
from pathlib import Path


def sha256_file(path: str | Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def to_nm(coords) -> tuple[int, ...]:
    """Convert um coordinates to integer nm rounding to the 1 nm GDS database unit."""
    return tuple(round(float(x) * 1000.0) for x in coords)


def cross_reach_nm(cross_info: dict | None) -> int:
    """Maximum distance (nm) a metal dicing cross arm may extend past the street ring."""
    return round(cross_info['span_um'] * 1000.0) // 2 if cross_info else 0


def expected_placements(info: dict, *, cross_cell: str = 'ALIGNMENT_CROSS') -> Counter:
    """Compute expected ``(cell_name, (x_nm, y_nm))`` placement multiset from an assembly JSON."""
    expected = Counter((die.get('cell', die['design']), to_nm(die['centre_um'])) for die in info['dies'])
    cross_info = info.get('alignment_cross')
    if cross_info:
        expected += Counter((cross_cell, to_nm(pt)) for pt in cross_info.get('centres_um', []))
    global_info = info.get('global_marks')
    if global_info and global_info.get('centres_um'):
        gcell = global_info['cell']
        expected += Counter((gcell, to_nm(pt)) for pt in global_info['centres_um'])
    frame_info = info.get('street_frame')
    if frame_info:
        fcell = frame_info['cell']
        expected += Counter((fcell, to_nm(die['centre_um'])) for die in info['dies'])
    return expected


def check_die_id_order(info: dict) -> list[str]:
    """Verify row-major die IDs (descending y, ascending x) match ``D00..D(N-1)``."""
    ordered = sorted(info['dies'], key=lambda die: (-die['centre_um'][1], die['centre_um'][0]))
    actual = [die.get('die_id') for die in ordered]
    expected = [f'D{i:02d}' for i in range(len(ordered))]
    if actual != expected:
        raise ValueError(f'Wafer die IDs {actual[:5]}... do not match expected row order {expected[:5]}...')
    return actual


def validate_street_geometry(info: dict) -> int:
    """Check pitch, die slot size, and street width consistency; returns street width in nm."""
    street_width, = to_nm((info['street_width_um'],))
    pitch_x, pitch_y = to_nm(info['pitch_um'])
    slot_w, slot_h = to_nm(info['die_slot_size_um'])
    if pitch_x - slot_w != street_width or pitch_y - slot_h != street_width:
        raise ValueError(
            f'Die pitch ({pitch_x}, {pitch_y}) nm and slot ({slot_w}, {slot_h}) nm '
            f'disagree with street width {street_width} nm'
        )
    if street_width not in (100_000, 200_000):
        raise ValueError(f'Unexpected street width {street_width} nm (expected 100 or 200 um)')
    return street_width
