# -*- coding: utf-8 -*-
"""Backward-compatible Design13 shim re-exporting shared `QecCoupler` from `pattern design/transmon/qec_coupler.py`."""
from qec_coupler import QecCoupler as FloatingTunableCoupler, _rrect

__all__ = ['FloatingTunableCoupler', '_rrect']
