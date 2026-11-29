# -*- coding: utf-8 -*-
"""Backward-compatible Design13 shim re-exporting shared `QecQubit` from `pattern design/transmon/qec_qubit.py`."""
from qec_qubit import CORNER_ANG, QecQubit as ScalablePadQubit

__all__ = ['CORNER_ANG', 'ScalablePadQubit']
