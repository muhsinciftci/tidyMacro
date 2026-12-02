"""fUhligIRF.py — Python twin of fUhligIRF() (src/fUhligIRF.cpp)."""

from __future__ import annotations

import numpy as np

from . import _core
from ._utils import as_cube, as_matrix

__all__ = ["fUhligIRF"]


def fUhligIRF(wold, S, idx: int) -> np.ndarray:
    """Uhlig max-share structural IRF (N x H) for variable ``idx`` (1-based).
    Sign: the first variable's last-horizon response is non-negative.
    Same as ``fUhligIRF(wold, S, idx)`` in R."""
    return _core.fUhligIRF(as_cube(wold, "wold"), as_matrix(S, "S"), int(idx))
