"""fUhligMaxShare.py — Python twin of fUhligMaxShare() (src/fUhligMaxShare.cpp)."""

from __future__ import annotations

import numpy as np

from . import _core
from ._utils import as_cube, as_matrix

__all__ = ["fUhligMaxShare"]


def fUhligMaxShare(wold, S, idx: int) -> np.ndarray:
    """Uhlig (2004) / Barsky-Sims (2011) max-share rotation vector ``h2``
    (length N, first element 0) for variable ``idx`` (1-based, as in R).
    Same as ``fUhligMaxShare(wold, S, idx)`` in R."""
    return _core.fUhligMaxShare(as_cube(wold, "wold"), as_matrix(S, "S"), int(idx)).ravel()
