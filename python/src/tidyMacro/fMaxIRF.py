"""fMaxIRF.py — Python twin of fMaxIRF() (src/fMaxIRF.cpp)."""

from __future__ import annotations

import numpy as np

from . import _core
from ._utils import as_cube, as_matrix

__all__ = ["fMaxIRF"]


def fMaxIRF(wold, S, var_idx: int) -> np.ndarray:
    """LR-max structural IRF (N x H): the shock with no impact effect on
    variable 1 that maximises the last-horizon response of ``var_idx``
    (1-based, as in R). Same as ``fMaxIRF(wold, S, var_idx)`` in R."""
    return _core.fMaxIRF(as_cube(wold, "wold"), as_matrix(S, "S"), int(var_idx))
