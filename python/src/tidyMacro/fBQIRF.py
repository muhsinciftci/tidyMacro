"""fBQIRF.py — Python twin of fBQIRF() (src/fBQIRF.cpp)."""

from __future__ import annotations

import numpy as np

from . import _core
from ._utils import as_cube, as_matrix, as_scaling

__all__ = ["fBQIRF"]


def fBQIRF(wold, K, scaling=None) -> np.ndarray:
    """Blanchard-Quah structural IRFs: slice h = ``wold[:, :, h] @ K``.

    ``scaling = (variable, size)`` (variable 1-based, as in R) rescales the
    cube so that the impact response of that variable to its own shock
    equals ``size``. Same as ``fBQIRF(wold, K, scaling)`` in R.
    """
    return _core.fBQIRF(as_cube(wold, "wold"), as_matrix(K, "K"), as_scaling(scaling))
