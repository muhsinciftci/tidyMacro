"""fBQIRF.py — Python twin of fBQIRF() (src/fBQIRF.cpp)."""

from __future__ import annotations

import numpy as np

from . import _core
from ._utils import as_cube, as_matrix, as_scaling

__all__ = ["fBQIRF"]


def fBQIRF(wold, K, scaling=None) -> np.ndarray:
    """Blanchard-Quah structural IRFs: slice h = ``wold[:, :, h] @ K``.

    ``scaling = (k, size)`` (k 1-based, as in R): unit effect normalisation
    of every shock (Stock and Watson 2016, eq. 32). Column j is divided by
    its impact response on variable j, so shock j raises variable j by one
    unit on impact, and shock k is set to ``size`` (e.g. 0.25 for a 25 basis
    point rise in a rate measured in percent). Without it the shocks have
    unit standard deviation. Same as ``fBQIRF(wold, K, scaling)`` in R.
    """
    return _core.fBQIRF(as_cube(wold, "wold"), as_matrix(K, "K"), as_scaling(scaling))
