"""fCholeskyIRF.py — Python twin of fCholeskyIRF() (src/fCholeskyIRF.cpp)."""

from __future__ import annotations

import numpy as np

from . import _core
from ._utils import as_cube, as_matrix

__all__ = ["fCholeskyIRF"]


def fCholeskyIRF(wold, S) -> np.ndarray:
    """Structural IRFs: slice h = ``wold[:, :, h] @ S``.

    ``S`` is the lower-triangular factor of ``sigma``, e.g.
    ``np.linalg.cholesky(var["sigma"])`` (R: ``t(chol(VAR$sigma))``).
    Same as ``fCholeskyIRF(wold, S)`` in R.
    """
    return _core.fCholeskyIRF(as_cube(wold, "wold"), as_matrix(S, "S"))
