"""fLagMakerMatrix.py — Python twin of fLagMakerMatrix() (src/fLagMakerMatrix.cpp)."""

from __future__ import annotations

import numpy as np

from . import _core
from ._utils import as_matrix

__all__ = ["fLagMakerMatrix"]


def fLagMakerMatrix(y, p: int) -> np.ndarray:
    """Create Lagged Matrix.

    (T-p) x (N*p) matrix: all N variables at lag 1, then lag 2, etc.
    Same as ``fLagMakerMatrix(y, p)`` in R.
    """
    return _core.fLagMakerMatrix(as_matrix(y, "y"), int(p))
