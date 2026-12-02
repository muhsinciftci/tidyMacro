"""fPolyConvolve.py — Python twin of fPolyConvolve() (src/fPolyConvolve.cpp)."""

from __future__ import annotations

import numpy as np

from . import _core
from ._utils import as_cube

__all__ = ["fPolyConvolve"]


def fPolyConvolve(A, B, nlags: int) -> np.ndarray:
    """First ``nlags`` coefficients of the product of two matrix lag
    polynomials (arrays with lags in the third dimension)."""
    return _core.fPolyConvolve(as_cube(A, "A"), as_cube(B, "B"), int(nlags))
