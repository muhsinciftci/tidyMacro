"""fGenerateVARData.py — Python twin of fGenerateVARData() (src/fGenerateVARData.cpp)."""

from __future__ import annotations

import numpy as np

from . import _core
from ._utils import as_matrix

__all__ = ["fGenerateVARData"]


def fGenerateVARData(y, p: int, c: int, beta, residuals) -> np.ndarray:
    """Simulate a VAR forward from the first ``p`` rows of ``y`` with
    coefficients ``beta`` and the given residuals."""
    return _core.fGenerateVARData(as_matrix(y, "y"), int(p), int(c),
                                  as_matrix(beta, "beta"), as_matrix(residuals, "residuals"))
