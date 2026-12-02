"""fSpectralFEVD.py — Python twin of fSpectralFEVD() (src/fSpectralFEVD.cpp)."""

from __future__ import annotations

import numpy as np

from . import _core
from ._utils import as_cube, as_matrix, as_vector

__all__ = ["fSpectralFEVD"]


def fSpectralFEVD(D, irf_s, band, J: int, fourier: bool = True) -> np.ndarray:
    """Share of each variable's variance at periods ``band = (low, high)``
    explained by the shock with responses ``irf_s`` (N x H)."""
    return _core.fSpectralFEVD(as_cube(D, "D"), as_matrix(irf_s, "irf_s"),
                               as_vector(band, "band"), int(J), bool(fourier))
