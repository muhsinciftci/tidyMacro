"""fGetShock.py — Python twin of fGetShock() (src/fGetShock.cpp)."""

from __future__ import annotations

import numpy as np

from . import _core
from ._utils import as_matrix, as_vector

__all__ = ["fGetShock"]


def fGetShock(residuals, sigma_full, s, shockSize: float = 1.0,
              normalize: str = "unit") -> np.ndarray:
    """Structural shock series from an impact vector ``s`` (Stock and
    Watson 2018). ``normalize = "unit"`` scales the shock to move the
    normalisation variable by ``shockSize``; ``"sd"`` gives unit variance."""
    return _core.fGetShock(as_matrix(residuals, "residuals"),
                           as_matrix(sigma_full, "sigma_full"), as_vector(s, "s"),
                           float(shockSize), normalize)
