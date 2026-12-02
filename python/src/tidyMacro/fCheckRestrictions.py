"""fCheckRestrictions.py — Python twin of fCheckRestrictions() (src/fCheckRestrictions.cpp)."""

from __future__ import annotations

import numpy as np

from . import _core
from ._utils import as_cube

__all__ = ["fCheckRestrictions"]


def fCheckRestrictions(irf, shock: int, restr, hor_vec) -> int:
    """Sign check for one shock of an N x N x H IRF cube: 1 if every
    restriction holds at every horizon in ``hor_vec`` (1-based), 0 if every
    one fails (flipping the column fixes them), -1 otherwise."""
    return _core.fCheckRestrictions(as_cube(irf, "irf"), int(shock),
                                    np.ascontiguousarray(np.ravel(restr), dtype=float),
                                    [int(h) for h in np.atleast_1d(hor_vec)])
