"""fFEVDChol.py — Python twin of fFEVDChol() (src/fFEVDChol.cpp)."""

from __future__ import annotations

from . import _core
from ._utils import as_cube

__all__ = ["fFEVDChol"]


def fFEVDChol(chol_irf, shock: int = 0) -> dict:
    """Forecast error variance decomposition for Cholesky-identified VARs.

    Returns ``{"fevd": ...}`` like R: with ``shock = 0`` an N x N x H array,
    ``fevd[i, j, h]`` = share of variable i's h-step forecast error variance
    explained by shock j; with ``shock = j`` (1-based, as in R) the N x H
    matrix of that shock. Same as ``fFEVDChol(chol_irf, shock)`` in R.
    """
    return _core.fFEVDChol(as_cube(chol_irf, "chol_irf"), int(shock))
