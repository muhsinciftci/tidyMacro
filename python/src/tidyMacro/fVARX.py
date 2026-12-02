"""fVARX.py — Python twin of fVARX() (src/fVARX.cpp)."""

from __future__ import annotations

from . import _core
from ._utils import as_matrix

__all__ = ["fVARX"]


def fVARX(y, ex, p: int, c: int) -> dict:
    """VAR(p) with exogenous variables ``ex`` (current value and p lags).
    Returns ``{"beta", "residuals"}`` like R."""
    return _core.fVARX(as_matrix(y, "y"), as_matrix(ex, "ex"), int(p), int(c))
