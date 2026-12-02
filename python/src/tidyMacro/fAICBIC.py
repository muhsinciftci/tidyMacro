"""fAICBIC.py — Python twin of fAICBIC() (src/fAICBIC.cpp)."""

from __future__ import annotations

from . import _core
from ._utils import as_matrix

__all__ = ["fAICBIC"]


def fAICBIC(y, pmax: int, c: int, exog=None) -> dict:
    """Lag order chosen by AIC, BIC and Hannan-Quinn among ``1..pmax``.
    Returns ``{"aic", "bic", "hq"}`` like R."""
    ex = None if exog is None else as_matrix(exog, "exog")
    return _core.fAICBIC(as_matrix(y, "y"), int(pmax), int(c), ex)
