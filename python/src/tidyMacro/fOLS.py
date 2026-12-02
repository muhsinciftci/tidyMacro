"""fOLS.py — Python twin of fOLS() (src/fOLS.cpp)."""

from __future__ import annotations

from . import _core
from ._utils import as_matrix

__all__ = ["fOLS"]


def fOLS(y, X, c: int = 1, lag: int = 0) -> dict:
    """OLS with robust F-test. ``lag = 0``: White; ``lag > 0``: Newey-West
    with that many lags. Returns ``beta``, ``fitted``, ``err``, ``r2``,
    ``r2adj``, ``F``, ``Frobust``, ``fitted_partial`` like R."""
    return _core.fOLS(as_matrix(y, "y"), as_matrix(X, "X"), int(c), int(lag))
