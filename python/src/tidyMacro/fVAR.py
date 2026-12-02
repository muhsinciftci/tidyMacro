"""fVAR.py — Python twin of fVAR() (src/fVAR.cpp)."""

from __future__ import annotations

from . import _core
from ._utils import as_matrix

__all__ = ["fVAR"]


def fVAR(y, p: int, c: int = 1, exog=None) -> dict:
    """Vector Autoregression (VAR) Model Estimation by OLS.

    Same as ``fVAR(y, p, c, exog)`` in R and returns the same list (here a
    dict): ``beta`` ((N*p + c + M) x N; intercept row first, then lag 1 of
    all variables, lag 2, ..., then exogenous), ``residuals`` ((T-p) x N),
    ``sigma`` (N x N, df-corrected), ``p``, ``c``, ``n_exog``.
    ``y`` may be a numpy array or a pandas DataFrame (T x N).
    """
    ex = None if exog is None else as_matrix(exog, "exog")
    return _core.fVAR(as_matrix(y, "y"), int(p), int(c), ex)
