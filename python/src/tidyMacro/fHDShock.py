"""fHDShock.py — Python twin of fHDShock() (R/fHDShock.R, src/fHDShock.cpp)."""

from __future__ import annotations

import numpy as np

from . import _core
from ._utils import as_matrix
from .fSignRestr import fSignRestrResult

__all__ = ["fHDShock"]


def fHDShock(x=None, B=None, y=None, beta=None, p=None, c=None, exog=None) -> dict:
    """Historical decomposition of ``y`` into the contributions of each
    structural shock (``shock``: T x N x N [time, variable, shock]), the
    initial condition, the constant, exogenous regressors and their sum
    (``endo``). ``x`` is an :func:`fSignRestr` fit (then ``y`` is still
    required; defaults ``B = Bfp`` and the matching posterior ``beta``) or
    the data matrix ``y``."""
    if isinstance(x, fSignRestrResult):
        if B is None:
            B = x["Bfp"]
        if beta is None:
            beta = (x["beta_all"][:, :, x["fp_index"] - 1]
                    if x.get("beta_all") is not None and x.get("fp_index") is not None
                    else x["var"]["beta"])
        if p is None:
            p = x["p"]
        if c is None:
            c = x["c"]
        if y is None:
            y = x["var"].get("y")
        if y is None:
            raise ValueError("`y` must be supplied: the fitted object does not carry the data.")
    else:
        y = x
    y = as_matrix(y, "y")
    if B is None or beta is None or p is None or c is None:
        raise ValueError("`B`, `beta`, `p` and `c` are all required.")
    B = as_matrix(B, "B")
    if B.shape[0] != B.shape[1] or B.shape[0] != y.shape[1]:
        raise ValueError("`B` must be square with one row per variable.")
    ex = None if exog is None else as_matrix(exog, "exog")
    return _core.fHDShock_cpp(y, as_matrix(beta, "beta"), B, int(p), int(c), ex)
