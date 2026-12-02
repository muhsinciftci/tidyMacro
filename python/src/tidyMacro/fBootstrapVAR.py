"""fBootstrapVAR.py — Python twin of fBootstrapVAR() (src/fBootstrapVAR.cpp)."""

from __future__ import annotations

from . import _core
from ._utils import as_matrix, resolve_seed, var_dict

__all__ = ["fBootstrapVAR"]


def fBootstrapVAR(y, fVAR_result: dict, bootscheme: str = "residual",
                  seed: int | None = None) -> dict:
    """One bootstrap pseudo-sample from a fitted VAR.

    ``bootscheme``: ``"residual"`` (iid resampling of residuals) or
    ``"wild"`` (Rademacher signs). Returns ``{"ynext", "rademacher"}`` like R.
    ``seed`` plays the role of ``set.seed()`` in R; the draws come from the
    package's own generator, so they differ from R's for the same number.
    """
    return _core.fBootstrapVAR(as_matrix(y, "y"), var_dict(fVAR_result),
                               bootscheme, resolve_seed(seed))
