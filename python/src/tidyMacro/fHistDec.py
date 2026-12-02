"""fHistDec.py — Python twin of fHistDec() (src/fHistDec.cpp)."""

from __future__ import annotations

from . import _core
from ._utils import as_matrix, var_dict

__all__ = ["fHistDec"]


def fHistDec(y, fVAR: dict, K, series: int) -> dict:
    """Historical decomposition of variable ``series`` (1-based) into the
    contributions of the structural shocks identified by ``K``.
    Returns ``{"histdec", "ystar"}`` like R."""
    return _core.fHistDec(as_matrix(y, "y"), var_dict(fVAR), as_matrix(K, "K"), int(series))
