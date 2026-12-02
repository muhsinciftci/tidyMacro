"""fMBBVAR.py — Python twin of fMBBVAR() (src/fMBBVAR.cpp)."""

from __future__ import annotations

from . import _core
from ._utils import as_matrix, resolve_seed

__all__ = ["fMBBVAR"]


def fMBBVAR(eps, lags: int, BlockSize: int, M=None, seed: int | None = None) -> dict:
    """One moving-block bootstrap draw of the residuals (and instruments
    ``M``), centred as in Jentsch and Lunsford (2019). ``BlockSize = 0``
    picks ``round(5.03 * T^(1/4))``. Returns ``{"eps_boot", "M_boot"}``."""
    Mm = None if M is None else as_matrix(M, "M")
    return _core.fMBBVAR(as_matrix(eps, "eps"), int(lags), int(BlockSize), Mm,
                         resolve_seed(seed))
