"""fCompanionMatrix.py — Python twin of fCompanionMatrix() (src/fCompanionMatrix.cpp)."""

from __future__ import annotations

from . import _core
from ._utils import as_matrix

__all__ = ["fCompanionMatrix"]


def fCompanionMatrix(beta, c: int, p: int) -> dict:
    """Companion matrix of a VAR(p).

    Returns ``{"comp": (N*p) x (N*p) array, "N": N}`` like R.
    Exogenous coefficient rows of ``beta`` are ignored.
    """
    return _core.fCompanionMatrix(as_matrix(beta, "beta"), int(c), int(p))
