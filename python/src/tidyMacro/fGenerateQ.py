"""fGenerateQ.py — Python twin of fGenerateQ() (src/fGenerateQ.cpp)."""

from __future__ import annotations

from . import _core
from ._utils import resolve_seed

__all__ = ["fGenerateQ"]


def fGenerateQ(N: int, seed: int | None = None):
    """N x N Haar-distributed orthonormal matrix (QR of a Gaussian matrix
    with a positive diagonal in R; Rubio-Ramirez, Waggoner and Zha 2010)."""
    return _core.fGenerateQ(int(N), resolve_seed(seed))
