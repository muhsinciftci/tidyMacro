"""fFEVDIV.py — Python twin of fFEVDIV() (src/fFEVDIV.cpp)."""

from __future__ import annotations

from . import _core
from ._utils import as_cube, as_matrix, as_vector

__all__ = ["fFEVDIV"]


def fFEVDIV(s, S, wold, N: int, hor: int, sigma, u, T1: int, p: int) -> dict:
    """Forecast error variance decomposition of an IV-identified shock with
    impact vector ``s``. Returns ``scaler``, ``ivirf_scaled``,
    ``oil_news_unit_var``, ``check_uv``, ``denom``, ``fFEVDIV`` like R."""
    return _core.fFEVDIV(as_vector(s, "s"), as_matrix(S, "S"), as_cube(wold, "wold"),
                         int(N), int(hor), as_matrix(sigma, "sigma"), as_matrix(u, "u"),
                         int(T1), int(p))
