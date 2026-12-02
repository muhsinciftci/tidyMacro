"""fMSW.py — Python twin of fMSW() (src/fMSW.cpp)."""

from __future__ import annotations

from . import _core
from ._utils import as_index, as_matrix, var_dict

__all__ = ["fMSW"]


def fMSW(var_result: dict, Z, finaldata, adjustu, hor: int = 48, nvar: int = 1,
         scale: float = 1.0, confidence: float = 0.9, NWlags: int = 0) -> dict:
    """Montiel Olea, Stock and Watson (2021) weak-IV robust inference for a
    proxy SVAR: plug-in IRF with delta-method and Anderson-Rubin bands.
    Returns ``IRF``, ``IRFstderr``, ``Dmlbound``, ``Dmubound``,
    ``MSWlbound``, ``MSWubound``, ``Waldstat``, ``Fstat`` like R."""
    return _core.fMSW(var_dict(var_result), as_matrix(Z, "Z"),
                      as_matrix(finaldata, "finaldata"), as_index(adjustu), int(hor),
                      int(nvar), float(scale), float(confidence), int(NWlags))
