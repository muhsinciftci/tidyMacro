"""fHeteroIRF.py — Python twins of fHeteroIRF() and fBootstrapHetero()
(src/fHeteroIRF.cpp)."""

from __future__ import annotations

import numpy as np

from . import _core
from ._utils import as_index, as_matrix, resolve_seed, var_dict

__all__ = ["fHeteroIRF", "fBootstrapHetero"]


def _indicator(x) -> list[int]:
    """0/1 treatment or control indicator (bool or numeric) -> list of int."""
    return [int(v) for v in np.asarray(x).ravel()]


def _control(Zc, indsR2):
    return (None if Zc is None else as_matrix(Zc, "Zc"),
            None if indsR2 is None else _indicator(indsR2))


def fHeteroIRF(var_result: dict, Z, adjustu, indsR1, hor: int, nvar: int,
               scale: float = 10.0, Zc=None, indsR2=None) -> dict:
    """Identification through heteroskedasticity with a high-frequency proxy
    in treatment months (``indsR1``) and, optionally, control months
    (``Zc``, ``indsR2``), as in Kaenzig (2021).

    ``Z``, ``indsR1``, ``Zc`` and ``indsR2`` are aligned to rows
    ``adjustu = (start, end)`` (1-based) of the residuals. Same result as R:
    ``IRF`` (N x (hor+1)) and ``b1``.
    """
    Zcm, r2 = _control(Zc, indsR2)
    return _core.fHeteroIRF(var_dict(var_result), as_matrix(Z, "Z"), as_index(adjustu),
                            _indicator(indsR1), int(hor), int(nvar), float(scale), Zcm, r2)


def fBootstrapHetero(y, var_result: dict, Z, indsR1, adjustu, nboot: int = 1000,
                     blocksize: int = 0, hor: int = 48, nvar: int = 1,
                     scale: float = 10.0, conf: float = 90.0, conf2: float = 68.0,
                     n_threads: int = 0, verbose: bool = False, Zc=None, indsR2=None,
                     seed: int | None = None) -> dict:
    """Moving-block bootstrap bands for :func:`fHeteroIRF`. Returns
    ``upper``/``lower``, ``upper2``/``lower2``, ``point`` and ``conf``, as in R."""
    Zcm, r2 = _control(Zc, indsR2)
    return _core.fBootstrapHetero(as_matrix(y, "y"), var_dict(var_result), as_matrix(Z, "Z"),
                                  _indicator(indsR1), as_index(adjustu), int(nboot),
                                  int(blocksize), int(hor), int(nvar), float(scale),
                                  float(conf), float(conf2), int(n_threads), bool(verbose),
                                  Zcm, r2, resolve_seed(seed))
