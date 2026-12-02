"""fHDIV.py — Python twin of fHDIV() and fBootstrapHDIV() (src/fHDIV.cpp)."""

from __future__ import annotations

from . import _core
from ._utils import as_index, as_matrix, as_vector, resolve_seed, var_dict

__all__ = ["fHDIV", "fBootstrapHDIV"]


def fHDIV(residuals, sigma, s, beta, c: int, p: int) -> dict:
    """Historical contribution of an IV-identified shock (impact vector
    ``s``) to every variable. Returns ``{"HDshock"}`` (T_eff x N)."""
    return _core.fHDIV(as_matrix(residuals, "residuals"), as_matrix(sigma, "sigma"),
                       as_vector(s, "s"), as_matrix(beta, "beta"), int(c), int(p))


def fBootstrapHDIV(y, var_result: dict, Z, s, nboot: int, blocksize: int, adjustZ,
                   adjustu, policyvar: int = 1, conf: float = 90.0, n_threads: int = 0,
                   verbose: bool = False, seed: int | None = None) -> dict:
    """Moving-block bootstrap bands for :func:`fHDIV`. Returns
    ``{"HDshock", "upper", "lower"}`` like R."""
    return _core.fBootstrapHDIV(as_matrix(y, "y"), var_dict(var_result),
                                as_matrix(Z, "Z"), as_vector(s, "s"), int(nboot),
                                int(blocksize), as_index(adjustZ), as_index(adjustu),
                                int(policyvar), float(conf), int(n_threads),
                                bool(verbose), resolve_seed(seed))
