"""fBootstrapChol.py — Python twin of fBootstrapChol() and
fBootstrapCholCorrected() (src/fBootstrapChol.cpp)."""

from __future__ import annotations

from . import _core
from ._utils import as_matrix, resolve_seed, svar_boot_list, var_dict

__all__ = ["fBootstrapChol", "fBootstrapCholCorrected"]


def _chol_boot_list(r: dict, N: int, horizon: int) -> dict:
    """chol_boot_list() in R: fSVARBootList_cpp(r, "bootchol", {N, N, H+1})."""
    return svar_boot_list(r, "bootchol", (N, N, horizon + 1))


def fBootstrapChol(y, var_result: dict, nboot: int, horizon: int,
                   conf: float = 90.0, conf2: float = 68.0,
                   bootscheme: str = "residual", exog=None, n_threads: int = 0,
                   verbose: bool = False, seed: int | None = None) -> dict:
    """Bootstrap bands for Cholesky (recursive) impulse responses.

    Same arguments and result as ``fBootstrapChol()`` in R: ``bootchol``
    (N x N x (horizon+1) x nboot draws), ``upper``/``lower`` (``conf`` band),
    ``upper2``/``lower2`` (``conf2`` band), ``boot_beta``, ``conf``.
    ``seed`` plays the role of ``set.seed()``; results do not depend on
    ``n_threads``.
    """
    Y = as_matrix(y, "y")
    ex = None if exog is None else as_matrix(exog, "exog")
    r = _core.fBootstrapChol_cpp(Y, var_dict(var_result), int(nboot), int(horizon),
                                 float(conf), float(conf2), bootscheme, ex,
                                 int(n_threads), bool(verbose), resolve_seed(seed))
    return _chol_boot_list(r, Y.shape[1], int(horizon))


def fBootstrapCholCorrected(y, var_result: dict, nboot1: int, nboot2: int,
                            horizon: int, conf: float = 90.0, conf2: float = 68.0,
                            bootscheme: str = "residual", exog=None,
                            n_threads: int = 0, verbose: bool = False,
                            seed: int | None = None) -> dict:
    """Kilian (1998) bias-corrected Cholesky bootstrap: ``nboot1`` draws to
    estimate the bias, ``nboot2`` draws for the bands. Same as
    ``fBootstrapCholCorrected()`` in R."""
    if int(nboot1) <= 0:
        raise ValueError("'nboot1' must be positive.")
    Y = as_matrix(y, "y")
    ex = None if exog is None else as_matrix(exog, "exog")
    r = _core.fBootstrapChol_cpp(Y, var_dict(var_result), int(nboot2), int(horizon),
                                 float(conf), float(conf2), bootscheme, ex,
                                 int(n_threads), bool(verbose), resolve_seed(seed),
                                 nboot1=int(nboot1))
    return _chol_boot_list(r, Y.shape[1], int(horizon))
