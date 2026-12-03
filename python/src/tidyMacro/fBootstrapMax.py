"""fBootstrapMax.py — Python twin of fBootstrapMax() and
fBootstrapMaxCorrected() (src/fBootstrapMax.cpp)."""

from __future__ import annotations

from . import _core
from ._utils import (as_cumulate, as_matrix, as_scaling, resolve_seed,
                     svar_boot_list, var_dict)

__all__ = ["fBootstrapMax", "fBootstrapMaxCorrected"]


def _fBootstrapMax(y, var_result, nboot1, nboot, horizon, var_idx, conf, conf2,
                   cumulate, scaling, exog, n_threads, verbose, seed):
    Y = as_matrix(y, "y")
    ex = None if exog is None else as_matrix(exog, "exog")
    r = _core.fBootstrapMax_cpp(Y, var_dict(var_result), int(nboot1), int(nboot),
                                int(horizon), int(var_idx), float(conf), float(conf2),
                                as_cumulate(cumulate), as_scaling(scaling), ex,
                                int(n_threads), bool(verbose), resolve_seed(seed))
    return svar_boot_list(r, "bootmax", (Y.shape[1], int(horizon) + 1))


def fBootstrapMax(y, var_result: dict, nboot: int, horizon: int, var_idx: int,
                  conf: float = 90.0, conf2: float = 68.0, cumulate=None, scaling=None,
                  exog=None, n_threads: int = 0, verbose: bool = False,
                  seed: int | None = None) -> dict:
    """Residual bootstrap bands for the LR-max shock (see :func:`fMaxIRF`).

    Same arguments and result as ``fBootstrapMax()`` in R: ``bootmax``
    (N x (horizon+1) x nboot), ``upper``/``lower``, ``upper2``/``lower2``,
    ``boot_beta``, ``conf``. ``var_idx`` and ``cumulate`` are 1-based.
    ``scaling = (k, size)``: unit effect normalisation (Stock and Watson
    2016, 2018); every draw is divided by its own impact response of
    variable k and multiplied by ``size`` (draws with a zero impact response
    are dropped). Without it the shock has unit standard deviation.
    """
    return _fBootstrapMax(y, var_result, 0, nboot, horizon, var_idx, conf, conf2,
                          cumulate, scaling, exog, n_threads, verbose, seed)


def fBootstrapMaxCorrected(y, var_result: dict, nboot1: int, nboot2: int, horizon: int,
                           var_idx: int, conf: float = 90.0, conf2: float = 68.0,
                           cumulate=None, scaling=None, exog=None, n_threads: int = 0,
                           verbose: bool = False, seed: int | None = None) -> dict:
    """Kilian (1998) bias-corrected version of :func:`fBootstrapMax`
    (``nboot1`` draws for the bias, ``nboot2`` for the bands)."""
    if int(nboot1) <= 0:
        raise ValueError("'nboot1' must be positive.")
    return _fBootstrapMax(y, var_result, nboot1, nboot2, horizon, var_idx, conf, conf2,
                          cumulate, scaling, exog, n_threads, verbose, seed)
