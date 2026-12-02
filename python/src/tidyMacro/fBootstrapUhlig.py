"""fBootstrapUhlig.py — Python twin of fBootstrapUhlig() and
fBootstrapUhligCorrected() (src/fBootstrapUhlig.cpp)."""

from __future__ import annotations

from . import _core
from ._utils import as_cumulate, as_matrix, resolve_seed, svar_boot_list, var_dict

__all__ = ["fBootstrapUhlig", "fBootstrapUhligCorrected"]


def _fBootstrapUhlig(y, var_result, nboot1, nboot, horizon, idx, conf, conf2,
                     cumulate, exog, n_threads, verbose, seed):
    Y = as_matrix(y, "y")
    ex = None if exog is None else as_matrix(exog, "exog")
    r = _core.fBootstrapUhlig_cpp(Y, var_dict(var_result), int(nboot1), int(nboot),
                                  int(horizon), int(idx), float(conf), float(conf2),
                                  as_cumulate(cumulate), ex, int(n_threads),
                                  bool(verbose), resolve_seed(seed))
    return svar_boot_list(r, "bootuhlig", (Y.shape[1], int(horizon) + 1))


def fBootstrapUhlig(y, var_result: dict, nboot: int, horizon: int, idx: int,
                    conf: float = 90.0, conf2: float = 68.0, cumulate=None, exog=None,
                    n_threads: int = 0, verbose: bool = False,
                    seed: int | None = None) -> dict:
    """Residual bootstrap bands for the Uhlig max-share shock (see
    :func:`fUhligIRF`). Same arguments and result as ``fBootstrapUhlig()``
    in R: ``bootuhlig`` (N x (horizon+1) x nboot), ``upper``/``lower``,
    ``upper2``/``lower2``, ``boot_beta``, ``conf``. ``idx``, ``cumulate``
    are 1-based."""
    return _fBootstrapUhlig(y, var_result, 0, nboot, horizon, idx, conf, conf2,
                            cumulate, exog, n_threads, verbose, seed)


def fBootstrapUhligCorrected(y, var_result: dict, nboot1: int, nboot2: int,
                             horizon: int, idx: int, conf: float = 90.0,
                             conf2: float = 68.0, cumulate=None, exog=None,
                             n_threads: int = 0, verbose: bool = False,
                             seed: int | None = None) -> dict:
    """Kilian (1998) bias-corrected version of :func:`fBootstrapUhlig`."""
    if int(nboot1) <= 0:
        raise ValueError("'nboot1' must be positive.")
    return _fBootstrapUhlig(y, var_result, nboot1, nboot2, horizon, idx, conf, conf2,
                            cumulate, exog, n_threads, verbose, seed)
