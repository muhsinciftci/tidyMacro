"""fBootstrapBQ.py — Python twin of fBootstrapBQ() (src/fBootstrapBQ.cpp)."""

from __future__ import annotations

from . import _core
from ._utils import (as_cumulate, as_matrix, as_scaling, resolve_seed,
                     svar_boot_list, var_dict)

__all__ = ["fBootstrapBQ"]


def fBootstrapBQ(y, var_result: dict, nboot: int, horizon: int, conf: float = 90.0,
                 conf2: float = 68.0, bootscheme: str = "residual", cumulate=None,
                 scaling=None, exog=None, n_threads: int = 0, verbose: bool = False,
                 seed: int | None = None) -> dict:
    """Bootstrap bands for Blanchard-Quah impulse responses.

    Same arguments and result as ``fBootstrapBQ()`` in R: ``bootbq``
    (N x N x (horizon+1) x nboot), ``upper``/``lower``, ``upper2``/``lower2``,
    ``boot_beta``, ``conf``. ``cumulate``: variables (1-based) whose
    responses are cumulated; ``scaling = (k, size)``: unit effect
    normalisation as in :func:`fBQIRF`, applied to every draw with its own
    impact responses (draws with a zero impact response are dropped).
    ``seed`` plays the role of ``set.seed()``.
    """
    Y = as_matrix(y, "y")
    ex = None if exog is None else as_matrix(exog, "exog")
    r = _core.fBootstrapBQ_cpp(Y, var_dict(var_result), int(nboot), int(horizon),
                               float(conf), float(conf2), bootscheme,
                               as_cumulate(cumulate), as_scaling(scaling), ex,
                               int(n_threads), bool(verbose), resolve_seed(seed))
    N = Y.shape[1]
    return svar_boot_list(r, "bootbq", (N, N, int(horizon) + 1))
