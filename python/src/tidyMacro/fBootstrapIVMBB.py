"""fBootstrapIVMBB.py — Python twin of fBootstrapIVMBB() (src/fBootstrapIVMBB.cpp)."""

from __future__ import annotations

from . import _core
from ._utils import as_index, as_matrix, resolve_seed, var_dict

__all__ = ["fBootstrapIVMBB"]


def fBootstrapIVMBB(y, var_result: dict, Z, nboot: int, blocksize: int, adjustZ,
                    adjustu, policyvar: int, horizon: int, conf: float = 90.0,
                    conf2: float = 68.0, exog=None, n_threads: int = 0,
                    verbose: bool = False, seed: int | None = None) -> dict:
    """Proxy-SVAR (external instrument) impulse responses with
    moving-block bootstrap bands.

    Same arguments and result as ``fBootstrapIVMBB()`` in R: ``point``
    (N x (horizon+1), unit effect on ``policyvar``), ``upper``/``lower``,
    ``upper2``/``lower2``, ``conf``. ``adjustZ``/``adjustu`` are the first
    and last rows (1-based) of ``Z`` and of the residuals that overlap.
    """
    ex = None if exog is None else as_matrix(exog, "exog")
    return _core.fBootstrapIVMBB(as_matrix(y, "y"), var_dict(var_result),
                                 as_matrix(Z, "Z"), int(nboot), int(blocksize),
                                 as_index(adjustZ), as_index(adjustu), int(policyvar),
                                 int(horizon), float(conf), float(conf2), ex,
                                 int(n_threads), bool(verbose), resolve_seed(seed))
