"""fBootstrapIVRecover.py — Python twin of fBootstrapIVRecover() (src/fBootstrapIVRecover.cpp)."""

from __future__ import annotations

import numpy as np

from . import _core
from ._utils import as_cumulate, as_matrix, resolve_seed, var_dict

__all__ = ["fBootstrapIVRecover"]


def _vec(x):
    return np.ascontiguousarray(np.asarray(x, dtype=float).ravel())


def fBootstrapIVRecover(y, instr, var_result: dict, noise, delta, nboot: int,
                        p: int, c: int, r: int, hor: int, cumu=None,
                        conf: float = 90.0, conf2: float = 68.0, n_threads: int = 0,
                        unit: bool = False, size: float = 1.0, unit_var: int = 1,
                        store_draws: bool = False, seed: int | None = None) -> dict:
    """Bootstrap bands for the IV impulse response when the shock is
    recoverable but not invertible. The instrument is regenerated from
    ``z(t) = delta(F) e(t) + v(t)`` with ``delta`` and ``noise`` (``vt``)
    from ``fTestInvertibility(z, eps, r)``.

    Same arguments and result as R (``upper``, ``lower``, ``upper2``,
    ``lower2``, ``median``, optional ``draws``).
    """
    return _core.fBootstrapIVRecover(
        as_matrix(y, "y"), _vec(instr), var_dict(var_result), _vec(noise), _vec(delta),
        int(nboot), int(p), int(c), int(r), int(hor), as_cumulate(cumu), float(conf),
        float(conf2), int(n_threads), bool(unit), float(size), int(unit_var),
        bool(store_draws), resolve_seed(seed))
