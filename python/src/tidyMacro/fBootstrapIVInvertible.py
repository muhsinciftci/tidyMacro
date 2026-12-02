"""fBootstrapIVInvertible.py — Python twin of fBootstrapIVInvertible() (src/fBootstrapIVInvertible.cpp)."""

from __future__ import annotations

import numpy as np

from . import _core
from ._utils import as_cumulate, as_matrix, resolve_seed, var_dict

__all__ = ["fBootstrapIVInvertible"]


def fBootstrapIVInvertible(y, instr, var_result: dict, nboot: int, p: int, c: int,
                           hor: int, cumu=None, conf: float = 90.0,
                           conf2: float = 68.0, n_threads: int = 0,
                           unit: bool = False, size: float = 1.0, unit_var: int = 1,
                           store_draws: bool = False,
                           seed: int | None = None) -> dict:
    """Wild (Rademacher) bootstrap bands for the IV impulse response that is
    robust to non-invertibility (one-standard-deviation shock, or a unit
    effect on ``unit_var`` when ``unit=True``).

    Same arguments and result as R: ``upper``, ``lower``, ``upper2``,
    ``lower2``, ``median`` (N x (hor+1)) and, with ``store_draws``,
    ``draws`` (N x (hor+1) x kept draws). ``instr`` has one value per row of
    ``y``; ``cumu`` lists 1-based variables to cumulate.
    """
    return _core.fBootstrapIVInvertible(
        as_matrix(y, "y"), np.ascontiguousarray(np.asarray(instr, dtype=float).ravel()),
        var_dict(var_result), int(nboot), int(p), int(c), int(hor),
        as_cumulate(cumu), float(conf), float(conf2), int(n_threads), bool(unit),
        float(size), int(unit_var), bool(store_draws), resolve_seed(seed))
