"""fHeteroCV.py — Python twins of fHeteroCV() and fBootstrapHeteroCV()
(src/fHeteroCV.cpp)."""

from __future__ import annotations

import numpy as np

from . import _core
from ._utils import as_matrix, resolve_seed, var_dict

__all__ = ["fHeteroCV", "fBootstrapHeteroCV", "regime_codes"]


def regime_codes(regime) -> list[int]:
    """0 / 1 / missing (NaN or None) per residual row -> 0 / 1 / -1.
    Booleans are accepted (True = second regime), as in R."""
    a = np.asarray(regime, dtype=object).ravel()
    out = []
    for v in a:
        if v is None or (isinstance(v, float) and np.isnan(v)):
            out.append(-1)
            continue
        f = float(v)
        if np.isnan(f):
            out.append(-1)
        elif f != round(f):
            out.append(2)   # rejected by the core with R's message
        else:
            out.append(int(f))
    return out


def fHeteroCV(var_result: dict, regime, hor: int = 48, nvar: int = 1,
              scale: float = 1.0, method: str = "LL", shock: int = 1) -> dict:
    """Identification through heteroskedasticity with regime dates (no instrument).

    ``regime`` has one entry per residual row: 0 = base regime
    (Sigma0 = B B'), 1 = high-variance regime (Sigma1 = B diag(lambda) B'),
    NaN/None = not used. Same result as R: ``IRF``, ``b1``, ``B``, ``lambda``
    (largest first), ``Sigma0``, ``Sigma1``, ``n``, ``method``.
    """
    return _core.fHeteroCV(var_dict(var_result), regime_codes(regime), int(hor), int(nvar),
                           float(scale), str(method), int(shock))


def fBootstrapHeteroCV(y, var_result: dict, regime, nboot: int = 1000, hor: int = 48,
                       nvar: int = 1, scale: float = 1.0, method: str = "LL",
                       shock: int = 1, conf: float = 90.0, conf2: float = 68.0,
                       n_threads: int = 0, verbose: bool = False,
                       seed: int | None = None) -> dict:
    """Bands for :func:`fHeteroCV`: residuals resampled within each regime,
    dates fixed. Returns ``upper``/``lower``, ``upper2``/``lower2``, ``point``,
    ``lambda`` (N x nboot) and ``conf``, as in R."""
    return _core.fBootstrapHeteroCV(as_matrix(y, "y"), var_dict(var_result),
                                    regime_codes(regime), int(nboot), int(hor), int(nvar),
                                    float(scale), str(method), int(shock), float(conf),
                                    float(conf2), int(n_threads), bool(verbose),
                                    resolve_seed(seed))
