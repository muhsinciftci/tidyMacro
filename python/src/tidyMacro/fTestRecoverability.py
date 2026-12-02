"""fTestRecoverability.py — Python twin of fTestRecoverability() (R/fTestRecoverability.R)."""

from __future__ import annotations

import numpy as np

from ._stats import pchisq_upper

__all__ = ["fTestRecoverability"]


def fTestRecoverability(fit, lags: int = 2) -> dict:
    """Ljung-Box test for serial correlation in the fitted values of the
    invertibility regression (``fTestInvertibility()["fit"]``). Returns
    ``statistic``, ``pval`` and ``lags`` like R's ``Box.test`` wrapper."""
    x = np.asarray(fit, dtype=float).ravel()
    lags = int(lags)
    x = x[~np.isnan(x)]
    n = x.size
    xc = x - x.mean()
    denom = np.dot(xc, xc)
    acf = np.array([np.dot(xc[k:], xc[: n - k]) / denom for k in range(1, lags + 1)])
    stat = n * (n + 2) * np.sum(acf ** 2 / (n - np.arange(1, lags + 1)))
    return {"statistic": float(stat), "pval": pchisq_upper(float(stat), lags),
            "lags": lags}
