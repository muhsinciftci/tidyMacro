"""fTestInvertibility.py — Python twin of fTestInvertibility() (R/fTestInvertibility.R)."""

from __future__ import annotations

import numpy as np

from ._stats import pf_upper
from ._utils import as_matrix
from .fOLS import fOLS

__all__ = ["fTestInvertibility"]


def fTestInvertibility(z, eps, r: int) -> dict:
    """Granger-causality test of invertibility (Forni, Gambetti and Sala):
    regress the instrument on current and ``r`` future VAR residuals and
    F-test the future ones.

    ``z`` has one value per residual row. Returns ``F_stat``, ``pval``,
    ``instr_relev``, ``delta`` (``1 + N*(r+1)`` coefficients), ``fit`` and
    ``vt`` like R; ``delta`` and ``vt`` feed ``fBootstrapIVRecover``.
    """
    eps = as_matrix(eps, "eps")
    z = np.asarray(z, dtype=float).ravel()
    r = int(r)
    N = eps.shape[1]
    T_eps = eps.shape[0]

    z_f = z[: len(z) - r]
    n_f = T_eps - r
    eps_cur_fut = np.hstack([eps[j:j + n_f, :] for j in range(r + 1)])
    X_ftest = np.hstack([np.ones((n_f, 1)), eps_cur_fut])

    n = X_ftest.shape[0]
    N1 = X_ftest.shape[1] - 1
    r2_u = float(np.asarray(fOLS(z_f[:, None], X_ftest[:, 1:], c=1)["r2"]).ravel()[0])

    keep = list(range(1, N + 1))           # current residuals only
    r2_r = float(np.asarray(fOLS(z_f[:, None], X_ftest[:, keep], c=1)["r2"]).ravel()[0])
    N2 = len(keep)

    F_stat = ((r2_u - r2_r) / (N1 - N2)) / ((1 - r2_u) / (n - N1 - 1))
    pval = pf_upper(F_stat, N1 - N2, n - N1 - 1)

    delta = np.linalg.solve(X_ftest.T @ X_ftest, X_ftest.T @ z_f)
    fit = X_ftest @ delta
    vt = z_f - fit

    return {
        "F_stat": F_stat,
        "pval": pval,
        "instr_relev": float(np.corrcoef(fit, z_f)[0, 1]),
        "delta": delta,
        "fit": fit,
        "vt": vt,
    }
