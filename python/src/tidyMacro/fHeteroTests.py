"""fHeteroTests.py — Python twins of fTestHeteroCV() and fTestHeteroRank()
(R/fHeteroTests.R)."""

from __future__ import annotations

import numpy as np
import pandas as pd

from . import _core
from ._stats import pchisq_upper
from ._utils import as_matrix, var_dict
from .fHeteroCV import regime_codes

__all__ = ["fTestHeteroCV", "fTestHeteroRank"]


def fTestHeteroCV(var_result: dict, regime, kurtosis: str = "estimate") -> pd.DataFrame:
    """Tests for identification through heteroskedasticity with two regimes
    (Luetkepohl, Meitz, Netsunajev and Saikkonen 2021).

    One row per block of consecutive relative variances (largest first),
    H0: lambda_{s+1} = ... = lambda_{s+r}: ``hypothesis``, ``first``, ``size``,
    ``statistic``, ``df``, ``p_value``. ``df.attrs`` holds ``lambda``,
    ``kappa``, ``tau`` and ``n`` (R: attributes).
    """
    if kurtosis not in ("estimate", "gaussian"):
        raise ValueError("'kurtosis' should be one of \"estimate\", \"gaussian\".")
    res = _core.fTestHeteroCV_cpp(var_dict(var_result), regime_codes(regime),
                                  kurtosis == "estimate")
    first = np.asarray(res["first"], dtype=int)
    size = np.asarray(res["size"], dtype=int)
    hyp = [" = ".join(f"lambda{k}" for k in range(f, f + s)) for f, s in zip(first, size)]
    stat = np.asarray(res["stat"], dtype=float)
    df = np.asarray(res["df"], dtype=float)
    out = pd.DataFrame({
        "hypothesis": hyp,
        "first": first,
        "size": size,
        "statistic": stat,
        "df": df,
        "p_value": [pchisq_upper(q, d) for q, d in zip(stat, df)],
    })
    # plain floats: pandas compares attrs with == (an ndarray breaks printing/concat)
    out.attrs["lambda"] = [float(x) for x in res["lambda"]]
    out.attrs["kappa"] = {"regime0": res["kappa"][0], "regime1": res["kappa"][1]}
    out.attrs["tau"] = float(res["tau"])
    out.attrs["n"] = {"regime0": res["n"][0], "regime1": res["n"][1]}
    return out


def fTestHeteroRank(residuals, B, r: int, lags=1) -> pd.DataFrame:
    """Tests that the last K - r structural shocks of ``B`` are homoskedastic
    (Lanne-Saikkonen Q1/Q2, Luetkepohl-Milunovich LM; port of
    svar_sv_tests.m). One block of three rows per lag order."""
    u = as_matrix(residuals, "residuals")
    Bm = as_matrix(B, "B")
    r_arr = np.atleast_1d(r)
    if r_arr.size != 1 or not np.isfinite(float(r_arr[0])) or float(r_arr[0]) != round(float(r_arr[0])):
        raise ValueError("fTestHeteroRank: 'r' must be a single whole number.")
    lag_arr = np.atleast_1d(lags).astype(float)
    if lag_arr.size < 1 or np.any(~np.isfinite(lag_arr)) or np.any(lag_arr != np.round(lag_arr)):
        raise ValueError("fTestHeteroRank: 'lags' must be whole numbers.")
    rr = int(r_arr[0])
    rows = []
    for h in lag_arr.astype(int):
        s = _core.fTestHeteroRank_cpp(u, Bm, rr, int(h))
        for k in ("Q1", "Q2", "LM"):
            stat, df = float(s[k]), float(s["df_" + k])
            rows.append({"test": k, "r": rr, "lags": int(h), "statistic": stat,
                         "df": df, "p_value": pchisq_upper(stat, df)})
    return pd.DataFrame(rows)
