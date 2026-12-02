"""fLPDID.py — LP-DiD (Dube, Girardi, Jordà and Taylor) with fixest-like
syntax. Python twin of R/fLPDID.R; engine ``_core.fLPDID_cpp``.

    fLPDID("y ~ treat + controls", data, panel_id=["id", "year"],
           treat="treat", post=9, pre=9)

* LHS: the outcome; an expression such as ``log(y)`` is evaluated
  (pandas ``DataFrame.eval``).
* RHS: the treatment LEVEL column (0/1) plus any controls.
* Time fixed effects are always absorbed; unit effects are removed by the
  long difference. An optional ``| year`` part is accepted but redundant.
* ``l(x, k)``, ``f(x, k)``: panel lags / leads; ``d(x)``: first difference
  (column ``x_d1``); ``l(d(x), 1:4)``: lags of the difference.

The result is a pandas DataFrame (event_time, estimate, se, conf_low,
conf_high, nobs, nclust, ndrop) with the specification in
``attrs["lpdid_spec"]``.
"""

from __future__ import annotations

import re
import warnings
from typing import Any, Mapping

import numpy as np
import pandas as pd

from . import _core
from ._stats import qt
from ._utils import as_frame
from .fLP import _fLP_caller_env, _fLP_expand_lag_terms, _fLP_expand_macro, _fLP_expand_macro_lag
from .fLPPanel import (_fLPPanel_codes, _fLPPanel_design, _fLPPanel_numeric, _fLPPanel_shift,
                       _fLPPanel_terms, _fLPPanel_time_numeric)

__all__ = ["fLPDID", "is_fLPDID"]

_IDENT = r"[A-Za-z_.][A-Za-z0-9_.]*"
_DIFF = re.compile(rf"d\(({_IDENT})\)")


def is_fLPDID(x) -> bool:
    """True for a result of :func:`fLPDID` (R: inherits(x, "fLPDID"))."""
    return isinstance(x, pd.DataFrame) and "lpdid_spec" in x.attrs


def _fLPDID_expand_diff_terms(s: str, data: pd.DataFrame, shift):
    """d(x) -> column x_d1 = x - l(x, 1); runs before the l()/f() expansion."""
    data = data.copy()
    while True:
        m = _DIFF.search(s)
        if m is None:
            return s, data
        var = m.group(1)
        if var not in data.columns:
            raise ValueError(f"fLPDID: variable '{var}' used in difference term "
                             f"'{m.group(0)}' not found in data.")
        col = f"{var}_d1"
        if col not in data.columns:
            x = data[var].to_numpy(dtype=float)
            data[col] = x - shift(x, 1, "l")
        s = s[: m.start()] + col + s[m.end():]


def _int_like(v) -> bool:
    return (isinstance(v, (int, float, np.integer, np.floating)) and not isinstance(v, bool)
            and np.isfinite(v) and float(v) == np.floor(float(v)))


def fLPDID(formula: str, data: pd.DataFrame, panel_id=None, treat: str | None = None,
           post: int = 10, pre: int = 5, cluster: str | None = None,
           nonabsorbing: bool = False, L: int | None = None, ccc: int = 1,
           pmd: bool = False, reweight: bool = False, conf: float = 90,
           n_threads: int = -1, macros: Mapping[str, Any] | None = None) -> pd.DataFrame:
    """LP-DiD event study. Same arguments and defaults as ``fLPDID()`` in R;
    ``cluster`` is a column name (default: the unit id)."""
    env = _fLP_caller_env()
    if macros:
        env.update(macros)

    if treat is None:
        raise ValueError("fLPDID: 'treat' is required (the RHS term of the treatment level).")
    if panel_id is None:
        raise ValueError("fLPDID: 'panel_id' is required (c(id_col, time_col)).")
    if isinstance(panel_id, str) or len(panel_id) != 2 or \
            not all(isinstance(v, str) for v in panel_id):
        raise ValueError("fLPDID: 'panel_id' must be a length-2 character vector.")
    id_var, time_var = panel_id
    if not isinstance(treat, str):
        raise ValueError("fLPDID: 'treat' must be a single character string.")
    data = as_frame(data, "fLPDID")
    for v in (id_var, time_var):
        if v not in data.columns:
            raise ValueError(f"fLPDID: column '{v}' not found in data.")
    n_na = int(data[id_var].isna().sum())
    if n_na:
        raise ValueError(f"fLPDID: {n_na} missing value(s) in unit id '{id_var}'; "
                         "remove those rows before calling fLPDID.")
    for nm, v in (("nonabsorbing", nonabsorbing), ("pmd", pmd), ("reweight", reweight)):
        if not isinstance(v, (bool, np.bool_)):
            raise ValueError(f"fLPDID: '{nm}' must be a single TRUE/FALSE value.")
    if not _int_like(pre) or pre < 0:
        raise ValueError("fLPDID: 'pre' must be a non-negative integer.")
    if not _int_like(post) or post < 0:
        raise ValueError("fLPDID: 'post' must be a non-negative integer.")
    if not _int_like(ccc) or int(ccc) not in (0, 1, 2):
        raise ValueError("fLPDID: 'ccc' must be one of 0, 1, or 2.")
    if L is not None and (not _int_like(L) or L < 0):
        raise ValueError("fLPDID: 'L' must be a non-negative integer or NULL.")
    if not _int_like(n_threads):
        raise ValueError("fLPDID: 'n_threads' must be an integer (<=0 = all cores minus one).")
    if nonabsorbing and ccc > 0 and L is None:
        raise ValueError("fLPDID: `nonabsorbing = TRUE` requires the stabilization window `L`.")
    if not pmd and pre < 2:
        raise ValueError("fLPDID: `pre` must be >= 2 (event_time -1 is the normalization).")
    if (not isinstance(conf, (int, float, np.integer, np.floating)) or isinstance(conf, bool)
            or not 0 < conf < 100):
        raise ValueError("fLPDID: 'conf' must be a single number in (0, 100), in percent.")
    if conf < 1:
        raise ValueError(f"fLPDID: 'conf' is in percent, not a fraction. Use "
                         f"{conf * 100:g} instead of {conf:g}.")

    # integer time index on the calendar grid (gaps preserved), starting at 0
    t_raw = _fLPPanel_time_numeric(data[time_var], "fLPDID")
    n_bad = int((~np.isfinite(t_raw)).sum())
    if n_bad:
        raise ValueError(f"fLPDID: {n_bad} missing or non-finite value(s) in time column "
                         f"'{time_var}'; remove those rows before calling fLPDID.")
    steps = np.diff(np.unique(t_raw))
    step = steps.min() if steps.size else 1.0
    if not np.isfinite(step) or step <= 0:
        raise ValueError("fLPDID: could not determine the time step.")
    t_index = np.round((t_raw - t_raw.min()) / step).astype(np.int64)
    id_vec = data[id_var].to_numpy()
    dup = pd.DataFrame({"i": id_vec, "t": t_index}).duplicated()
    if dup.any():
        raise ValueError(
            f"fLPDID: found {int(dup.sum())} duplicate ({id_var}, {time_var}) row(s); "
            "each unit-time pair must be unique.")

    # formula: macros, optional "| time", d(), then panel l()/f()
    if not isinstance(formula, str) or formula.count("~") != 1:
        raise ValueError("fLPDID: 'formula' must be a string such as 'y ~ treat'.")
    formula_chr = " ".join(formula.split())
    formula_chr = _fLP_expand_macro_lag(formula_chr, env, "fLPDID")
    formula_chr = _fLP_expand_macro(formula_chr, env, "fLPDID")
    main_str, bar, fe_str = (p.strip() for p in formula_chr.partition("|"))
    if bar:
        fe_vars = [":".join(t) for t in _fLPPanel_terms(fe_str, "fLPDID") if t]
        if not all(v == time_var for v in fe_vars):
            raise ValueError(
                "fLPDID: only time fixed effects are meaningful in LP-DiD (they are always "
                "absorbed); unit effects are removed by the long difference. Drop '| "
                + " + ".join(fe_vars) + "' from the formula.")
    shift = _fLPPanel_shift(id_vec, t_index)
    main_str, data = _fLPDID_expand_diff_terms(main_str, data, shift)
    main_str, data = _fLP_expand_lag_terms(main_str, data, "fLPDID", shift=shift, paren=True)

    lhs, rhs = (p.strip() for p in main_str.split("~"))
    lhs_vars = [v for v in dict.fromkeys(re.findall(_IDENT, lhs)) if v in data.columns]
    if not lhs_vars:
        raise ValueError("fLPDID: the LHS must reference at least one column of `data`.")
    terms = [t for t in _fLPPanel_terms(rhs, "fLPDID") if t]
    rhs_labels = [":".join(t) for t in terms]
    if treat not in rhs_labels:
        raise ValueError(f"fLPDID: treatment term '{treat}' not found in RHS. "
                         f"Available: {', '.join(rhs_labels)}")
    if treat not in data.columns:
        raise ValueError("fLPDID: 'treat' must be a bare column (the treatment level), "
                         "not an interaction or transformed term.")
    ctrl_terms = [t for t, lab in zip(terms, rhs_labels) if lab != treat]
    control_labels = [":".join(t) for t in ctrl_terms]

    for nm in dict.fromkeys(lhs_vars + [v for t in terms for v in t]):
        if nm not in data.columns:
            raise ValueError(f"fLPDID: column '{nm}' not found in data.")
        if not _fLPPanel_numeric(data[nm]):
            raise ValueError(f"fLPDID: column '{nm}' must be numeric.")

    tr = data[treat].to_numpy(dtype=float)
    tr_obs = tr[~np.isnan(tr)]
    if tr_obs.size and not np.isin(tr_obs, (0.0, 1.0)).all():
        off = np.sort(np.unique(tr_obs[~np.isin(tr_obs, (0.0, 1.0))]))[:5]
        raise ValueError(f"fLPDID: treatment '{treat}' must be coded 0/1 (NA allowed); "
                         f"found {', '.join(f'{v:g}' for v in off)}.")
    if not (tr_obs == 1).any():
        warnings.warn(f"fLPDID: treatment '{treat}' is never 1 — no treatment entries "
                      "exist, so every horizon will be non-estimable.", stacklevel=2)

    # LHS evaluated on the (operator-expanded) data
    if re.fullmatch(_IDENT, lhs):
        y_vec = data[lhs].to_numpy(dtype=float)
    else:
        try:
            y_vec = np.asarray(data.eval(lhs, engine="python"), dtype=float)
        except Exception as e:  # noqa: BLE001
            raise ValueError(f"fLPDID: could not evaluate the LHS '{lhs}':\n  {e}") from None
        if y_vec.shape != (len(data),):
            raise ValueError(f"fLPDID: the LHS '{lhs}' must evaluate to a numeric vector "
                             "of length nrow(data).")

    X = _fLPPanel_design(data, ctrl_terms)

    cl_var = id_var if cluster is None else cluster
    if cl_var not in data.columns:
        raise ValueError(f"fLPDID: cluster column '{cl_var}' not found in data.")
    n_na = int(data[cl_var].isna().sum())
    if n_na:
        raise ValueError(f"fLPDID: {n_na} missing value(s) in cluster column '{cl_var}'; "
                         "remove those rows before calling fLPDID.")
    if reweight and control_labels:
        warnings.warn(
            "fLPDID: reweight = TRUE with controls uses simple inverse-implicit reweighting, "
            "NOT the DDCG `teffects ra` regression-adjustment estimator (see "
            "Dube-Girardi-Jorda-Taylor Figure 4). Interpret the reweighted ATT accordingly.",
            stacklevel=2)

    out = _core.fLPDID_cpp(
        np.ascontiguousarray(y_vec), np.ascontiguousarray(tr), X,
        _fLPPanel_codes(data[id_var]).tolist(), t_index.tolist(),
        _fLPPanel_codes(data[cl_var]).tolist(), int(pre), int(post), bool(nonabsorbing),
        0 if L is None else int(L), int(ccc), bool(pmd), bool(reweight), int(n_threads),
        verbose=False)

    res = pd.DataFrame({
        "event_time": np.asarray(out["event_time"]).astype(np.int64),
        "estimate": np.asarray(out["estimate"], dtype=float),
        "se": np.asarray(out["se"], dtype=float),
        "nobs": pd.array(np.asarray(out["nobs"]), dtype="Int64"),
        "nclust": pd.array(np.asarray(out["nclust"]), dtype="Int64"),
        "ndrop": pd.array(np.asarray(out["ndrop"]), dtype="Int64"),
        "norm": False,
    })
    if not pmd:
        res = pd.concat([res, pd.DataFrame({
            "event_time": [-1], "estimate": [0.0], "se": [0.0],
            "nobs": pd.array([pd.NA], dtype="Int64"), "nclust": pd.array([pd.NA], dtype="Int64"),
            "ndrop": pd.array([pd.NA], dtype="Int64"), "norm": [True]})], ignore_index=True)
    res = res.sort_values("event_time", kind="stable").reset_index(drop=True)

    # t critical value with G - 1 degrees of freedom (reghdfe / fixest), per row
    nclust = res["nclust"].to_numpy(dtype=float, na_value=np.nan)
    crit = np.array([qt(1 - (1 - conf / 100) / 2, g - 1) if np.isfinite(g) and g > 1
                     else np.nan for g in nclust])
    res["conf_low"] = res["estimate"] - crit * res["se"]
    res["conf_high"] = res["estimate"] + crit * res["se"]
    norm = res["norm"].to_numpy(dtype=bool)
    res.loc[norm, ["conf_low", "conf_high"]] = 0.0

    bad = ~norm & ~np.isfinite(res["estimate"].to_numpy())
    if bad.any():
        warnings.warn(
            f"fLPDID: {int(bad.sum())} horizon(s) not estimable (event_time "
            f"{', '.join(map(str, res['event_time'][bad]))}) — too few clean-control "
            "rows, no treatment entries, or a degenerate treatment column after within-year "
            "demeaning.", stacklevel=2)
    nd = res["ndrop"].fillna(0).to_numpy(dtype=int) > 0
    if nd.any():
        warnings.warn(
            "fLPDID: collinear control column(s) omitted at event_time "
            f"{', '.join(map(str, res['event_time'][nd]))} (as `reghdfe` does); see the "
            "`ndrop` column.", stacklevel=2)

    res = res[["event_time", "estimate", "se", "conf_low", "conf_high",
               "nobs", "nclust", "ndrop"]]
    res.attrs["lpdid_spec"] = {
        "formula": formula_chr, "y": lhs, "treat": treat, "controls": control_labels,
        "post": post, "pre": pre, "nonabsorbing": nonabsorbing, "L": L, "ccc": ccc,
        "pmd": pmd, "reweight": reweight, "conf": conf, "cluster": cl_var}
    return res
