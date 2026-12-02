"""fLPPanel.py — panel local projections with fixest-like formula syntax.
Python twin of R/fLPPanel.R; engine ``_core.fLPPanel_cpp`` (HDFE + cluster SE).

    fLPPanel("y ~ shock + l(y, 1) | id + year", data,
             panel_id=["id", "year"], shock="shock", horizons=12)

* LHS: one response column.
* RHS before ``|``: the shock term(s) and controls; ``a:b`` interactions and
  ``a*b`` work as in R formulas.
* After ``|``: fixed effects (any number of columns); omit ``|`` for none.
* ``l(x, k)``, ``l(x, 1:3)``, ``f(x, k)``: lags / leads within each unit, on
  the calendar grid (a missing period gives NaN, not the previous row).
* ``..name`` macros as in :func:`tidyMacro.fLP`.
* Heterogeneous responses: ``shock="mp:size"`` with ``mp:size`` in the formula.

Results print, ``tidy()`` and work with :func:`tidyMacro.fIRF` /
:func:`tidyMacro.fPlotIRF` like an fLP fit.
"""

from __future__ import annotations

import re
import sys
from dataclasses import dataclass
from typing import Any, Mapping

import numpy as np
import pandas as pd

from . import _core
from ._stats import pt_two_sided, qt
from ._utils import as_frame, mat_frame
from .fLP import (_fLP_caller_env, _fLP_expand_lag_terms, _fLP_expand_macro,
                  _fLP_expand_macro_lag, _fLP_format_conf, _fLP_validate_conf_vector,
                  _fLP_validate_horizon_max, _fLP_validate_scalar_int)

__all__ = ["fLPPanel", "fLPPanelResult"]

_IDENT = r"[A-Za-z_.][A-Za-z0-9_.]*"


def _msg(text: str) -> None:            # R's message(): stderr
    print(text, file=sys.stderr)


# ---------------------------------------------------------------------------
# formula terms (R's terms(keep.order = TRUE) for +, :, * and parentheses)
# ---------------------------------------------------------------------------
def _fLPPanel_terms(rhs: str, fn: str) -> list[tuple]:
    """Term list of an R formula RHS; each term is a tuple of column names
    (``a:b`` -> ``("a", "b")``). Intercept markers 0 / 1 are dropped."""
    toks = re.findall(rf"{_IDENT}|[0-9]+|[+:*()\-]|\S", rhs)
    pos = 0

    def peek():
        return toks[pos] if pos < len(toks) else None

    def take():
        nonlocal pos
        pos += 1
        return toks[pos - 1]

    def merge(a, b):
        return tuple(dict.fromkeys(a + b))

    def uniq(ts):
        out, seen = [], set()
        for t in ts:
            if t and frozenset(t) not in seen:
                seen.add(frozenset(t))
                out.append(t)
        return out

    def atom():
        t = peek()
        if t == "(":
            take()
            v = add()
            if take() != ")":
                raise ValueError(f"{fn}: unbalanced parentheses in '{rhs}'.")
            return v
        if t is None:
            raise ValueError(f"{fn}: incomplete formula '{rhs}'.")
        take()
        if t in ("0", "1"):
            return [()]
        if not re.fullmatch(_IDENT, t):
            raise ValueError(
                f"{fn}: RHS terms must be columns of `data`, interactions (a:b) or "
                f"l()/f() lags and leads; could not read '{t}' in '{rhs}'.\n"
                "  Create transformed regressors as columns of `data` first.")
        return [(t,)]

    def colon():
        v = atom()
        while peek() == ":":
            take()
            w = atom()
            v = [merge(a, b) for b in w for a in v]
        return v

    def star():
        v = colon()
        while peek() == "*":
            take()
            w = colon()
            v = v + w + [merge(a, b) for b in w for a in v]
        return v

    def add():
        v = star()
        while peek() in ("+", "-"):
            if take() == "-":
                raise ValueError(f"{fn}: '-' terms are not supported in '{rhs}'.")
            v = v + star()
        return uniq(v)

    out = add()
    if peek() is not None:
        raise ValueError(f"{fn}: could not parse '{rhs}' near '{peek()}'.")
    return out


def _fLPPanel_design(data: pd.DataFrame, terms) -> np.ndarray:
    """One column per term (interaction = elementwise product); NaN kept."""
    cols = [np.prod([data[v].to_numpy(dtype=float) for v in t], axis=0) for t in terms]
    return (np.asfortranarray(np.column_stack(cols)) if cols
            else np.zeros((len(data), 0), order="F"))


def _fLPPanel_numeric(x) -> bool:
    return pd.api.types.is_numeric_dtype(x) and not pd.api.types.is_bool_dtype(x)


# ---------------------------------------------------------------------------
# helpers (R: .fLPPanel_*)
# ---------------------------------------------------------------------------
def _fLPPanel_time_numeric(t_raw, fn: str) -> np.ndarray:
    """Time column as numbers: numeric as is, dates/datetimes in seconds."""
    t = pd.Series(t_raw)
    if pd.api.types.is_datetime64_any_dtype(t):
        out = t.to_numpy(dtype="datetime64[ns]").astype("int64").astype(float) / 1e9
        out[t.isna().to_numpy()] = np.nan
        return out
    if t.dtype == object and t.map(lambda v: hasattr(v, "toordinal")).all():
        return pd.to_datetime(t).to_numpy(dtype="datetime64[ns]").astype("int64") / 1e9
    if not _fLPPanel_numeric(t):
        raise ValueError(f"{fn}: 'time' column must be numeric, Date, or POSIXct.")
    return t.to_numpy(dtype=float)


def _fLPPanel_normalize_time(t_raw):
    """Integer time grid (step 1, starting at 1) and the on-grid flags."""
    t = _fLPPanel_time_numeric(t_raw, "fLPPanel")
    if np.isnan(t).any():
        raise ValueError("fLPPanel: missing value(s) in the time column; "
                         "remove those rows before calling fLPPanel.")
    t_uniq = np.unique(t)
    if t_uniq.size < 2:
        raise ValueError("fLPPanel: 'time' has fewer than 2 unique values.")
    step = np.min(np.diff(t_uniq))
    if not np.isfinite(step) or step <= 0:
        raise ValueError("fLPPanel: could not determine positive time step.")
    t_scaled = (t - t_uniq[0]) / step + 1
    on_grid = np.abs(t_scaled - np.round(t_scaled)) < 1e-2
    return np.round(t_scaled).astype(np.int64), on_grid


def _fLPPanel_parse_cluster(cluster, panel_id):
    """`cluster`: None (time), "~ id", "~ id + year", or a list of names."""
    if cluster is None:
        vars_ = [panel_id[1]]
    else:
        if isinstance(cluster, str):
            txt = cluster.strip()
            if txt.startswith("~"):
                txt = txt[1:]
            vars_ = [v.strip() for v in txt.split("+")]
        elif isinstance(cluster, (list, tuple)) and all(isinstance(v, str) for v in cluster):
            vars_ = [v.strip() for v in cluster]
        else:
            raise ValueError("fLPPanel: 'cluster' must be a one-sided formula, "
                             "e.g. ~unit, ~tt, or ~unit + tt.")
        if not all(re.fullmatch(_IDENT, v) for v in vars_):
            raise ValueError("fLPPanel: 'cluster' may contain only plain panel "
                             "variables joined by '+'.")
    if len(vars_) < 1 or len(vars_) > 2 or len(set(vars_)) != len(vars_):
        raise ValueError("fLPPanel: 'cluster' must contain one or both panel variables.")
    bad = [v for v in vars_ if v not in panel_id]
    if bad:
        raise ValueError(
            "fLPPanel: clustering variable(s) must be declared in 'panel_id'. "
            f"Invalid: {', '.join(bad)}; available: {', '.join(panel_id)}.")
    mode = 2 if len(vars_) == 2 else (1 if vars_[0] == panel_id[0] else 0)
    return {"formula": "~" + " + ".join(vars_), "vars": vars_, "mode": mode,
            "label": ("time", "unit", "unit + time")[mode]}


def _fLPPanel_shift(id_vec, t_norm):
    """Panel-aware shift: looks up (id, t - k) for lags, (id, t + k) for leads."""
    t_norm = np.asarray(t_norm, dtype=np.int64)
    key = pd.MultiIndex.from_arrays([pd.Index(id_vec), t_norm])

    def shift(x_raw, k, op):
        target = t_norm - k if op == "l" else t_norm + k
        idx = key.get_indexer(pd.MultiIndex.from_arrays([pd.Index(id_vec), target]))
        out = np.full(len(x_raw), np.nan)
        ok = idx >= 0
        out[ok] = np.asarray(x_raw, dtype=float)[idx[ok]]
        return out
    return shift


def _fLPPanel_codes(x) -> np.ndarray:
    """R's as.integer(factor(x)): 1-based codes over the sorted levels."""
    codes, _ = pd.factorize(pd.Series(x), sort=True)
    return (codes + 1).astype(np.int32)


def _fLPPanel_t_crit(level: float, df: np.ndarray) -> np.ndarray:
    p = 0.5 * (1 + level / 100)
    return np.vectorize(lambda d: qt(p, d), otypes=[float])(df)


# ---------------------------------------------------------------------------
# result
# ---------------------------------------------------------------------------
@dataclass
class fLPPanelResult:
    """Result of :func:`fLPPanel` (R class ``c("fLPPanel", "fLP")``).

    ``irfs``, ``irfs_se``, ``df``, ``pval``: DataFrames, horizons x shock
    terms (row index ``horizon``). ``irfs_upper`` / ``irfs_lower``: the
    same, or dicts keyed by the level (``"90"``) when several were asked
    for. ``CI90``/``CI95``/``CI99``: (H+1) x K x 2 arrays [lower, upper].
    ``nobs``: Series, observations used at each horizon."""

    irfs: pd.DataFrame
    irfs_se: pd.DataFrame
    irfs_upper: Any
    irfs_lower: Any
    df: pd.DataFrame
    pval: pd.DataFrame
    CI90: np.ndarray
    CI95: np.ndarray
    CI99: np.ndarray
    status: np.ndarray
    converged: np.ndarray
    lhs_vars: list
    rhs_vars: list
    fe_vars: list
    shock: list
    id: str
    time: str
    panel_id: list
    cluster: str
    cluster_vars: list
    cluster_type: str
    horizons: np.ndarray
    conf: list
    ssc: str
    small_sample: bool
    cumulative: bool
    p_max: int
    n_threads: int
    nobs: pd.Series
    formula: str
    formula_orig: str

    def __getitem__(self, key):
        return getattr(self, key)

    def coef(self) -> pd.DataFrame:
        return self.irfs

    def tidy(self) -> pd.DataFrame:
        return tidy_fLPPanel(self)

    def __repr__(self) -> str:
        x = self
        if x.ssc == "IK":
            se = "Imbens-Kolesar (2016) time-clustered small-sample"
        elif x.ssc == "CR1":
            se = f"CR1 (Stata / fixest) {x.cluster_type} cluster-robust"
        elif x.cluster_type == "time":
            se = "asymptotic time-clustered (LAHR)"
        else:
            se = f"asymptotic {x.cluster_type} cluster-robust"
        n = x.nobs.to_numpy()
        nobs = (str(int(n[0])) if np.unique(n).size == 1
                else f"{int(n.min())} to {int(n.max())} (varies by horizon)")
        lines = [
            "", "Panel Local Projections (fLPPanel)", "-" * 45,
            f"Original formula :  {x.formula_orig}",
            f"Panel index      :  id = {x.id}, time = {x.time}",
            f"Shock term(s)    :  {', '.join(x.shock)}",
            f"Response         :  {x.lhs_vars[0]}",
            "Fixed effects    :  " + (" + ".join(x.fe_vars) if x.fe_vars else "(none)"),
            f"Horizons         :  0 to {int(max(x.horizons))}",
            f"Cumulative       :  {str(bool(x.cumulative)).upper()}",
            f"Clustering       :  {' + '.join(x.cluster_vars)}",
            f"SE               :  {se}",
            "Confidence       :  " + ", ".join(s + "%" for s in _fLP_format_conf(x.conf)),
            f"Observations     :  {nobs}",
            f"Lag order p_max  :  {x.p_max}",
            "", f"IRF (shock = '{', '.join(x.shock)}'):",
            x.irfs.round(4).to_string(),
        ]
        return "\n".join(lines)


def tidy_fLPPanel(x: fLPPanelResult) -> pd.DataFrame:
    """R's tidy.fLPPanel: one row per horizon and shock term."""
    h_seq = np.asarray(x.horizons)
    K = x.irfs.shape[1]
    out = pd.DataFrame({
        "horizon": np.tile(h_seq, K),
        "shock": np.repeat(list(x.irfs.columns), len(h_seq)),
        "estimate": x.irfs.to_numpy().ravel(order="F"),
        "se": x.irfs_se.to_numpy().ravel(order="F"),
        "df": x.df.to_numpy().ravel(order="F"),
        "pval": x.pval.to_numpy().ravel(order="F"),
        "nobs": np.tile(x.nobs.to_numpy().astype(int), K),
    })
    if isinstance(x.irfs_upper, dict):
        for k in x.irfs_upper:
            out[f"lower_{k}"] = x.irfs_lower[k].to_numpy().ravel(order="F")
            out[f"upper_{k}"] = x.irfs_upper[k].to_numpy().ravel(order="F")
    else:
        out["lower"] = x.irfs_lower.to_numpy().ravel(order="F")
        out["upper"] = x.irfs_upper.to_numpy().ravel(order="F")
    return out


# ---------------------------------------------------------------------------
# main function
# ---------------------------------------------------------------------------
def fLPPanel(formula: str, data: pd.DataFrame, panel_id=None, horizons=12, shock=None,
             conf=90, ssc: str = "none", small_sample: bool = False,
             cumulative: bool = False, p_max: int = 0, n_threads: int = 0,
             cluster=None, macros: Mapping[str, Any] | None = None) -> fLPPanelResult:
    """Panel local projections (Jordà 2005) with high-dimensional fixed
    effects and cluster-robust standard errors. Same arguments and
    defaults as ``fLPPanel()`` in R; ``cluster`` is a string such as
    ``"~ id"`` or ``"~ id + year"`` (default: the time variable)."""
    env = _fLP_caller_env()
    if macros:
        env.update(macros)

    if shock is None:
        raise ValueError("fLPPanel: 'shock' is required.")
    if panel_id is None:
        raise ValueError("fLPPanel: 'panel_id' is required (c(id_col, time_col)).")
    if isinstance(panel_id, str) or len(panel_id) != 2 or \
            not all(isinstance(v, str) for v in panel_id):
        raise ValueError("fLPPanel: 'panel_id' must be a length-2 character vector, "
                         "e.g. c('unit', 'tt').")
    panel_id = list(panel_id)
    id_var, time_var = panel_id
    shock = [shock] if isinstance(shock, str) else list(shock)
    if not shock or not all(isinstance(v, str) for v in shock):
        raise ValueError("fLPPanel: 'shock' must be a non-empty character vector.")

    H = _fLP_validate_horizon_max(horizons)
    conf = _fLP_validate_conf_vector(conf)

    if not isinstance(small_sample, (bool, np.bool_)):
        raise ValueError("fLPPanel: 'small_sample' must be TRUE or FALSE.")
    if ssc not in ("none", "CR1", "IK"):
        raise ValueError("fLPPanel: 'ssc' must be one of \"none\", \"CR1\", \"IK\".")
    if small_sample:
        if ssc not in ("none", "IK"):
            raise ValueError("fLPPanel: 'small_sample' and 'ssc' disagree; set 'ssc' only.")
        import warnings
        warnings.warn("fLPPanel: 'small_sample = TRUE' is deprecated and will be removed in "
                      "the next release.\nUse ssc = \"IK\" instead.",
                      DeprecationWarning, stacklevel=2)
        ssc = "IK"
    ssc_mode = ("none", "CR1", "IK").index(ssc)
    if not isinstance(cumulative, (bool, np.bool_)):
        raise ValueError("fLPPanel: 'cumulative' must be TRUE or FALSE.")
    p_max = _fLP_validate_scalar_int(p_max, "p_max")
    n_threads = _fLP_validate_scalar_int(n_threads, "n_threads")

    data = as_frame(data, "fLPPanel")
    if id_var not in data.columns:
        raise ValueError(f"fLPPanel: id column '{id_var}' not found in data.")
    if time_var not in data.columns:
        raise ValueError(f"fLPPanel: time column '{time_var}' not found in data.")

    cl = _fLPPanel_parse_cluster(cluster, panel_id)
    if ssc == "IK" and cl["mode"] != 0:
        raise ValueError(
            "fLPPanel: ssc = \"IK\" is defined only for time clustering; use cluster = "
            f"~{time_var}, or ssc = \"CR1\" for the Stata / fixest correction with this "
            "clustering dimension.")

    # time grid first, so lags look up (id, t - k) rather than the previous row
    t_norm, on_grid = _fLPPanel_normalize_time(data[time_var])
    if not on_grid.all():
        _msg(f"fLPPanel: dropping {int((~on_grid).sum())} row(s) with off-grid time index.")
        data = data.loc[on_grid].reset_index(drop=True)
        t_norm = t_norm[on_grid]
    id_vec = data[id_var].to_numpy()
    dup = pd.DataFrame({"i": id_vec, "t": t_norm}).duplicated()
    if dup.any():
        raise ValueError(
            f"fLPPanel: found {int(dup.sum())} duplicate ({id_var}, {time_var}) row(s); "
            "each unit-time pair must be unique.")

    # formula -> macros -> split on "|" -> panel lags/leads
    if not isinstance(formula, str) or formula.count("~") != 1:
        raise ValueError("fLPPanel: 'formula' must be a string such as 'y ~ shock | id + year'.")
    s = " ".join(formula.split())
    s = _fLP_expand_macro_lag(s, env, "fLPPanel")
    s = _fLP_expand_macro(s, env, "fLPPanel")
    main_str, _, fe_str = (p.strip() for p in s.partition("|"))
    main_str, data = _fLP_expand_lag_terms(main_str, data, "fLPPanel",
                                           shift=_fLPPanel_shift(id_vec, t_norm), paren=True)

    lhs, rhs = (p.strip() for p in main_str.split("~"))
    if not re.fullmatch(_IDENT, lhs):
        raise ValueError("fLPPanel: exactly one LHS variable is required.")
    lhs_vars = [lhs]
    terms = _fLPPanel_terms(rhs, "fLPPanel")
    terms = [t for t in terms if t]
    rhs_labels = [":".join(t) for t in terms]
    rhs_base_vars = list(dict.fromkeys(v for t in terms for v in t))

    bad = [v for v in shock if v not in rhs_labels]
    if bad:
        raise ValueError(f"fLPPanel: shock term(s) not found in RHS-main: {', '.join(bad)}. "
                         f"Available: {', '.join(rhs_labels)}")

    fe_vars = []
    if fe_str:
        fe_vars = [":".join(t) for t in _fLPPanel_terms(fe_str, "fLPPanel") if t]
        if any(":" in v for v in fe_vars):
            raise ValueError("fLPPanel: fixed effects must be plain columns joined by '+'.")

    all_needed = list(dict.fromkeys(lhs_vars + rhs_base_vars + fe_vars + [id_var, time_var]))
    miss = [v for v in all_needed if v not in data.columns]
    if miss:
        raise ValueError(f"fLPPanel: columns not found in data: {', '.join(miss)}")

    # drop only rows that cannot be placed in the panel (unit, time, or FE
    # missing); missing y / shock / controls are handled per horizon in C++
    raw = data[all_needed]
    na = raw[list(dict.fromkeys(fe_vars + [id_var, time_var]))].isna().any(axis=1).to_numpy()
    if na.any():
        _msg(f"fLPPanel: dropping {int(na.sum())} row(s) with a missing unit, time, "
             "or fixed effect.")
        raw = raw.loc[~na].reset_index(drop=True)

    for nm in dict.fromkeys(lhs_vars + rhs_base_vars):
        if not _fLPPanel_numeric(raw[nm]):
            raise ValueError(f"fLPPanel: column '{nm}' must be numeric.")

    design = _fLPPanel_design(raw, terms)
    shock_cols = [rhs_labels.index(v) for v in shock]
    control_cols = [j for j in range(len(rhs_labels)) if j not in shock_cols]

    y_mat = np.asfortranarray(raw[lhs_vars[0]].to_numpy(dtype=float).reshape(-1, 1))
    W_mat = np.asfortranarray(design[:, control_cols]) if control_cols else \
        np.zeros((len(raw), 0), order="F")

    # shock / heterogeneity split: a single "A:B" shock -> X = A, s = B
    parts = shock[0].split(":")
    if (len(shock) == 1 and len(parts) == 2 and all(p in raw.columns for p in parts)
            and all(_fLPPanel_numeric(raw[p]) for p in parts)):
        X_mat = np.asfortranarray(raw[parts[0]].to_numpy(dtype=float).reshape(-1, 1))
        s_mat = np.asfortranarray(raw[parts[1]].to_numpy(dtype=float).reshape(-1, 1))
    else:
        X_mat = np.asfortranarray(design[:, shock_cols])
        s_mat = np.ones((len(raw), 1), order="F")

    fe_mat = (np.asfortranarray(np.column_stack([_fLPPanel_codes(raw[v]) for v in fe_vars]))
              if fe_vars else np.zeros((len(raw), 0), dtype=np.int32, order="F"))
    fe_mat = np.asfortranarray(fe_mat, dtype=np.int32)
    i_index = _fLPPanel_codes(raw[id_var]).tolist()
    t_index = _fLPPanel_normalize_time(raw[time_var])[0].tolist()

    res = _core.fLPPanel_cpp(y_mat, s_mat, X_mat, W_mat, fe_mat, i_index, t_index, H, p_max,
                             ssc_mode=ssc_mode, cumulative=bool(cumulative),
                             cluster_mode=cl["mode"], n_threads=n_threads, verbose=False)

    h_seq = np.arange(H + 1)
    est, se, dfm = (np.asarray(res[k], dtype=float) for k in ("estimate", "SE", "df"))
    frame = lambda a: mat_frame(a, shock, "horizon", h_seq)   # noqa: E731

    def band(level):
        q = _fLPPanel_t_crit(level, dfm)
        return est + q * se, est - q * se

    def fixed_ci(level):
        up, lo = band(level)
        return np.stack([lo, up], axis=2)

    pval = np.vectorize(pt_two_sided, otypes=[float])(est / se, dfm)

    if len(conf) == 1:
        up, lo = band(conf[0])
        upper, lower = frame(up), frame(lo)
    else:
        keys = _fLP_format_conf(conf)
        bl = [band(c) for c in conf]
        upper = {k: frame(b[0]) for k, b in zip(keys, bl)}
        lower = {k: frame(b[1]) for k, b in zip(keys, bl)}

    return fLPPanelResult(
        irfs=frame(est), irfs_se=frame(se), irfs_upper=upper, irfs_lower=lower,
        df=frame(dfm), pval=frame(pval), CI90=fixed_ci(90), CI95=fixed_ci(95),
        CI99=fixed_ci(99), status=np.asarray(res["status"]),
        converged=np.asarray(res["converged"]), lhs_vars=lhs_vars, rhs_vars=rhs_labels,
        fe_vars=fe_vars, shock=shock, id=id_var, time=time_var, panel_id=panel_id,
        cluster=cl["formula"], cluster_vars=cl["vars"], cluster_type=cl["label"],
        horizons=h_seq, conf=conf, ssc=ssc, small_sample=ssc == "IK",
        cumulative=bool(cumulative), p_max=p_max, n_threads=n_threads,
        nobs=pd.Series(np.asarray(res["nobs"]).astype(int), index=pd.Index(h_seq, name="horizon"),
                       name="nobs"),
        formula=main_str, formula_orig=formula)
