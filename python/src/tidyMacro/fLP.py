"""fLP.py — classical local projections. Python twin of R/fLP.R.

Same function, argument and helper names as the R package (R's internal
``.fLP_x`` helpers are ``_fLP_x`` here). The estimation runs in the shared
C++ engine (src/fLP_core.cpp, binding ``_core.fLP_cpp``).

Formula syntax (as in R):

* ``"y ~ shock + controls"`` and ``"c(y1, y2) ~ ..."`` for several outcomes
* ``l(var, 1:3)`` / ``f(var, 2)`` lags and leads -> columns ``var_l1``, ``var_f2``
* ``..name`` macros: ``name`` is a list of column names, from the ``macros``
  argument or, as in R, from the caller's variables
* ``l(..name, 1:2)`` lags of every variable in a macro
"""

from __future__ import annotations

import inspect
import math
import re
import warnings
from dataclasses import dataclass, field
from typing import Any, Mapping, Sequence

import numpy as np
import pandas as pd

from . import _core

__all__ = ["fLP", "fLPResult"]


# ---------------------------------------------------------------------------
# formula helpers (R/fLP.R: .fLP_expand_*, .fLP_parse, .fLP_estimation_sample)
# ---------------------------------------------------------------------------
_IDENT = r"[A-Za-z_.][A-Za-z0-9_.]*"
_MACRO_LAG = re.compile(rf"(l|f)\(\.\.({_IDENT}),([^)]+)\)")
_MACRO = re.compile(rf"\.\.{_IDENT}")
_LAG = re.compile(rf"(l|f)\(({_IDENT}),([^)]+)\)")


def _fLP_get_macro(name: str, macros: Mapping[str, Any], fn: str) -> list[str]:
    if name not in macros:
        raise ValueError(f"{fn}: macro '..{name}' not found in the calling environment.")
    vars_ = macros[name]
    if isinstance(vars_, str):
        vars_ = [vars_]
    vars_ = list(vars_)
    if len(vars_) == 0 or not all(isinstance(v, str) for v in vars_):
        raise ValueError(f"{fn}: macro '..{name}' must be a non-empty character vector.")
    return vars_


def _fLP_expand_macro_lag(s: str, macros, fn: str) -> str:
    while True:
        m = _MACRO_LAG.search(s)
        if m is None:
            return s
        op, name, spec = m.group(1), m.group(2), m.group(3).strip()
        vars_ = _fLP_get_macro(name, macros, fn)
        expansion = " + ".join(f"{op}({v}, {spec})" for v in vars_)
        s = s[: m.start()] + expansion + s[m.end():]


def _fLP_expand_macro(s: str, macros, fn: str) -> str:
    seen = []
    for tok in _MACRO.findall(s):
        if tok not in seen:
            seen.append(tok)
    for tok in seen:
        vars_ = _fLP_get_macro(tok[2:], macros, fn)
        s = s.replace(tok, " + ".join(vars_))
    return s


def _fLP_parse_lag_spec(spec: str, term: str, fn: str) -> list[int]:
    """Lag/lead spec: 'k', 'a:b', 'c(a, b, d:e)'."""
    txt = spec.strip()
    if txt.startswith("c(") and txt.endswith(")"):
        parts = [p.strip() for p in txt[2:-1].split(",")]
    else:
        parts = [txt]
    out: list[int] = []
    try:
        for p in parts:
            if ":" in p:
                a, b = (float(x) for x in p.split(":"))
                step = 1 if b >= a else -1
                out.extend(int(a) + i * step for i in range(int(abs(b - a)) + 1))
                vals = [a, b]
            else:
                vals = [float(p)]
                out.append(int(vals[0]))
            if any(v != np.floor(v) or v < 0 for v in vals):
                raise ValueError
    except ValueError:
        raise ValueError(
            f"{fn}: lag/lead indices must be non-negative integers; got '{txt}'."
        ) from None
    return out


def _fLP_shift(x: np.ndarray, k: int, op: str) -> np.ndarray:
    n = len(x)
    out = np.full(n, np.nan)
    if k >= n:
        return out
    if op == "l":
        out[k:] = x[: n - k]
    else:
        out[: n - k] = x[k:]
    return out


def _fLP_expand_lag_terms(s: str, data: pd.DataFrame, fn: str, shift=None, paren: bool = False):
    """R's .fLP_expand_lag_terms. `shift(x, k, op)` replaces the row shift
    (fLPPanel / fLPDID pass a panel-aware one); `paren` wraps a multi-column
    expansion in parentheses so it stays one factor of an interaction."""
    data = data.copy()
    if shift is None:
        shift = _fLP_shift
    while True:
        m = _LAG.search(s)
        if m is None:
            return s, data
        op, var, spec = m.group(1), m.group(2).strip(), m.group(3).strip()
        idx = _fLP_parse_lag_spec(spec, m.group(0), fn)
        if var not in data.columns:
            raise ValueError(
                f"{fn}: variable '{var}' used in lag/lead term '{m.group(0)}' not found in data."
            )
        x_raw = data[var].to_numpy(dtype=float)
        new_cols = []
        for k in idx:
            col = f"{var}_{'l' if op == 'l' else 'f'}{k}"
            shifted = x_raw.copy() if k == 0 else shift(x_raw, k, op)
            if col in data.columns:
                old = data[col].to_numpy(dtype=float)
                same = (len(old) == len(shifted)
                        and np.array_equal(np.isnan(old), np.isnan(shifted))
                        and np.array_equal(old[~np.isnan(old)], shifted[~np.isnan(shifted)]))
                if not same:
                    what = f"lag {k}" if op == "l" else f"lead {k}"
                    raise ValueError(
                        f"{fn}: `data` already has a column '{col}' that is not {what} "
                        f"of '{var}'.\n  Rename that column, or drop it, before using {m.group(0)}."
                    )
            else:
                data[col] = shifted
            new_cols.append(col)
        rep = " + ".join(new_cols)
        if paren and len(new_cols) > 1:
            rep = f"({rep})"
        s = s[: m.start()] + rep + s[m.end():]


def _fLP_term_labels(side: str) -> list[str]:
    terms = [t.strip() for t in side.split("+")]
    out = []
    for t in terms:
        if t and t not in out:   # terms() drops duplicates, keeps order
            out.append(t)
    return out


def _fLP_parse(formula: str, data: pd.DataFrame, macros: Mapping[str, Any],
                     fn: str = "fLP"):
    """Expand an LP formula. Returns (lhs_vars, rhs_vars, data, expanded)."""
    if not isinstance(formula, str) or formula.count("~") != 1:
        raise ValueError(f"{fn}: 'formula' must be a string of the form 'y ~ x + ...'.")
    s = " ".join(formula.split())
    s = _fLP_expand_macro_lag(s, macros, fn)
    s = _fLP_expand_macro(s, macros, fn)
    s, data = _fLP_expand_lag_terms(s, data, fn)

    lhs, rhs = (p.strip() for p in s.split("~"))
    if re.fullmatch(_IDENT, lhs):
        lhs_vars = [lhs]
    else:
        m = re.fullmatch(r"c\((.*)\)", lhs)
        lhs_vars = [v.strip() for v in m.group(1).split(",")] if m else []
        if not lhs_vars or not all(re.fullmatch(_IDENT, v) for v in lhs_vars):
            raise ValueError(
                f"{fn}: the LHS must be a variable name or c(y1, y2, ...); got '{lhs}'.\n"
                "  Create transformed outcomes (e.g. log(y)) as columns of `data` first."
            )
        lhs_vars = list(dict.fromkeys(lhs_vars))

    # intercept removal is not supported: the engines always add it
    if re.search(r"-\s*1(?![0-9.])", rhs) or "0" in _fLP_term_labels(rhs):
        raise ValueError(
            f"{fn}: the intercept is always included; remove '- 1' / '+ 0' from the formula."
        )
    rhs_vars = [t for t in _fLP_term_labels(rhs) if t != "1"]
    bad = [t for t in rhs_vars if not re.fullmatch(_IDENT, t)]
    if bad:
        raise ValueError(
            f"{fn}: RHS terms must be columns of `data` (or l()/f() lags and leads); got "
            + ", ".join(f"'{b}'" for b in bad)
            + ".\n  Create transformed regressors as columns of `data` first."
        )
    if not rhs_vars:
        raise ValueError(f"{fn}: formula must have at least one RHS variable.")
    expanded = f"{' + '.join(lhs_vars) if len(lhs_vars) == 1 else 'c(' + ', '.join(lhs_vars) + ')'} ~ {' + '.join(rhs_vars)}"
    return lhs_vars, rhs_vars, data, expanded


def _fLP_estimation_sample(data: pd.DataFrame, x_vars, lhs_vars, H: int, cumulative: bool,
                      fn: str = "fLP"):
    """Port of .fLP_estimation_sample (rows are 0-based here)."""
    n = len(data)
    xmat = data[x_vars].to_numpy(dtype=float)
    keep = np.flatnonzero(~np.isnan(xmat).any(axis=1))
    if keep.size == 0:
        raise ValueError(f"{fn}: no rows with every regressor observed after lag/lead expansion.")
    gaps = np.flatnonzero(np.diff(keep) != 1)
    if gaps.size:
        at = keep[gaps][:5] + 1
        raise ValueError(
            f"{fn}: the regressors have {gaps.size} interior gap(s) in the time index "
            f"(after row(s) {', '.join(map(str, at))} of `data`).\n"
            "  Rows with NA cannot simply be deleted from a time-series LP: the engine treats "
            "the retained rows as consecutive periods, so leads, long differences and "
            "Newey-West autocovariances would use the wrong spacing.\n"
            f"  Fill the gap, or subset `data` to a contiguous span before calling {fn}()."
        )
    first, last = int(keep[0]), int(keep[-1])
    r0 = max(first - 1, 0) if cumulative else first
    r1 = min(last + H, n - 1)
    for v in lhs_vars:
        col = data[v].to_numpy(dtype=float)[r0: r1 + 1]
        obs = r0 + np.flatnonzero(~np.isnan(col))
        if obs.size == 0:
            raise ValueError(
                f"{fn}: outcome '{v}' is not observed in rows {r0 + 1}-{r1 + 1} of `data`, "
                f"the regressor dates and their {H} lead(s)."
            )
        g = np.flatnonzero(np.diff(obs) != 1)
        if g.size:
            raise ValueError(
                f"{fn}: outcome '{v}' has {g.size} interior gap(s) (after row(s) "
                f"{', '.join(map(str, obs[g][:5] + 1))} of `data`).\n"
                "  Each horizon's sample must be a block of consecutive dates for the "
                "Newey-West autocovariances.\n"
                f"  Fill the gap, or subset `data` to a contiguous span before calling {fn}()."
            )
    n_dropped = n - keep.size
    if n_dropped > 0:
        warnings.warn(
            f"{fn}: removing {n_dropped} row(s) with NA in the regressors "
            "(from lag/lead or missing data).",
            stacklevel=3,
        )
    pre = data[lhs_vars].iloc[[first - 1]] if (cumulative and first > 0) else None
    return {
        "X": data[x_vars].iloc[keep],
        "Y": data[lhs_vars].iloc[first: r1 + 1],
        "pre": pre,
    }


def _fLP_horizon_nobs(Y: np.ndarray, pre, nX: int, H: int, cumulative: bool) -> np.ndarray:
    ok = ~np.isnan(Y)
    pad = max(0, nX + H - ok.shape[0])
    if pad:
        ok = np.vstack([ok, np.zeros((pad, ok.shape[1]), bool)])
    first = np.zeros(ok.shape[1], bool) if pre is None else ~np.isnan(np.asarray(pre, float)).ravel()
    base_ok = np.vstack([first[None, :], ok[: nX - 1]])
    out = np.zeros((H + 1, ok.shape[1]))
    for h in range(H + 1):
        m = ok[h: h + nX]
        if cumulative:
            m = m & base_ok
        out[h] = m.sum(axis=0)
    return out


def _fLP_check_nobs(nobs: np.ndarray, min_obs: int, lhs_vars, fn: str) -> None:
    bad = np.argwhere(nobs < min_obs)
    if bad.size == 0:
        return
    h, j = bad[np.lexsort((bad[:, 1], bad[:, 0]))][0]
    raise ValueError(
        f"{fn}: not enough observations. Each horizon needs at least {min_obs}; outcome "
        f"'{lhs_vars[j]}' has {int(nobs[h, j])} at horizon {h}."
    )


# ---------------------------------------------------------------------------
# argument checks (same messages as R/fLP.R)
# ---------------------------------------------------------------------------
def _fLP_validate_horizon_max(horizons) -> int:
    h = np.atleast_1d(np.asarray(horizons, dtype=float))
    if (h.size == 0 or np.isnan(h).any() or not np.isfinite(h).all()
            or (h < 0).any() or (h != np.floor(h)).any()):
        raise ValueError("fLP: 'horizons' must be a non-negative integer or the sequence 0:H.")
    h = h.astype(int)
    if h.size == 1:
        return int(h[0])
    if not np.array_equal(np.unique(h), np.arange(h.max() + 1)):
        raise ValueError("fLP: vector 'horizons' must be the complete sequence 0:H.")
    return int(h.max())


def _fLP_validate_conf_vector(conf) -> list[float]:
    c = np.atleast_1d(np.asarray(conf, dtype=float))
    if c.size == 0 or np.isnan(c).any() or not np.isfinite(c).all() or (c <= 0).any() or (c >= 100).any():
        raise ValueError(
            "fLP: 'conf' must be one or more confidence levels in (0, 100), e.g. 90 or c(68, 95)."
        )
    if (c < 1).any():
        frac = c[c < 1]
        raise ValueError(
            "fLP: 'conf' is in percent, not a fraction. Use "
            + ", ".join(_fLP_format_conf(frac * 100)) + " instead of "
            + ", ".join(_fLP_format_conf(frac)) + "."
        )
    return sorted(set(c.tolist()), reverse=True)


def _fLP_validate_scalar_int(x, name: str, signed: bool = False) -> int:
    ok = isinstance(x, (int, np.integer, float, np.floating)) and not isinstance(x, bool)
    if ok:
        ok = math.isfinite(float(x)) and float(x) == math.floor(float(x)) and (signed or x >= 0)
    if not ok:
        kind = "an integer" if signed else "a non-negative integer"
        raise ValueError(f"fLP: '{name}' must be {kind}.")
    return int(x)


def _fLP_format_conf(levels: Sequence[float]) -> list[str]:
    """format(conf, trim = TRUE) in R: common number of decimals."""
    levels = [float(v) for v in levels]
    for d in range(0, 8):
        if all(round(v, d) == v for v in levels):
            return [f"{v:.{d}f}" for v in levels]
    return [repr(v) for v in levels]


def _fLP_caller_env(depth: int = 2) -> dict:
    frame = inspect.currentframe()
    try:
        for _ in range(depth):
            frame = frame.f_back
        env = dict(frame.f_globals)
        env.update(frame.f_locals)
        return env
    finally:
        del frame


# ---------------------------------------------------------------------------
# result object
# ---------------------------------------------------------------------------
@dataclass
class fLPResult:
    """Result of :func:`fLP` (the R list of class ``"fLP"``).

    ``irfs``, ``irfs_se``, ``nobs``: DataFrames, horizons x outcomes.
    ``irfs_upper`` / ``irfs_lower``: DataFrames, or dicts keyed by the
    confidence level (e.g. ``"90"``) when several levels were requested.
    """

    irfs: pd.DataFrame
    irfs_se: pd.DataFrame
    irfs_upper: Any
    irfs_lower: Any
    nobs: pd.DataFrame
    lhs_vars: list
    rhs_vars: list
    shock: str
    horizons: np.ndarray
    conf: list
    nw_lags: int
    nw_offset: int
    nw_prewhite: bool
    store_full: bool
    cumulative: bool
    shock_size: str
    n_threads: int
    formula: str
    formula_orig: str
    betas: dict = field(default_factory=dict)
    ses: dict = field(default_factory=dict)

    # R-style access: fit["irfs"]
    def __getitem__(self, key):
        return getattr(self, key)

    def coef(self) -> pd.DataFrame:
        return self.irfs

    def tidy(self) -> pd.DataFrame:
        """Long data frame: horizon, lhs, shock, estimate, se, lower, upper."""
        H = len(self.horizons)
        base = pd.DataFrame({
            "horizon": np.tile(self.horizons, len(self.lhs_vars)),
            "lhs": np.repeat(self.lhs_vars, H),
            "shock": self.shock,
            "estimate": self.irfs.to_numpy().ravel(order="F"),
            "se": self.irfs_se.to_numpy().ravel(order="F"),
        })
        if isinstance(self.irfs_upper, pd.DataFrame):
            base["lower"] = self.irfs_lower.to_numpy().ravel(order="F")
            base["upper"] = self.irfs_upper.to_numpy().ravel(order="F")
        else:
            for k in self.irfs_upper:
                base[f"lower_{k}"] = self.irfs_lower[k].to_numpy().ravel(order="F")
                base[f"upper_{k}"] = self.irfs_upper[k].to_numpy().ravel(order="F")
        return base

    def __repr__(self) -> str:
        n = self.nobs.to_numpy()
        nobs = (str(int(n.flat[0])) if np.unique(n).size == 1 else
                f"{int(n.min())} to {int(n.max())} (varies by horizon"
                + (" and outcome)" if n.shape[1] > 1 else ")"))
        lines = [
            "", "Local Projections (fLP)", "-" * 45,
            f"Original formula :  {self.formula_orig}",
            f"Expanded formula :  {self.formula}",
            f"Shock            :  {self.shock}",
            f"LHS variables    :  {', '.join(self.lhs_vars)}",
            f"Horizons         : 0 to {int(self.horizons.max())}",
            f"Cumulative       :  {str(self.cumulative).upper()}",
            f"Confidence       :  {', '.join(s + '%' for s in _fLP_format_conf(self.conf))}",
            f"NW lags          : base = {self.nw_lags}, offset = {self.nw_offset} -> "
            f"effective at horizon h: max(base + h + {self.nw_offset}, 0)",
            "HAC variance     :  full Newey-West sandwich (X'X)^-1 X'ΩX (X'X)^-1"
            + (", VAR(1)-prewhitened" if self.nw_prewhite else ""),
            f"Observations     :  {nobs}",
            "", f"IRF (shock = '{self.shock}'):",
            self.irfs.round(4).to_string(),
        ]
        return "\n".join(lines)


# ---------------------------------------------------------------------------
# main function
# ---------------------------------------------------------------------------
def fLP(formula: str, data: pd.DataFrame, horizons=12, shock: str | None = None,
        conf=90, nw_lags: int | None = None, nw_offset: int = 1,
        nw_prewhite: bool = False, store_full: bool = False,
        cumulative: bool = False, shock_size: str = "unit", n_threads: int = 0,
        macros: Mapping[str, Any] | None = None) -> fLPResult:
    """Classical local projections (Jorda 2005), fixest-like syntax.

    Same arguments and defaults as ``tidyMacro::fLP()`` in R. ``..name``
    macros are looked up in ``macros`` first, then in the caller's
    variables (as R looks in the calling environment).

    Examples
    --------
    >>> fit = fLP("dLogCPI ~ RRShock + l(dLogCPI, 1:3)", data=df,
    ...           horizons=6, shock="RRShock")
    >>> fit.tidy()
    """
    env = _fLP_caller_env()
    if macros:
        env.update(macros)

    if shock_size is None:
        shock_size = "unit"
    if shock_size not in ("unit", "sd"):
        raise ValueError("fLP: 'shock_size' must be \"unit\" or \"sd\".")
    if shock is None:
        raise ValueError(
            "fLP: 'shock' is required. Pass the name of the impulse variable, "
            "e.g. shock = \"mp_shock\"."
        )
    if not isinstance(shock, str):
        raise ValueError("fLP: 'shock' must be a single character string.")

    H = _fLP_validate_horizon_max(horizons)
    conf = _fLP_validate_conf_vector(conf)
    if not isinstance(data, pd.DataFrame):
        data = pd.DataFrame(data)
    data = data.reset_index(drop=True)

    lhs_vars, rhs_vars, data, expanded = _fLP_parse(formula, data, env, "fLP")

    if shock not in rhs_vars:
        raise ValueError(
            f"fLP: shock variable '{shock}' not found on the RHS.\n"
            f"  RHS terms: {', '.join(rhs_vars)}"
        )
    shock_col = rhs_vars.index(shock)

    missing = [v for v in dict.fromkeys(lhs_vars + rhs_vars) if v not in data.columns]
    if missing:
        raise ValueError(f"fLP: the following variables are not in data: {', '.join(missing)}")

    if not isinstance(cumulative, (bool, np.bool_)):
        raise ValueError("fLP: 'cumulative' must be TRUE or FALSE.")
    samp = _fLP_estimation_sample(data, rhs_vars, lhs_vars, H, bool(cumulative), "fLP")

    non_num = [c for c in list(samp["X"].columns) + list(samp["Y"].columns)
               if not pd.api.types.is_numeric_dtype(samp["X" if c in samp["X"] else "Y"][c])]
    if non_num:
        raise ValueError(
            "fLP: all model variables must be numeric. Non-numeric variable(s): "
            + ", ".join(dict.fromkeys(non_num))
        )

    Y = np.asfortranarray(samp["Y"].to_numpy(dtype=float))
    X = np.asfortranarray(samp["X"][rhs_vars].to_numpy(dtype=float))
    Y_pre = None
    if samp["pre"] is not None:
        Y_pre = np.asfortranarray(samp["pre"].to_numpy(dtype=float))

    if shock_size == "sd":
        s = X[:, shock_col]
        sd = float(np.std(s, ddof=1)) if s.size > 1 else float("nan")
        if not math.isfinite(sd) or sd <= 0:
            raise ValueError('fLP: shock_size = "sd" requires a shock with positive variance.')
        X[:, shock_col] = (s - s.mean()) / sd

    T_eff = X.shape[0]
    if nw_lags is None:
        nw_lags = int(math.floor(T_eff ** (1.0 / 3.0)))
    else:
        nw_lags = _fLP_validate_scalar_int(nw_lags, "nw_lags")
    nw_offset = _fLP_validate_scalar_int(nw_offset, "nw_offset", signed=True)
    for nm, v in (("store_full", store_full), ("nw_prewhite", nw_prewhite)):
        if not isinstance(v, (bool, np.bool_)):
            raise ValueError(f"fLP: '{nm}' must be TRUE or FALSE.")
    n_threads = _fLP_validate_scalar_int(n_threads, "n_threads")

    nobs_chk = _fLP_horizon_nobs(Y, Y_pre, T_eff, H, bool(cumulative))
    _fLP_check_nobs(nobs_chk, X.shape[1] + 2, lhs_vars, "fLP")

    res = _core.fLP_cpp(Y, X, H, shock_col, conf[0] / 100.0, nw_lags,
                   store_full=bool(store_full), cumulative=bool(cumulative),
                   n_threads=n_threads, nw_offset=nw_offset, verbose=False,
                   Y_pre=Y_pre, nw_prewhite=bool(nw_prewhite))

    h_seq = np.arange(H + 1)
    idx = pd.Index(h_seq, name="horizon")
    irfs = pd.DataFrame(res["irfs"], index=idx, columns=lhs_vars)
    se = pd.DataFrame(res["irfs_se"], index=idx, columns=lhs_vars)

    # Bands rebuilt from irfs_se so several confidence levels come from one fit
    def band(level):
        q = _core.qnorm(0.5 * (1 + level / 100))
        return irfs + q * se, irfs - q * se

    if len(conf) == 1:
        upper, lower = band(conf[0])
    else:
        keys = _fLP_format_conf(conf)
        bl = [band(c) for c in conf]
        upper = {k: b[0] for k, b in zip(keys, bl)}
        lower = {k: b[1] for k, b in zip(keys, bl)}

    betas, ses = {}, {}
    if store_full:
        rows = ["(Intercept)"] + rhs_vars
        for h, (b, s) in enumerate(zip(res["betas"], res["ses"])):
            betas[f"h{h}"] = pd.DataFrame(b, index=rows, columns=lhs_vars)
            ses[f"h{h}"] = pd.DataFrame(s, index=rows, columns=lhs_vars)

    return fLPResult(
        irfs=irfs, irfs_se=se, irfs_upper=upper, irfs_lower=lower,
        nobs=pd.DataFrame(res["nobs"].astype(int), index=idx, columns=lhs_vars),
        lhs_vars=lhs_vars, rhs_vars=rhs_vars, shock=shock, horizons=h_seq,
        conf=conf, nw_lags=nw_lags, nw_offset=nw_offset,
        nw_prewhite=bool(nw_prewhite), store_full=bool(store_full),
        cumulative=bool(cumulative), shock_size=shock_size, n_threads=n_threads,
        formula=expanded, formula_orig=formula, betas=betas, ses=ses,
    )
