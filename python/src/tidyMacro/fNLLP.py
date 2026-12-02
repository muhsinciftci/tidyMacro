"""fNLLP.py — nonlinear and state-dependent local projections. Python twin
of R/fNLLP.R (fNLLP, print, coef, tidy, predict); engine ``_core.fNLLP_cpp``.

``type``: "state" (every term x -> F x + (1 - F) x, intercept split too;
``common`` terms keep one coefficient), "sign" (max(s, 0) and min(s, 0)) or
"cubic" (s and s^3). Both shock coefficients come from one regression with
their Newey-West covariance.
"""

from __future__ import annotations

import math
import sys
from typing import Any, Mapping

import numpy as np
import pandas as pd

from . import _core
from ._utils import as_frame, frame_values, mat_frame, num_col, num_mat
from .fLP import (_fLP_caller_env, _fLP_check_nobs, _fLP_estimation_sample,
                  _fLP_format_conf, _fLP_horizon_nobs, _fLP_parse,
                  _fLP_validate_conf_vector, _fLP_validate_horizon_max,
                  _fLP_validate_scalar_int)

__all__ = ["fNLLP", "fNLLPResult"]


def _msg(text: str) -> None:            # R's message(): stderr
    print(text, file=sys.stderr)


def _fNLLP_balanced_sample(data, x_vars, lhs_vars, H, cumulative):
    """R's .fNLLP_balanced_sample (row numbers in messages are 1-based)."""
    n = len(data)
    xm = num_mat(data, x_vars)
    keep = np.flatnonzero(~np.isnan(xm).any(axis=1))
    if keep.size == 0:
        raise ValueError("fNLLP: no complete rows for the regressors.")
    gaps = np.flatnonzero(np.diff(keep) != 1)
    if gaps.size:
        raise ValueError(
            f"fNLLP: the regressors have {gaps.size} interior gap(s) in the time index "
            f"(after row(s) {', '.join(str(r + 1) for r in keep[gaps][:5])} of `data`). "
            "Subset `data` to a contiguous span.")
    first, last = int(keep[0]), int(keep[-1])
    y_ok = ~np.isnan(num_mat(data, lhs_vars)).any(axis=1)
    if not y_ok[first]:
        raise ValueError(f"fNLLP: the outcome is missing at the first regressor date (row {first + 1}).")
    bad = np.flatnonzero(~y_ok[first:])
    y_end = (first + bad[0] - 1) if bad.size else n - 1          # last observed row (0-based)
    if y_end < n - 1 and y_ok[y_end + 1:].any() and y_end < last + H:
        raise ValueError(
            f"fNLLP: balanced = TRUE needs the outcome observed without gaps from row "
            f"{first + 1} onwards; it is missing at row {y_end + 2} and observed again later.")
    last_eff = min(last, y_end - H)
    if last_eff - first + 1 < 1:
        raise ValueError(f"fNLLP: balanced = TRUE reads the outcome {H} row(s) after each "
                         f"regressor date, but the outcome ends at row {y_end + 1}.")
    if last_eff < last:
        _msg(f"fNLLP: dropping regressor dates after row {last_eff + 1} so the outcome at "
             f"horizon {H} is observed.")
        keep = keep[keep <= last_eff]
        last = last_eff
    Ydf = data[lhs_vars].iloc[first: last + H + 1]
    pre = None
    if cumulative and first > 0:
        cand = data[lhs_vars].iloc[[first - 1]]
        if not np.isnan(num_mat(cand, lhs_vars)).any():
            pre = cand
    _msg(f"fNLLP: regressors fixed at rows {first + 1}-{last + 1} of `data` ({keep.size} "
         f"observations); outcomes read up to row {last + H + 1}.")
    return {"X": data[x_vars].iloc[keep], "Y": Ydf, "pre": pre}


def _fNLLP_design_names(type_, rhs_vars, shock, state, common):
    if type_ in ("sign", "cubic"):
        tr = ([f"max({shock}, 0)", f"min({shock}, 0)"] if type_ == "sign"
              else [shock, f"{shock}^3"])
        out = ["(Intercept)"]
        for v in rhs_vars:
            out += tr if v == shock else [v]
        return out
    common = common or []
    nc = ["(Intercept)"] + [v for v in rhs_vars if v not in common]
    return ([f"{state}:{v}" for v in nc] + [f"(1-{state}):{v}" for v in nc]
            + [v for v in rhs_vars if v in common])


class fNLLPResult(dict):
    """Result of :func:`fNLLP` (R class ``fNLLP``). ``irfs``/``irfs_se``
    (and the bands) are (H+1) x n_y x 2 arrays [horizon, outcome,
    component]; ``irfs_cov``, ``diff``, ``diff_se``, ``nobs`` DataFrames,
    horizons x outcomes (row index ``horizon``)."""

    def coef(self):
        return self["irfs"]

    def tidy(self, difference: bool = True) -> pd.DataFrame:
        return tidy_fNLLP(self, difference)

    def predict(self, size=1, state=None, conf=None) -> pd.DataFrame:
        return predict_fNLLP(self, size, state, conf)

    def __repr__(self) -> str:
        x = self
        lbl = {"state": "smooth state dependence",
               "sign": "sign asymmetry (positive / negative)",
               "cubic": "size nonlinearity (linear + cubic)"}[x["type"]]
        n = frame_values(x["nobs"])
        nobs = (str(int(n.flat[0])) if np.unique(n).size == 1 else
                f"{int(n.min())} to {int(n.max())} (varies by horizon"
                + (" and outcome)" if n.shape[1] > 1 else ")"))
        L = ["", "Nonlinear Local Projections (fNLLP)", "-" * 45,
             f"Original formula :  {x['formula_orig']}",
             f"Expanded formula :  {x['formula']}",
             f"Type             :  {lbl}", f"Shock            :  {x['shock']}"]
        if x["type"] == "state":
            c = x["components"]
            L.append(f"State            :  {x['state']} ({c[0]} = {x['state']}, {c[1]} = 1 - {x['state']})")
            L.append("Common terms     :  " + (", ".join(x["common"]) if x["common"] else "none"))
        L += ["Design columns   :  " + ", ".join(x["design_vars"]),
              f"Horizons         : 0 to {int(max(x['horizons']))}",
              "Sample           :  " + ("fixed regressor dates (balanced)" if x["balanced"]
                                         else "shrinks with the horizon"),
              f"Cumulative       :  {str(x['cumulative']).upper()}",
              "Confidence       :  " + ", ".join(s + "%" for s in _fLP_format_conf(x["conf"])),
              f"NW lags          : base = {x['nw_lags']} , offset = {x['nw_offset']} -> "
              f"effective at horizon h: max(base + h + {x['nw_offset']}, 0)"]
        if x["nw_prewhite"]:
            L.append("Prewhitening     :  VAR(1) (Andrews-Monahan)")
        L.append(f"Observations     :  {nobs}")
        for j, v in enumerate(x["lhs_vars"]):
            tab = {"horizon": x["horizons"], x["components"][0]: x["irfs"][:, j, 0],
                   x["components"][1]: x["irfs"][:, j, 1]}
            if x["type"] != "cubic":
                tab["difference"] = x["diff"][v].to_numpy()
                tab["t_diff"] = x["diff"][v].to_numpy() / x["diff_se"][v].to_numpy()
            else:
                tab["t_cubic"] = x["irfs"][:, j, 1] / x["irfs_se"][:, j, 1]
            tab = pd.DataFrame(tab).set_index("horizon").round(4)
            L += ["", f"Response of '{v}' (shock = '{x['shock']}'):", tab.to_string()]
        return "\n".join(L)


def fNLLP(formula: str, data: pd.DataFrame, horizons=12, shock: str | None = None,
          type: str = "state", state: str | None = None, common=None,
          regimes=("high", "low"), conf=90, nw_lags: int | None = None,
          nw_offset: int = 1, nw_prewhite: bool = False, balanced: bool = False,
          cumulative: bool = False, store_full: bool = False, n_threads: int = 0,
          macros: Mapping[str, Any] | None = None) -> fNLLPResult:
    """Nonlinear and state-dependent local projections. Same arguments and
    defaults as ``fNLLP()`` in R (``type`` is "state", "sign" or "cubic")."""
    env = _fLP_caller_env()
    if macros:
        env.update(macros)
    if type not in ("state", "sign", "cubic"):
        raise ValueError("fNLLP: 'type' should be one of \"state\", \"sign\", \"cubic\".")
    type_ = type
    if shock is None:
        raise ValueError("fNLLP: 'shock' is required. Pass the name of the impulse "
                         "variable, e.g. shock = \"mp_shock\".")
    if not isinstance(shock, str):
        raise ValueError("fNLLP: 'shock' must be a single character string.")
    H = _fLP_validate_horizon_max(horizons)
    conf = _fLP_validate_conf_vector(conf)
    data = as_frame(data, "fNLLP")
    for nm, v in (("balanced", balanced), ("cumulative", cumulative),
                  ("store_full", store_full), ("nw_prewhite", nw_prewhite)):
        if not isinstance(v, (bool, np.bool_)):
            raise ValueError(f"fNLLP: '{nm}' must be TRUE or FALSE.")

    regimes = list(regimes)
    if type_ == "state":
        if not isinstance(state, str):
            raise ValueError("fNLLP: type = \"state\" needs 'state', the name of a column of "
                             "`data` holding the regime weight in [0, 1].")
        if state not in data.columns:
            raise ValueError(f"fNLLP: state variable '{state}' not found in data.")
        if len(regimes) != 2 or regimes[0] == regimes[1]:
            raise ValueError("fNLLP: 'regimes' must be two distinct labels, for the weight "
                             "state and 1 - state, e.g. c(\"expansion\", \"recession\").")
    else:
        if state is not None:
            raise ValueError("fNLLP: 'state' is only used with type = \"state\".")
        if common is not None:
            raise ValueError("fNLLP: 'common' is only used with type = \"state\".")

    lhs_vars, rhs_vars, data, expanded = _fLP_parse(formula, data, env, "fNLLP")
    if shock not in rhs_vars:
        raise ValueError(f"fNLLP: shock variable '{shock}' not found on the RHS.\n"
                         f"  RHS terms: {', '.join(rhs_vars)}")
    shock_col = rhs_vars.index(shock)
    if type_ == "state" and state in rhs_vars:
        raise ValueError("fNLLP: the state variable cannot also be an RHS term; the "
                         "intercept is already split into state and 1 - state.")
    common_cols = []
    if common is not None:
        common = [common] if isinstance(common, str) else list(common)
        bad = [v for v in common if v not in rhs_vars]
        if bad:
            raise ValueError(f"fNLLP: 'common' term(s) not on the RHS: {', '.join(bad)}\n"
                             f"  RHS terms: {', '.join(rhs_vars)}")
        if shock in common:
            raise ValueError("fNLLP: the shock cannot be a common term.")
        common = list(dict.fromkeys(common))
        common_cols = [rhs_vars.index(v) for v in common]

    state_var = [state] if type_ == "state" else []
    needed = list(dict.fromkeys(lhs_vars + rhs_vars + state_var))
    miss = [v for v in needed if v not in data.columns]
    if miss:
        raise ValueError(f"fNLLP: the following variables are not in data: {', '.join(miss)}")

    x_vars = list(dict.fromkeys(rhs_vars + state_var))
    if balanced:
        samp = _fNLLP_balanced_sample(data, x_vars, lhs_vars, H, bool(cumulative))
    else:
        samp = _fLP_estimation_sample(data, x_vars, lhs_vars, H, bool(cumulative), "fNLLP")
    Xdf, Ydf = samp["X"], samp["Y"]
    non_num = [c for f in (Xdf, Ydf) for c in f.columns if not pd.api.types.is_numeric_dtype(f[c])]
    if non_num:
        raise ValueError("fNLLP: all model variables must be numeric. Non-numeric "
                         "variable(s): " + ", ".join(dict.fromkeys(non_num)))
    Y = num_mat(Ydf, lhs_vars)
    X = num_mat(Xdf, rhs_vars)
    state_v = np.zeros(0)
    if type_ == "state":
        state_v = np.ascontiguousarray(num_col(Xdf, state))
        if np.any((state_v < 0) | (state_v > 1)):
            raise ValueError(f"fNLLP: state variable '{state}' must lie in [0, 1].")
    Y_pre = None if samp["pre"] is None else num_mat(samp["pre"], lhs_vars)
    T_eff = X.shape[0]

    if nw_lags is None:
        nw_lags = int(math.floor(T_eff ** (1.0 / 3.0)))
    else:
        nw_lags = _fLP_validate_scalar_int(nw_lags, "nw_lags")
    nw_offset = _fLP_validate_scalar_int(nw_offset, "nw_offset", signed=True)
    n_threads = _fLP_validate_scalar_int(n_threads, "n_threads")

    design_vars = _fNLLP_design_names(type_, rhs_vars, shock, state, common)
    if balanced:
        min_obs = len(design_vars) + 1 + int(bool(cumulative) and Y_pre is None)
        if T_eff < min_obs:
            raise ValueError(f"fNLLP: not enough observations. The design has "
                             f"{len(design_vars)} columns and needs at least {min_obs} rows; "
                             f"have {T_eff}.")
    else:
        _fLP_check_nobs(_fLP_horizon_nobs(Y, Y_pre, T_eff, H, bool(cumulative)),
                        len(design_vars) + 1, lhs_vars, "fNLLP")

    res = _core.fNLLP_cpp(Y, X, H, shock_col, {"sign": 0, "cubic": 1, "state": 2}[type_],
                          state_v, common_cols=[int(c) for c in common_cols],
                          nw_lags_base=nw_lags, store_full=bool(store_full),
                          cumulative=bool(cumulative), balanced=bool(balanced),
                          n_threads=n_threads, nw_offset=nw_offset, verbose=False,
                          Y_pre=Y_pre, nw_prewhite=bool(nw_prewhite))

    components = {"state": regimes, "sign": ["positive", "negative"],
                  "cubic": ["linear", "cubic"]}[type_]
    h_seq = np.arange(H + 1)
    frame = lambda a: mat_frame(a, lhs_vars, "horizon", h_seq)   # noqa: E731

    irfs, se = np.asarray(res["irfs"]), np.asarray(res["irfs_se"])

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

    out = {"irfs": irfs, "irfs_se": se, "irfs_cov": frame(res["irfs_cov"]),
           "diff": frame(res["diff"]), "diff_se": frame(res["diff_se"]),
           "nobs": frame(np.asarray(res["nobs"]).astype(int)),
           "irfs_upper": upper, "irfs_lower": lower}
    if store_full:
        out["betas"] = {f"h{h}": mat_frame(b, lhs_vars, "term", design_vars)
                        for h, b in zip(h_seq, res["betas"])}
        out["ses"] = {f"h{h}": mat_frame(b, lhs_vars, "term", design_vars)
                      for h, b in zip(h_seq, res["ses"])}
    out.update(type=type_, components=components, lhs_vars=lhs_vars, rhs_vars=rhs_vars,
               design_vars=design_vars, shock=shock,
               state=state if type_ == "state" else None, common=common, horizons=h_seq,
               conf=conf, nw_lags=nw_lags, nw_offset=nw_offset,
               nw_prewhite=bool(nw_prewhite), balanced=bool(balanced),
               cumulative=bool(cumulative), store_full=bool(store_full),
               n_threads=n_threads, formula=expanded, formula_orig=formula)
    return fNLLPResult(out)


def tidy_fNLLP(x: fNLLPResult, difference: bool = True) -> pd.DataFrame:
    """R's tidy.fNLLP: one row per horizon, outcome and component."""
    h_seq = np.asarray(x["horizons"])
    ny = len(x["lhs_vars"])
    multi = isinstance(x["irfs_upper"], dict)
    keys = _fLP_format_conf(x["conf"])

    n = len(h_seq) * ny

    def block(comp, est, se):
        return pd.DataFrame({"horizon": np.tile(h_seq, ny),
                             "lhs": np.repeat(x["lhs_vars"], len(h_seq)),
                             "shock": [x["shock"]] * n, "component": [comp] * n,
                             "estimate": np.asarray(est, dtype=float).ravel(order="F"),
                             "se": np.asarray(se, dtype=float).ravel(order="F")})
    rows = [block(c, x["irfs"][:, :, k], x["irfs_se"][:, :, k])
            for k, c in enumerate(x["components"])]
    if difference and x["type"] != "cubic":
        rows.append(block("difference", frame_values(x["diff"]), frame_values(x["diff_se"])))
    out = pd.concat(rows, ignore_index=True)
    for i, cl in enumerate(x["conf"]):
        z = _core.qnorm(0.5 * (1 + cl / 100))
        lo_n, up_n = (("lower", "upper") if not multi
                      else (f"lower_{keys[i]}", f"upper_{keys[i]}"))
        out[lo_n] = out["estimate"] - z * out["se"]
        out[up_n] = out["estimate"] + z * out["se"]
    levels = list(dict.fromkeys(list(x["components"]) + ["difference"]))
    present = [lv for lv in levels if lv in set(out["component"])]
    out["component"] = pd.Categorical(out["component"], categories=present)
    return out


def predict_fNLLP(x: fNLLPResult, size=1, state=None, conf=None) -> pd.DataFrame:
    """R's predict.fNLLP: response to a shock of `size` (and state value)."""
    size = np.atleast_1d(np.asarray(size, dtype=float))
    if size.size == 0 or not np.all(np.isfinite(size)):
        raise ValueError("predict.fNLLP: 'size' must be finite numbers.")
    conf = x["conf"] if conf is None else _fLP_validate_conf_vector(conf)
    if x["type"] == "state":
        if state is None:
            raise ValueError("predict.fNLLP: type = \"state\" needs 'state', the value(s) of "
                             "the regime weight in [0, 1] at which to evaluate the response.")
        state = np.atleast_1d(np.asarray(state, dtype=float))
        if np.any(np.isnan(state)) or np.any((state < 0) | (state > 1)):
            raise ValueError("predict.fNLLP: 'state' must lie in [0, 1].")
        gs = np.tile(size, state.size)               # expand.grid: size fastest
        gst = np.repeat(state, size.size)
        a, b = gs * gst, gs * (1 - gst)
    else:
        if state is not None:
            raise ValueError("predict.fNLLP: 'state' is only used with type = \"state\".")
        gs, gst = size, None
        if x["type"] == "sign":
            a, b = np.maximum(size, 0), np.minimum(size, 0)
        else:
            a, b = size, size ** 3
    h_seq = np.asarray(x["horizons"])
    rows = []
    for j, v in enumerate(x["lhs_vars"]):
        c1, c2 = x["irfs"][:, j, 0], x["irfs"][:, j, 1]
        v11, v22 = x["irfs_se"][:, j, 0] ** 2, x["irfs_se"][:, j, 1] ** 2
        v12 = x["irfs_cov"][v].to_numpy()
        for g in range(gs.size):
            est = a[g] * c1 + b[g] * c2
            se = np.sqrt(np.maximum(a[g] ** 2 * v11 + b[g] ** 2 * v22 + 2 * a[g] * b[g] * v12, 0))
            k = len(h_seq)
            d = {"horizon": h_seq, "lhs": [v] * k, "shock": [x["shock"]] * k,
                 "size": np.full(k, gs[g])}
            if gst is not None:
                d["state"] = np.full(k, gst[g])
            d["estimate"], d["se"] = est, se
            for cl in conf:
                z = _core.qnorm(0.5 * (1 + cl / 100))
                nm = (("lower", "upper") if len(conf) == 1 else
                      (f"lower_{_fLP_format_conf([cl])[0]}", f"upper_{_fLP_format_conf([cl])[0]}"))
                d[nm[0]], d[nm[1]] = est - z * se, est + z * se
            rows.append(pd.DataFrame(d))
    return pd.concat(rows, ignore_index=True)
