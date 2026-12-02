"""fPlotHistDec.py — historical decomposition as stacked areas. Python twin
of R/fPlotHistDec.R, drawn with plotnine.

    hd = {"GDP": tm.fHistDec(y, v, S, 1)["histdec"],
          "Prices": tm.fHistDec(y, v, S, 2)["histdec"]}
    tm.fPlotHistDec(hd, shock=2, shockname="Demand", dates=dates, p=2)
"""

from __future__ import annotations

import numpy as np
import pandas as pd

__all__ = ["fPlotHistDec"]


def fPlotHistDec(histdec_list, shock: int, shockname: str, shocknames=None, dates=None,
                 p: int = 0, return_data: bool = False, facet_ncol: int = 2,
                 facet_scales: str = "free", shock_fill: str = "#407EC9",
                 other_fills="#E87722", total_color: str = "#1a1a1a",
                 total_linewidth: float = 0.8, area_alpha: float = 1):
    """Contribution of shock ``shock`` (1-based) to each variable, with the
    other shocks collapsed into "Residual" (or one area each when
    ``shocknames`` is given) and the total as a line. ``histdec_list``: a
    dict of (T-p) x N matrices (``fHistDec()["histdec"]``), one per
    variable; ``dates`` of length T-p, or T with ``p`` lags dropped.
    Same arguments as R; ``return_data=True`` gives the wide table."""
    if facet_scales not in ("free", "free_y", "free_x", "fixed"):
        raise ValueError("'arg' should be one of “free”, “free_y”, "
                         "“free_x”, “fixed”")
    if isinstance(histdec_list, (list, tuple)):
        histdec_list = {f"Var{i + 1}": m for i, m in enumerate(histdec_list)}
    if not isinstance(histdec_list, dict) or len(histdec_list) == 0:
        raise ValueError("histdec_list must be a non-empty named list of (T-p) x N matrices")
    mats = {str(k): np.atleast_2d(np.asarray(v, dtype=float)) for k, v in histdec_list.items()}
    first = next(iter(mats.values()))
    T_eff, N = first.shape
    for nm, m in mats.items():
        if m.shape != (T_eff, N):
            raise ValueError(f"All matrices must be {T_eff} x {N}; '{nm}' is "
                             f"{m.shape[0]} x {m.shape[1]}")
    if shock < 1 or shock > N:
        raise ValueError(f"shock must be between 1 and {N}")
    if shocknames is not None:
        shocknames = [str(s) for s in shocknames]
        if len(shocknames) != N:
            raise ValueError(f"shocknames must have length {N} (one per shock)")

    if dates is None:
        date_vec = np.arange(1, T_eff + 1)
    else:
        dates = pd.Series(dates).reset_index(drop=True)
        if len(dates) == T_eff:
            date_vec = dates
        elif len(dates) == T_eff + p:
            date_vec = dates.iloc[p:].reset_index(drop=True)
        else:
            raise ValueError(f"dates length ({len(dates)}) must equal nrow(histdec) ({T_eff}) "
                             f"or nrow(histdec)+p ({T_eff + p})")

    var_names = list(mats)
    other = [s for s in range(N) if s != shock - 1]
    parts = []
    for nm, hd in mats.items():
        row = {"date": date_vec, "variable": [nm] * T_eff}
        if shocknames is not None:
            for s in range(N):
                row[shocknames[s]] = hd[:, s]
        else:
            row[shockname] = hd[:, shock - 1]
            row["Residual"] = hd[:, other].sum(axis=1)
        row["Total"] = hd.sum(axis=1)
        parts.append(pd.DataFrame(row))
    wide = pd.concat(parts, ignore_index=True)
    wide["variable"] = pd.Categorical(wide["variable"], categories=var_names)
    if return_data:
        return wide

    import plotnine as p9

    if shocknames is not None:
        other_labels = [shocknames[s] for s in other]
        fills = list(np.atleast_1d(other_fills))
        fill_map = {lab: fills[i % len(fills)] for i, lab in enumerate(other_labels)}
        stack_cols = other_labels + [shockname]
    else:
        fill_map = {"Residual": list(np.atleast_1d(other_fills))[0]}
        stack_cols = ["Residual", shockname]
    fill_map[shockname] = shock_fill

    long = wide.melt(id_vars=["date", "variable"], value_vars=stack_cols,
                     var_name="series", value_name="value")
    long["series"] = pd.Categorical(long["series"], categories=stack_cols)

    return (p9.ggplot(long, p9.aes(x="date"))
            + p9.geom_area(p9.aes(y="value", fill="series"), position="stack",
                           alpha=area_alpha)
            + p9.geom_line(data=wide, mapping=p9.aes(y="Total", color='"Total"'),
                           size=total_linewidth)
            + p9.facet_wrap("variable", scales=facet_scales, ncol=facet_ncol)
            + p9.scale_fill_manual(values=fill_map)
            + p9.scale_color_manual(values={"Total": total_color})
            + p9.labs(x="", y="", fill="", color=""))
