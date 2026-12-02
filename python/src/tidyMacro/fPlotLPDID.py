"""fPlotLPDID.py — LP-DiD event-study plot. Python twin of fPlotLPDID() in
R/fLPDID.R, drawn with plotnine.

    tm.fPlotLPDID(res)                               one result
    tm.fPlotLPDID(**{"Spec A": a, "Spec B": b})      several, one facet each
"""

from __future__ import annotations

import sys

import numpy as np
import pandas as pd

from .fLPDID import is_fLPDID

__all__ = ["fPlotLPDID"]


def fPlotLPDID(*specs, title=None, xlab: str = "Event time", ylab: str = "Estimate",
               ncol: int = 2, scales: str = "free_y", ci: str = "ribbon", **named):
    """Event-time estimates with their confidence band (``ci="ribbon"``) or
    error bars (``ci="bars"``). Unnamed results are labelled "Spec 1",
    "Spec 2", ... (a single unnamed result: "LP-DiD")."""
    if ci not in ("ribbon", "bars"):
        raise ValueError("'arg' should be one of “ribbon”, “bars”")
    if scales not in ("fixed", "free", "free_x", "free_y"):
        raise ValueError('fPlotLPDID: \'scales\' must be one of "fixed", "free", '
                         '"free_x", "free_y".')
    # backward compatibility: one plain list/dict of results is unwrapped
    if len(specs) == 1 and not named and isinstance(specs[0], (list, tuple, dict)):
        if isinstance(specs[0], dict):
            named, specs = dict(specs[0]), ()
        else:
            specs = tuple(specs[0])
    items = [("", s) for s in specs] + list(named.items())
    if not items:
        raise ValueError("Provide at least one fLPDID result.")
    if not all(is_fLPDID(s) for _, s in items):
        raise ValueError("All inputs must be fLPDID results.")
    nm = [n if n else f"Spec {i + 1}" for i, (n, _) in enumerate(items)]
    if len(items) == 1 and nm[0] == "Spec 1":
        nm[0] = "LP-DiD"

    df = pd.concat([pd.DataFrame(s).assign(spec=n) for n, (_, s) in zip(nm, items)],
                   ignore_index=True)
    df["spec"] = pd.Categorical(df["spec"], categories=list(dict.fromkeys(nm)))
    bad = ~np.isfinite(df["estimate"].to_numpy(dtype=float))
    if bad.any():
        print(f"fPlotLPDID: dropping {int(bad.sum())} horizon(s) that could not be estimated.",
              file=sys.stderr)
        df = df.loc[~bad]
    for col in ("nobs", "nclust", "ndrop"):          # plotnine wants plain dtypes
        df[col] = df[col].astype(float)

    import plotnine as p9

    col = "#2C6E91"
    p = (p9.ggplot(df, p9.aes(x="event_time", y="estimate"))
         + p9.geom_hline(yintercept=0, colour="grey", size=0.3)
         + p9.geom_vline(xintercept=-0.5, colour="lightgrey", linetype="dashed", size=0.3))
    if ci == "ribbon":
        p = (p + p9.geom_ribbon(p9.aes(ymin="conf_low", ymax="conf_high"), alpha=0.15,
                                fill=col)
             + p9.geom_line(colour=col, size=0.6)
             + p9.geom_point(colour=col, size=1))
    else:
        p = (p + p9.geom_errorbar(p9.aes(ymin="conf_low", ymax="conf_high"), width=0.35,
                                  colour=col, size=0.4)
             + p9.geom_point(colour=col, size=1.4))
    p = p + p9.labs(title=title or "", x=xlab, y=ylab)
    if len(items) > 1:
        p = p + p9.facet_wrap("spec", ncol=ncol, scales=scales)
    return p
