"""fPlotNLLP.py — nonlinear / state-dependent LP responses. Python twin of
R/fPlotNLLP.R, drawn with plotnine.

    fPlotNLLP(fit)                        one fit, one panel per LHS variable
    fPlotNLLP(fit_gdp, fit_p, fit_ffr)    several fits side by side

    what="components": both shock coefficients, one colour each
    what="difference": c1 - c2 with its HAC band (state and sign only)
"""

from __future__ import annotations

import math

import numpy as np
import pandas as pd

from .fLP import _fLP_format_conf
from .fNLLP import fNLLPResult, tidy_fNLLP

__all__ = ["fPlotNLLP"]


def fPlotNLLP(*fits, variables=None, what: str = "components", scale=1,
              return_data: bool = False, colors=("#910048", "#407EC9"),
              ribbon_alpha: float = 0.2, zero_line_color: str = "#707372",
              facet_scales: str = "free_y", facet_ncol=None):
    """Plot one or more :func:`tidyMacro.fNLLP` fits. Same arguments as R;
    ``return_data=True`` gives the plotted table (variable, component,
    horizon, [conf,] point, lower, upper)."""
    if not fits or not all(isinstance(f, fNLLPResult) for f in fits):
        raise ValueError("fPlotNLLP: pass one or more objects returned by fNLLP().")
    if what not in ("components", "difference"):
        raise ValueError("'arg' should be one of “components”, “difference”")
    x = fits[0]
    for f in fits[1:]:
        if (f["type"] != x["type"] or list(f["components"]) != list(x["components"])
                or list(f["conf"]) != list(x["conf"])):
            raise ValueError("fPlotNLLP: all fits must have the same type, components and conf.")
    if what == "difference" and x["type"] == "cubic":
        raise ValueError("fPlotNLLP: type = \"cubic\" has no difference; plot the components "
                         "or use predict() for responses to shocks of given sizes.")
    if (isinstance(scale, bool) or not isinstance(scale, (int, float, np.integer, np.floating))
            or not math.isfinite(scale)):
        raise ValueError("fPlotNLLP: 'scale' must be a finite numeric scalar.")

    all_vars = [v for f in fits for v in f["lhs_vars"]]
    if len(set(all_vars)) != len(all_vars):
        raise ValueError("fPlotNLLP: the same LHS variable appears in more than one fit.")
    varnames = all_vars
    if variables is not None:
        variables = [variables] if isinstance(variables, str) else list(variables)
        miss = [v for v in variables if v not in varnames]
        if miss:
            raise ValueError(f"fPlotNLLP: variable(s) not found in the fit(s): {', '.join(miss)}")
        varnames = variables
    if facet_ncol is None:
        facet_ncol = len(varnames) if len(varnames) <= 4 else math.ceil(math.sqrt(len(varnames)))

    td = pd.concat([tidy_fNLLP(f, difference=(what == "difference")) for f in fits],
                   ignore_index=True)
    td = td[td["lhs"].isin(varnames)]
    td = td[(td["component"] == "difference") if what == "difference"
            else (td["component"] != "difference")].reset_index(drop=True)
    td["component"] = td["component"].cat.remove_unused_categories()

    keys = _fLP_format_conf(x["conf"])
    multi = len(keys) > 1
    parts = []
    for k in keys:
        lo = td[f"lower_{k}" if multi else "lower"].to_numpy() * scale
        up = td[f"upper_{k}" if multi else "upper"].to_numpy() * scale
        parts.append(pd.DataFrame({
            "variable": pd.Categorical(td["lhs"], categories=varnames),
            "component": td["component"],
            "horizon": td["horizon"].to_numpy(),
            "conf": float(k),
            "point": td["estimate"].to_numpy() * scale,
            "lower": np.fmin(lo, up),              # a negative scale flips the band
            "upper": np.fmax(lo, up),
        }))
    data = pd.concat(parts, ignore_index=True)
    if return_data:
        return data if multi else data.drop(columns="conf")

    import plotnine as p9

    comp_levels = list(data["component"].cat.categories)
    pal = dict(zip(comp_levels, [colors[i % len(colors)] for i in range(len(comp_levels))]))
    p = p9.ggplot(data, p9.aes(x="horizon"))
    for k in keys:
        p = p + p9.geom_ribbon(data=data[data["conf"] == float(k)],
                               mapping=p9.aes(ymin="lower", ymax="upper", fill="component"),
                               alpha=ribbon_alpha)
    return (p
            + p9.geom_line(data=data[data["conf"] == float(keys[0])],
                           mapping=p9.aes(y="point", color="component"), size=0.8)
            + p9.geom_hline(yintercept=0, color=zero_line_color, linetype="dashed", size=0.6)
            + p9.scale_color_manual(values=pal)
            + p9.scale_fill_manual(values=pal)
            + p9.facet_wrap("variable", scales=facet_scales, ncol=facet_ncol)
            + p9.labs(x="Horizon", y="", color="", fill="")
            + p9.theme(legend_position="none" if what == "difference" else "bottom"))
