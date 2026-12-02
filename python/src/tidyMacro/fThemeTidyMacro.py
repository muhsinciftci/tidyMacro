"""fThemeTidyMacro.py — Python twin of fThemeTidyMacro() (R/fThemeTidyMacro.R)."""

from __future__ import annotations

__all__ = ["fThemeTidyMacro"]


def _fThemeTidyMacro_family() -> dict:
    """{"family": "Palatino"} when matplotlib has it (as in R), else {} so the
    default font is used without font warnings."""
    try:
        from matplotlib import font_manager
        names = {f.name for f in font_manager.fontManager.ttflist}
        return {"family": "Palatino"} if "Palatino" in names else {}
    except Exception:  # pragma: no cover
        return {}


def fThemeTidyMacro(base_size: float = 14):
    """The tidyMacro plot theme (theme_bw with light grid, facet strips on a
    pale background and the legend at the bottom), for plotnine."""
    import plotnine as p9

    fam = _fThemeTidyMacro_family()
    return p9.theme_bw(base_size=base_size) + p9.theme(
        plot_title=p9.element_text(ha="center", size=base_size * 1.5, **fam),
        axis_title=p9.element_text(**fam, size=base_size),
        axis_line=p9.element_line(color="black", size=0.35),
        axis_text=p9.element_text(**fam, size=base_size),
        strip_text=p9.element_text(ha="center", color="black", size=base_size),
        strip_background=p9.element_rect(fill="#FAFAFA", color="none"),
        panel_border=p9.element_blank(),
        panel_grid_major=p9.element_line(size=0.3, color="#E5E5E5"),
        panel_grid_minor=p9.element_blank(),
        legend_title=p9.element_blank(),
        legend_position="bottom",
    )
