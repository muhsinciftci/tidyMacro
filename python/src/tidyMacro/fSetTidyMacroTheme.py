"""fSetTidyMacroTheme.py — Python twin of R/fSetTidyMacroTheme.R: the
tidyMacro palette, discrete colour scales and a session-wide theme."""

from __future__ import annotations

import warnings

from .fThemeTidyMacro import fThemeTidyMacro

__all__ = ["tidyMacro_colors", "tidyMacro_pal", "scale_color_tidyMacro",
           "scale_colour_tidyMacro", "scale_fill_tidyMacro", "fSetTidyMacroTheme"]

tidyMacro_colors = [
    "#910048", "#E5E5E5", "#407EC9", "#FF8200", "#707372", "#00B0B9", "#001E60",
    "#78BE20", "#8031A7", "#658D1B", "#F2A900", "#E35205", "#DA291C", "#231F20",
    "#009CDE",
]


def tidyMacro_pal(palette=None, discrete: bool = True, reverse: bool = False):
    """Function n -> first n tidyMacro colours (recycled with a warning)."""
    pal = list(palette or tidyMacro_colors)
    if reverse:
        pal = pal[::-1]

    def f(n: int):
        if n > len(pal):
            warnings.warn("Number of groups exceeds available colors. Colors will be recycled.")
            return [pal[i % len(pal)] for i in range(n)]
        return pal[:n]
    return f


def scale_color_tidyMacro(palette=None, discrete: bool = True, reverse: bool = False, **kw):
    import plotnine as p9
    pal = list(palette or tidyMacro_colors)
    return p9.scale_color_manual(values=pal[::-1] if reverse else pal, **kw)


scale_colour_tidyMacro = scale_color_tidyMacro


def scale_fill_tidyMacro(palette=None, discrete: bool = True, reverse: bool = False, **kw):
    import plotnine as p9
    pal = list(palette or tidyMacro_colors)
    return p9.scale_fill_manual(values=pal[::-1] if reverse else pal, **kw)


def fSetTidyMacroTheme(base_size: float = 14) -> None:
    """Make the tidyMacro theme the plotnine default for this session."""
    import plotnine as p9
    p9.theme_set(fThemeTidyMacro(base_size=base_size))
    print("tidyMacro theme and color scales set as default for this session.")
