"""TAKTIP diagram for continental rift and plateau basalts."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Any, Dict, Optional, Sequence, Union

from ._common import _arrays_to_frame, _check_unique, _finite, _options, _widen
from .scatter import scatter

# Chandrasekharam and Parthasarthy (1978, fig. 2, p. 220), as tabulated by
# Rickwood (1989, section 3.2, p. 256) and illustrated in fig. 7 (p. 257).
# Coordinates are (TiO2/P2O5, K2O/(Na2O+K2O)), with no extrapolation.
_BOUNDARY = ((1.2, 0.245), (2, 0.235), (4, 0.21), (6, 0.2), (8, 0.195),
             (10, 0.25), (12, 0.325), (13.6, 0.40))
_OXIDES = ("TiO2", "P2O5", "K2O", "Na2O")
_XLABEL = r"$\mathrm{TiO_2/P_2O_5}$ (wt% ratio)"
_YLABEL = r"$\mathrm{K_2O/(Na_2O+K_2O)}$ (wt% ratio)"
_TITLE = "TAKTIP diagram (Chandrasekharam and Parthasarthy, 1978)"
_XLIM = (0, 15)


def taktip_diagram(fmt: Optional[Dict[str, Any]] = None,
                   ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the TAKTIP diagram with the published discriminant points joined by lines.

    The empirical line stops at the first and last points from Rickwood (1989).
    The arrow is qualitative and follows Solyom et al. (1985, fig. 4).

    Args:
        fmt: Overrides for 'title' and 'show' (False). It is not modified.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the diagram.
    """
    fmt_default = {"title": _TITLE, "show": False}
    fmt = _options("fmt", fmt_default, fmt)
    if ax is None:
        _, ax = plt.subplots(figsize=(8, 5))
    ax.plot(*zip(*_BOUNDARY), color="0.25", zorder=1)
    ax.text(7.5, 0.62, "Plateau Volcanics", ha="center", va="center")
    ax.text(7.5, 0.10, "Rift Volcanics", ha="center", va="center")
    ax.annotate("Towards Spreading Axis", xy=(12.5, 0.12), xytext=(10.6, 0.48),
                ha="right", fontsize=8, color="0.35",
                arrowprops={"arrowstyle": "->", "color": "0.35"}, zorder=1)
    ax.set(xscale="linear", yscale="linear", xlim=_XLIM, ylim=(0, 1),
           xlabel=_XLABEL, ylabel=_YLABEL, title=fmt["title"])
    if fmt["show"]:
        plt.show()
    return ax


def taktip(data: Union[pd.DataFrame, Sequence[np.ndarray]],
           fmt: Optional[Dict[str, Any]] = None,
           opt: Optional[Dict[str, Any]] = None,
           ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot continental basalts on the TAKTIP diagram.

    Developed using Deccan Trap volcanics and later applied to Scandinavian
    dykes (Rickwood, 1989, section 3.2). Use it for comparison of continental
    suites, not as a general tectonic classifier. Check for alkali mobility
    before interpreting the ratios. The function does not screen for alteration
    or establish a tectonic setting.

    Args:
        data: DataFrame with 'TiO2', 'P2O5', 'K2O', 'Na2O' in wt%, or a list or
            tuple of four 1D arrays in that order. Ratios are not multiplied by
            100. The input is not modified.
        fmt: Overrides for 'title', 'groupby', 'marker', 'linestyle', 'ms',
            'legend', 'grid' and 'show' (True). It is not modified.
        opt: Overrides for 'dropna' (True). Unplottable samples (missing or
            non-finite values, negative oxides, or zero denominators) are kept as
            NaN gaps if False. It is not modified.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the plot. The x-axis can extend beyond the original
        frame to show samples, but the discriminant line is never extended.

    Raises:
        TypeError: If data is neither a DataFrame nor a four-item list or tuple.
        ValueError: If a required column is missing, a column used is repeated,
            or arrays are not 1D with equal lengths.
    """
    fmt_default = {"title": _TITLE, "groupby": None, "marker": "o", "linestyle": "",
                   "ms": 6, "legend": True, "grid": False, "show": True}
    opt_default = {"dropna": True}
    fmt = _options("fmt", fmt_default, fmt)
    opt = _options("opt", opt_default, opt)
    oxides = list(_OXIDES)
    groupby = fmt["groupby"]
    if isinstance(data, pd.DataFrame):
        absent = [col for col in oxides if col not in data.columns]
        if absent:
            raise ValueError(f"Required columns not found: {', '.join(absent)}")
        _check_unique(data, oxides + [groupby])
        values = _finite(data[oxides]).reset_index(drop=True)
    elif isinstance(data, (list, tuple)) and len(data) == len(oxides):
        values = _arrays_to_frame(oxides, data)
    else:
        raise TypeError(f"data must be a DataFrame or a sequence [{', '.join(oxides)}]")

    missing = values.isna().any(axis=1)
    negative = ~missing & values.lt(0).any(axis=1)
    zero = ~missing & ~negative & (
        values["P2O5"].eq(0) | values[["K2O", "Na2O"]].eq(0).all(axis=1)
    )
    valid = values.mask(missing | negative | zero)
    # Use internal names that cannot collide with the chosen grouping column.
    x_col = "TiO2/P2O5" if groupby != "TiO2/P2O5" else "_taktip_x"
    y_col = "K2O/(Na2O+K2O)" if groupby != "K2O/(Na2O+K2O)" else "_taktip_y"
    with np.errstate(over="ignore"):
        x = valid["TiO2"] / valid["P2O5"]
    overflow = np.isinf(x)
    # Scale both alkalis together to avoid overflow in their sum.
    alkalis = valid[["K2O", "Na2O"]]
    scaled = alkalis.div(alkalis.max(axis=1), axis=0)
    y = scaled["K2O"] / (scaled["K2O"] + scaled["Na2O"])
    plot_data = pd.DataFrame({x_col: x, y_col: y}).mask(overflow)
    unusable = missing | negative | zero | overflow
    if unusable.any():
        action = "removed" if opt["dropna"] else "kept as NaN gaps"
        causes = (f"{missing.sum()} missing or non-finite, {negative.sum()} with "
                  f"negative oxides, {zero.sum()} with zero denominators")
        if overflow.any():
            causes += f", {overflow.sum()} with non-finite ratios"
        print(f"{unusable.sum()} samples out of {len(values)} {action}: {causes}.")
    if isinstance(data, pd.DataFrame) and groupby is not None and groupby in data.columns:
        plot_data[groupby] = data[groupby].reset_index(drop=True)
        ungrouped = (plot_data[groupby].isna() & ~unusable).sum()
        if ungrouped:
            print(f"{ungrouped} otherwise plottable samples have no '{groupby}' "
                  "group and are not drawn.")

    ax = taktip_diagram(fmt={"title": fmt["title"]}, ax=ax)
    scatter(plot_data, x_col, y_col, fmt={**fmt, "show": False},
            opt={"dropna": opt["dropna"], "report": False}, ax=ax)
    positions = plot_data if groupby not in plot_data.columns else (
        plot_data.loc[plot_data[groupby].notna()]
    )
    x_values = positions[x_col].dropna().to_numpy()
    if x_values.size:
        ax.set_xlim(_widen(_XLIM, x_values))
    ax.set(xlabel=_XLABEL, ylabel=_YLABEL)
    if fmt["show"]:
        plt.show()
    return ax
