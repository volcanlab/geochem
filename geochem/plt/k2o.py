"""K2O-SiO2 diagram for the subdivision of subalkaline volcanic rocks."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Union, Optional, Any, Dict, Sequence

from .scatter import scatter
from ..parameters import getnames_major
from ..utils import closure

# All boundaries are (SiO2, K2O) pairs in wt%, from the highest to the lowest K2O.
# They are not extended beyond the published points.

# Peccerillo and Taylor (1976), as listed by Rickwood (1989, table 2). The K2O
# value of 1.5 at SiO2 = 52 replaces the misprint (1.3) of the original article.
PECCERILLO_LINES = (
    ((48, 1.6), (52, 2.4), (56, 3.2), (63, 4.0)),
    ((48, 1.2), (52, 1.5), (56, 1.8), (63, 2.4), (70, 3.0)),
    ((48, 0.3), (52, 0.5), (56, 0.7), (63, 1.0), (70, 1.3), (78, 1.6)),
)

# Le Maitre et al. (1989), as listed by Rollinson (1993, caption of fig. 3.5).
# The caption gives only SiO2 = 48 for the vertical line; its extent
# (K2O = 0 to 2.9) was read from the figure.
LEMAITRE_LINES = (
    ((48, 1.2), (68, 3.1)),
    ((48, 0.3), (68, 1.2)),
    ((48, 0.0), (48, 2.9)),
)

# Rickwood (1989): bands that enclose the boundaries of several authors, as
# (upper edge, lower edge).
RICKWOOD_BANDS = (
    (((45, 1.38), (48, 1.7), (56, 3.3), (63, 4.2), (70, 5.1)),
     ((45, 1.37), (48, 1.6), (56, 2.98), (63, 3.87), (70, 4.61))),
    (((45, 0.98), (49, 1.28), (52, 1.5), (63, 2.48), (70, 3.1), (75, 3.43)),
     ((45, 0.92), (49, 1.1), (52, 1.35), (63, 2.32), (70, 2.86), (75, 3.25))),
    (((45, 0.2), (48, 0.41), (61, 0.97), (70, 1.38), (75, 1.51)),
     ((45, 0.15), (48, 0.3), (61, 0.8), (70, 1.23), (75, 1.44))),
)

# Center of the field names (SiO2, K2O, name)
_SERIES_LABELS = (
    (54, 4.2, "Shoshonitic"),
    (60.6, 2.94, "High-K\ncalc-alkaline"),
    (67, 1.85, "Calc-alkaline"),
    (67, 0.5, "Tholeiitic"),
)
_LEMAITRE_LABELS = (
    (57, 3.2, "High-K"),
    (64, 1.65, "Medium-K"),
    (64, 0.4, "Low-K"),
)

_SCHEMES = {
    "peccerillo": {
        "title": "K$_2$O-SiO$_2$ diagram (Peccerillo and Taylor, 1976)",
        "lines": PECCERILLO_LINES, "bands": (), "labels": _SERIES_LABELS,
    },
    "lemaitre": {
        "title": "K$_2$O-SiO$_2$ diagram (Le Maitre et al., 1989)",
        "lines": LEMAITRE_LINES, "bands": (), "labels": _LEMAITRE_LABELS,
    },
    "rickwood": {
        "title": "K$_2$O-SiO$_2$ diagram (Rickwood, 1989)",
        "lines": (), "bands": RICKWOOD_BANDS, "labels": _SERIES_LABELS,
    },
}

# TiO2, MnO and P2O5 are minor: a sample can be normalized without them.
_CLOSURE_REQUIRED = ("SiO2", "Al2O3", "FeOT", "MgO", "CaO", "Na2O", "K2O")


def _set_axis_labels(ax: plt.Axes) -> None:
    """Write the axis labels of the diagram."""
    ax.set_xlabel("SiO$_2$ (wt%)")
    ax.set_ylabel("K$_2$O (wt%)")


def _widen(limits: Sequence[float], values: np.ndarray) -> Sequence[float]:
    """Return the axis limits, extended only where values fall outside them."""
    low, high = limits
    margin = 0.03 * (high - low)
    if values.min() < low:
        low = values.min() - margin
    if values.max() > high:
        high = values.max() + margin
    return low, high


def _normalize(data: pd.DataFrame) -> pd.DataFrame:
    """Return SiO2 and K2O after closing the major oxides to 100 wt%."""
    missing = [col for col in _CLOSURE_REQUIRED if col not in data.columns]
    if missing:
        print("Plotting without normalizing to 100 wt%. "
              f"Columns not found: {', '.join(missing)}.")
        return data[["SiO2", "K2O"]].astype(float)

    oxides = [col for col in getnames_major() if col in data.columns]
    major = data[oxides].astype(float)
    incomplete = major[list(_CLOSURE_REQUIRED)].isnull().any(axis=1)
    if incomplete.any():
        print(f"{incomplete.sum()} samples out of {len(major)} cannot be normalized "
              "to 100 wt% and are not plotted: they lack one or more of "
              f"{', '.join(_CLOSURE_REQUIRED)}.")
    # The rows are kept, as NaN, so that scatter still knows every group.
    return closure(major, 100)[["SiO2", "K2O"]].mask(incomplete)


def k2o_diagram(scheme: str = "peccerillo",
                fmt: Optional[Dict[str, Any]] = None,
                ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the fields of the K2O-SiO2 diagram, without data.

    Args:
        scheme: Source of the boundaries (SiO2 and K2O in wt%):
            'peccerillo': lines of Peccerillo and Taylor (1976), with the values
                listed by Rickwood (1989). Fields: Shoshonitic, High-K
                calc-alkaline, Calc-alkaline and Tholeiitic.
            'lemaitre': lines of Le Maitre et al. (1989), with the values listed
                by Rollinson (1993). Fields: High-K, Medium-K and Low-K, for
                SiO2 above 48 wt% (vertical line).
            'rickwood': shaded bands of Rickwood (1989), which enclose the
                boundaries of several authors. Same fields as 'peccerillo'; the
                series of a sample inside a band depends on the author.
        fmt: Overrides for 'title' and 'show' (False by default). It is not
            modified.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the diagram. The boundaries are drawn only between
        the published points.

    Raises:
        ValueError: If scheme is unknown.
    """
    if scheme not in _SCHEMES:
        raise ValueError(
            f"Unknown scheme '{scheme}'. Expected one of: {', '.join(_SCHEMES)}"
        )
    parts = _SCHEMES[scheme]
    fmt_default = {"title": parts["title"], "show": False}
    fmt = {**fmt_default, **(fmt or {})}

    if ax is None:
        _, ax = plt.subplots()

    for line in parts["lines"]:
        x, y = zip(*line)
        ax.plot(x, y, "-k")
    for upper, lower in parts["bands"]:
        x, y = zip(*(upper + lower[::-1]))
        ax.fill(x, y, facecolor="0.8", edgecolor="0.5", linewidth=0.8)
    for x, y, name in parts["labels"]:
        ax.text(x, y, name, fontsize=7, ha="center", va="center", clip_on=True)

    ax.set_xlim(45, 80)
    ax.set_ylim(0, 6)
    _set_axis_labels(ax)
    ax.set_title(fmt["title"])

    if fmt["show"]:
        plt.show()
    return ax


def K2O_SiO2(data: Union[pd.DataFrame, Sequence[np.ndarray]],
             scheme: str = "peccerillo",
             fmt: Optional[Dict[str, Any]] = None,
             opt: Optional[Dict[str, Any]] = None,
             ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot samples on the K2O-SiO2 diagram.

    Args:
        data: DataFrame with numeric 'SiO2' and 'K2O' columns (wt%), or a
            sequence of two 1D arrays [SiO2, K2O]. It is not modified.
        scheme: 'peccerillo', 'lemaitre' or 'rickwood' (see k2o_diagram).
        fmt: Overrides for 'title', 'groupby', 'marker', 'linestyle', 'ms',
            'legend' and 'show' (True by default). It is not modified.
        opt: Overrides for the data processing. It is not modified.
            'closure' (True): normalize the major oxides of a DataFrame to 100
                wt%. It needs SiO2, Al2O3, FeOT, MgO, CaO, Na2O and K2O; samples
                that lack any of them are not plotted. TiO2, MnO and P2O5 are
                included when present. If a needed column does not exist, the
                values are plotted without normalizing. Arrays are never
                normalized.
            'dropna' (True): drop samples without SiO2 or K2O.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the plot. The axes cover SiO2 = 45-80 and K2O = 0-6
        wt%, and are extended if any sample falls outside.

    Raises:
        TypeError: If data is neither a DataFrame nor a two-item sequence.
        ValueError: If 'SiO2' or 'K2O' is missing, if fmt['groupby'] is one of
            them, or if scheme is unknown.
    """
    fmt_default = {"groupby": None, "marker": "o", "linestyle": "", "ms": 6,
                   "legend": True, "show": True}
    opt_default = {"closure": True, "dropna": True}
    fmt = {**fmt_default, **(fmt or {})}
    opt = {**opt_default, **(opt or {})}

    groupby = fmt["groupby"]
    if groupby in ("SiO2", "K2O"):
        raise ValueError(f"fmt['groupby'] cannot be '{groupby}': it is an axis of "
                         "the diagram. Use another column to group the samples.")

    if isinstance(data, pd.DataFrame):
        missing = [col for col in ("SiO2", "K2O") if col not in data.columns]
        if missing:
            raise ValueError(f"Required columns not found: {', '.join(missing)}")
        if opt["closure"]:
            plot_data = _normalize(data)
        else:
            plot_data = data[["SiO2", "K2O"]].astype(float)
        if groupby is not None and groupby in data.columns:
            plot_data[groupby] = data[groupby]
            ungrouped = data[groupby].isnull().sum()
            if ungrouped > 0:
                print(f"{ungrouped} samples out of {len(data)} have no '{groupby}' "
                      "value and are not plotted.")
    elif isinstance(data, (list, tuple)) and len(data) == 2:
        plot_data = pd.DataFrame({
            "SiO2": np.asarray(data[0], dtype=float),
            "K2O": np.asarray(data[1], dtype=float),
        })
    else:
        raise TypeError("data must be a DataFrame or a sequence [SiO2, K2O]")

    fmt_diagram = {"title": fmt["title"]} if "title" in fmt else {}
    ax = k2o_diagram(scheme, fmt=fmt_diagram, ax=ax)

    # scatter writes its own title and axis labels
    scatter(plot_data, "SiO2", "K2O",
            fmt={**fmt, "title": ax.get_title(), "show": False},
            opt={"dropna": opt["dropna"]}, ax=ax)
    _set_axis_labels(ax)

    # Only the samples drawn: with both values and, when grouping, with a group
    points = plot_data.dropna()
    if len(points) > 0:
        ax.set_xlim(_widen(ax.get_xlim(), points["SiO2"].to_numpy()))
        ax.set_ylim(_widen(ax.get_ylim(), points["K2O"].to_numpy()))

    if fmt["show"]:
        plt.show()
    return ax
