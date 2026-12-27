"""FeO*/MgO-SiO2 diagram: tholeiitic and calc-alkaline series."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Union, Optional, Any, Dict, Sequence

from ._common import (_arrays_to_frame, _check_unique, _find_negative, _finite,
                      _normalize_major, _options, _report_missing,
                      _warn_incomplete_closure, _widen)
from .scatter import scatter

# All points are (SiO2 in wt%, FeO*/MgO). Miyashiro (1974, p. 325) defines the
# boundary with the points (46, 0.5) and (62, 3.0), and with the equation
# SiO2 = 6.4 FeO*/MgO + 42.8. Rickwood (1989, p. 255) writes the same line as
# FeO*/MgO = 0.15625 SiO2 - 6.6875.

# Range in which a single analysis can be classified: 2.0 < FeO*/MgO < 5.0
# (Miyashiro, 1974, p. 326). End points listed by Rickwood (1989, fig. 5).
MIYASHIRO_LINE = ((55.6, 2.0), (74.8, 5.0))

# The same line outside that range, dashed as in fig. 5 of Rickwood (1989). It
# starts at the first point of Miyashiro and ends at the edge of the diagram.
MIYASHIRO_EXTENSIONS = (
    ((46, 0.5), (55.6, 2.0)),
    ((74.8, 5.0), (80, 5.8125)),
)

# Center of the field names (SiO2, FeO*/MgO, name)
_LABELS = (
    (56, 4, "Tholeiitic"),
    (70, 2.2, "Calc-alkaline"),
)

_RATIO = "FeOT/MgO"


def _set_axis_labels(ax: plt.Axes) -> None:
    """Write the axis labels of the diagram."""
    ax.set_xlabel("SiO$_2$ (wt%)")
    ax.set_ylabel("FeO*/MgO")


def _iron_magnesium_ratio(data: pd.DataFrame) -> pd.Series:
    """Return FeOT/MgO, as NaN where MgO is missing, zero or negative."""
    iron_magnesium = _finite(data[["FeOT", "MgO"]])
    mgo = iron_magnesium["MgO"]
    return iron_magnesium["FeOT"] / mgo.mask(mgo <= 0)


def miyashiro_diagram(fmt: Optional[Dict[str, Any]] = None,
                      ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the fields of the FeO*/MgO-SiO2 diagram, without data.

    The boundary of Miyashiro (1974), SiO2 = 6.4 FeO*/MgO + 42.8, separates the
    tholeiitic series (above) from the calc-alkaline series (below). FeO* is the
    total iron as FeO (FeOT). The line is solid for FeO*/MgO between 2.0 and
    5.0, the range in which Miyashiro classifies single analyses with it, and
    dashed outside.

    Args:
        fmt: Overrides for 'title' and 'show' (False by default). It is not
            modified.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the diagram.
    """
    fmt_default = {"title": "FeO*/MgO-SiO$_2$ diagram (Miyashiro, 1974)",
                   "show": False}
    fmt = _options("fmt", fmt_default, fmt)

    if ax is None:
        _, ax = plt.subplots()

    ax.plot(*zip(*MIYASHIRO_LINE), "-k")
    for line in MIYASHIRO_EXTENSIONS:
        ax.plot(*zip(*line), "--k")
    for x, y, name in _LABELS:
        ax.text(x, y, name, fontsize=9, ha="center", va="center", clip_on=True)

    ax.set_xlim(45, 80)
    ax.set_ylim(0, 6)
    _set_axis_labels(ax)
    ax.set_title(fmt["title"])

    if fmt["show"]:
        plt.show()
    return ax


def miyashiro(data: Union[pd.DataFrame, Sequence[np.ndarray]],
              fmt: Optional[Dict[str, Any]] = None,
              opt: Optional[Dict[str, Any]] = None,
              ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot samples on the FeO*/MgO-SiO2 diagram of Miyashiro (1974).

    Args:
        data: DataFrame with numeric 'SiO2', 'FeOT' and 'MgO' columns (wt%), or
            a sequence of two 1D arrays [SiO2, FeOT/MgO]. It is not modified.
            Infinite values are treated as missing. Samples with MgO missing,
            zero or negative have no ratio and are not plotted.
        fmt: Overrides for 'title', 'groupby', 'marker', 'linestyle', 'ms',
            'legend' and 'show' (True by default). It is not modified.
        opt: Overrides for the data processing. It is not modified.
            'closure' (True): normalize the major oxides of a DataFrame to 100
                wt%. This changes SiO2 but not FeOT/MgO. The correct way is to
                use the ten of getnames_major(). Samples without TiO2, MnO or
                P2O5 are normalized with the others, as a first approximation,
                and a warning is printed. Samples that lack SiO2, Al2O3, FeOT,
                MgO, CaO, Na2O or K2O are not plotted; if one of these columns
                does not exist, SiO2 is plotted without normalizing. Arrays are
                never normalized.
            'dropna' (True): drop samples without SiO2 or FeOT/MgO.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the plot. The axes cover SiO2 = 45-80 wt% and
        FeO*/MgO = 0-6, and are extended if any sample falls outside.

    Raises:
        TypeError: If data is neither a DataFrame nor a two-item sequence.
        ValueError: If 'SiO2', 'FeOT' or 'MgO' is missing, if fmt['groupby']
            is one of the axes ('SiO2' or 'FeOT/MgO'), if a column used is
            repeated, or if the arrays are not 1D or have different lengths.
    """
    fmt_default = {"groupby": None, "marker": "o", "linestyle": "", "ms": 6,
                   "legend": True, "show": True}
    opt_default = {"closure": True, "dropna": True}
    fmt = _options("fmt", fmt_default, fmt, ("title", "grid"))
    opt = _options("opt", opt_default, opt)

    groupby = fmt["groupby"]
    if groupby in ("SiO2", _RATIO):
        raise ValueError(f"fmt['groupby'] cannot be '{groupby}': it is an axis of "
                         "the diagram. Use another column to group the samples.")

    if isinstance(data, pd.DataFrame):
        missing = [col for col in ("SiO2", "FeOT", "MgO") if col not in data.columns]
        if missing:
            raise ValueError(f"Required columns not found: {', '.join(missing)}")
        _check_unique(data, ["SiO2", "FeOT", "MgO", groupby])
        values = _finite(data[["SiO2"]])
        values[_RATIO] = _iron_magnesium_ratio(data)
        plot_data = values.copy()
        if opt["closure"]:
            plot_data["SiO2"] = _normalize_major(data, ["SiO2"])["SiO2"]
        # The samples without a ratio, also those with MgO <= 0, are reported below
        negative = _find_negative(
            _finite(data[["SiO2", "FeOT"]]).mask(values.isnull().any(axis=1)))
        plot_data = plot_data.mask(negative)
        not_positive = (_finite(data[["MgO"]])["MgO"] <= 0).sum()
        note = ""
        if not_positive > 0:
            note = (f"Of these, {not_positive} samples out of {len(data)} have "
                    f"MgO <= 0: {_RATIO} cannot be calculated.")
        _report_missing(values, plot_data, opt["dropna"], note, excluded=negative)
        if groupby is not None and groupby in data.columns:
            plot_data[groupby] = data[groupby]
            ungrouped = data[groupby].isnull().sum()
            if ungrouped > 0:
                print(f"{ungrouped} samples out of {len(data)} have no '{groupby}' "
                      "value and are not plotted.")
        if opt["closure"]:
            _warn_incomplete_closure(data, plot_data)
    elif isinstance(data, (list, tuple)) and len(data) == 2:
        # A ratio calculated by the user with MgO = 0 is infinite
        values = _arrays_to_frame(["SiO2", _RATIO], data)
        negative = _find_negative(values)
        _report_missing(values, values, opt["dropna"], excluded=negative)
        plot_data = values.mask(negative)
    else:
        raise TypeError("data must be a DataFrame or a sequence [SiO2, FeOT/MgO]")

    fmt_diagram = {"title": fmt["title"]} if "title" in fmt else {}
    ax = miyashiro_diagram(fmt=fmt_diagram, ax=ax)

    # scatter writes its own title and axis labels
    scatter(plot_data, "SiO2", _RATIO,
            fmt={**fmt, "title": ax.get_title(), "show": False},
            opt={"dropna": opt["dropna"], "report": False}, ax=ax)
    _set_axis_labels(ax)

    # Only the samples drawn: with both values and, when grouping, with a group
    points = plot_data.dropna()
    if len(points) > 0:
        ax.set_xlim(_widen(ax.get_xlim(), points["SiO2"].to_numpy()))
        ax.set_ylim(_widen(ax.get_ylim(), points[_RATIO].to_numpy()))

    if fmt["show"]:
        plt.show()
    return ax
