"""Diagrams of Pearce et al. (1984) for the tectonic setting of granites."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Union, Optional, Any, Dict, Sequence, Tuple

from ._common import (_arrays_to_frame, _check_unique, _finite, _report_missing,
                      _widen)
from .scatter import scatter

# All points are (x, y) in ppm, and the lines are straight on logarithmic axes. They
# are the coordinates of Pearce et al. (1984) listed by Rollinson (1993, p. 203,
# captions of figs. 5.25 and 5.26). Three values of the captions are misprints:
#   Ta-Yb: "5,0.5 to 5,1; 5,0.05 to 100,7". In fig. 5.25b the vertical line goes down
#     to Ta = 0.05, and the line to (100, 7) starts at (5, 1).
#   Rb-(Yb+Ta): "6,200 to 50,200". In fig. 5.26b the line rises to Rb = 2000. The
#     figure is only approximate: there, the line reaches Rb = 2000 at Yb + Ta = 35,
#     and not at 50, the value also used by Pingu and GeoPyTool.
PEARCE_GRANITE_LINES = {
    "Nb-Y": (
        ((1, 2000), (50, 10)),
        ((40, 1), (50, 10)),
        ((50, 10), (1000, 100)),
    ),
    "Ta-Yb": (
        ((0.55, 20), (3, 2)),
        ((0.1, 0.35), (3, 2)),
        ((3, 2), (5, 1)),
        ((5, 0.05), (5, 1)),
        ((5, 1), (100, 7)),
    ),
    "Rb-(Y+Nb)": (
        ((2, 80), (55, 300)),
        ((55, 300), (400, 2000)),
        ((55, 300), (51.5, 8)),
        ((51.5, 8), (50, 1)),
        ((51.5, 8), (2000, 400)),
    ),
    "Rb-(Yb+Ta)": (
        ((0.5, 140), (6, 200)),
        ((6, 200), (50, 2000)),
        ((6, 200), (6, 8)),
        ((6, 8), (6, 1)),
        ((6, 8), (200, 400)),
    ),
}

# Upper limit of the ocean-ridge granites from anomalous ridges (dashed)
PEARCE_GRANITE_ANOMALOUS_LINES = {
    "Nb-Y": ((25, 25), (1000, 400)),
    "Ta-Yb": ((3, 2), (100, 20)),
}

# Elements added in each axis, axis limits, and center of the field names (x, y, name)
_KINDS = {
    "Nb-Y": {
        "x": ("Y",), "y": ("Nb",), "xlim": (1, 1000), "ylim": (1, 1000),
        "labels": ((70, 200, "WPG"), (4, 30, "VAG +\nsyn-COLG"), (250, 6, "ORG")),
    },
    "Ta-Yb": {
        "x": ("Yb",), "y": ("Ta",), "xlim": (0.1, 100), "ylim": (0.05, 100),
        "labels": ((8, 14, "WPG"), (0.3, 5, "syn-COLG"), (1, 0.3, "VAG"),
                   (25, 0.4, "ORG")),
    },
    "Rb-(Y+Nb)": {
        "x": ("Y", "Nb"), "y": ("Rb",), "xlim": (2, 2000), "ylim": (1, 2000),
        "labels": ((15, 700, "syn-COLG"), (11, 20, "VAG"), (250, 250, "WPG"),
                   (400, 10, "ORG")),
    },
    "Rb-(Yb+Ta)": {
        "x": ("Yb", "Ta"), "y": ("Rb",), "xlim": (0.5, 200), "ylim": (1, 2000),
        "labels": ((2.2, 700, "syn-COLG"), (1.8, 20, "VAG"), (25, 200, "WPG"),
                   (40, 8, "ORG")),
    },
}


def _check_kind(kind: str) -> None:
    """Raise ValueError if kind is not one of the diagrams."""
    if not isinstance(kind, str) or kind not in _KINDS:
        raise ValueError(f"Unknown kind '{kind}'. Expected one of: "
                         f"{', '.join(_KINDS)}")


def _axis_names(kind: str) -> Tuple[str, str]:
    """Return the names of the plotted variables, for example 'Y + Nb' and 'Rb'."""
    return " + ".join(_KINDS[kind]["x"]), " + ".join(_KINDS[kind]["y"])


def _set_axis_labels(ax: plt.Axes, kind: str) -> None:
    """Write the axis labels of the diagram."""
    x_name, y_name = _axis_names(kind)
    ax.set_xlabel(f"{x_name} (ppm)")
    ax.set_ylabel(f"{y_name} (ppm)")


def _widen_log(limits: Sequence[float], values: np.ndarray) -> Tuple[float, float]:
    """Do the same as _widen, with the margin measured on a logarithmic axis."""
    if limits[0] <= values.min() and values.max() <= limits[1]:
        return limits[0], limits[1]
    low, high = _widen(np.log10(limits), np.log10(values))
    return 10 ** low, 10 ** high


def pearce_granite_diagram(kind: str, fmt: Optional[Dict[str, Any]] = None,
                           ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the fields of a diagram of Pearce et al. (1984) for granites, without data.

    The fields are VAG (volcanic-arc granites), syn-COLG (syn-collisional granites),
    WPG (within-plate granites) and ORG (ocean-ridge granites). Both axes are
    logarithmic, in ppm. The boundaries have the coordinates of Pearce et al. (1984)
    listed by Rollinson (1993), and are drawn only between those points.

    Args:
        kind: Diagram to draw, as 'y-x':
            'Nb-Y': VAG and syn-COLG share one field.
            'Ta-Yb': the four fields.
            'Rb-(Y+Nb)': the four fields.
            'Rb-(Yb+Ta)': the four fields.
            In 'Nb-Y' and 'Ta-Yb', the dashed line is the upper limit of the ocean-
            ridge granites from anomalous ridges, inside WPG.
        fmt: Overrides for 'title' and 'show' (False by default). It is not
            modified.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the diagram.

    Raises:
        ValueError: If kind is unknown.
    """
    _check_kind(kind)
    fmt_default = {"title": f"{kind} diagram for granites (Pearce et al., 1984)",
                   "show": False}
    fmt = {**fmt_default, **(fmt or {})}

    if ax is None:
        _, ax = plt.subplots()

    ax.set_xscale("log")
    ax.set_yscale("log")
    for line in PEARCE_GRANITE_LINES[kind]:
        ax.plot(*zip(*line), "-k")
    if kind in PEARCE_GRANITE_ANOMALOUS_LINES:
        ax.plot(*zip(*PEARCE_GRANITE_ANOMALOUS_LINES[kind]), "--k")
    for x, y, name in _KINDS[kind]["labels"]:
        ax.text(x, y, name, fontsize=9, ha="center", va="center", clip_on=True)

    ax.set_xlim(_KINDS[kind]["xlim"])
    ax.set_ylim(_KINDS[kind]["ylim"])
    _set_axis_labels(ax, kind)
    ax.set_title(fmt["title"])

    if fmt["show"]:
        plt.show()
    return ax


def pearce_granite(data: Union[pd.DataFrame, Sequence[np.ndarray]], kind: str,
                   fmt: Optional[Dict[str, Any]] = None,
                   opt: Optional[Dict[str, Any]] = None,
                   ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot samples on a diagram of Pearce et al. (1984) for granites.

    Args:
        data: DataFrame with a numeric column (ppm) for each element of the diagram,
            or a sequence of two 1D arrays [x, y] in ppm, for example [Y + Nb, Rb].
            It is not modified. Infinite values are treated as missing. Samples in
            which any of the elements is missing, zero or negative are not plotted:
            these values have no logarithm, and in a sum they stand for an unknown
            concentration, usually below the detection limit.
        kind: 'Nb-Y', 'Ta-Yb', 'Rb-(Y+Nb)' or 'Rb-(Yb+Ta)' (see
            pearce_granite_diagram).
        fmt: Overrides for 'title', 'groupby', 'marker', 'linestyle', 'ms',
            'legend' and 'show' (True by default). It is not modified.
        opt: Overrides for the data processing. It is not modified.
            'dropna' (True): drop samples without a valid x or y.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the plot. The axes are those of pearce_granite_diagram,
        extended if any sample falls outside. The boundaries are not extended.

    Raises:
        TypeError: If data is neither a DataFrame nor a two-item sequence.
        ValueError: If kind is unknown, if a required column is missing, if
            fmt['groupby'] is one of the axes, if a column used is repeated, or if
            the arrays are not 1D or have different lengths.
    """
    fmt_default = {"groupby": None, "marker": "o", "linestyle": "", "ms": 6,
                   "legend": True, "show": True}
    opt_default = {"dropna": True}
    fmt = {**fmt_default, **(fmt or {})}
    opt = {**opt_default, **(opt or {})}

    _check_kind(kind)
    x_name, y_name = _axis_names(kind)
    groupby = fmt["groupby"]
    if groupby in (x_name, y_name):
        raise ValueError(f"fmt['groupby'] cannot be '{groupby}': it is an axis of "
                         "the diagram. Use another column to group the samples.")

    if isinstance(data, pd.DataFrame):
        x_elements, y_elements = list(_KINDS[kind]["x"]), list(_KINDS[kind]["y"])
        required = x_elements + y_elements
        missing = [col for col in required if col not in data.columns]
        if missing:
            raise ValueError(f"Required columns not found: {', '.join(missing)}")
        _check_unique(data, required + [groupby])
        values = _finite(data[required])
    elif isinstance(data, (list, tuple)) and len(data) == 2:
        x_elements, y_elements = [x_name], [y_name]
        values = _arrays_to_frame([x_name, y_name], data)
    else:
        raise TypeError(f"data must be a DataFrame or a sequence [{x_name}, {y_name}]")

    not_positive = (values <= 0).any(axis=1).sum()
    values = values.mask(values <= 0)
    # Without skipna=False, a missing element would count as zero in the sum
    plot_data = pd.DataFrame({x_name: values[x_elements].sum(axis=1, skipna=False),
                              y_name: values[y_elements].sum(axis=1, skipna=False)})
    note = ""
    if not_positive > 0:
        note = (f"Of these, {not_positive} have zero or negative values, which cannot "
                "be plotted on logarithmic axes.")
    _report_missing(plot_data, plot_data, opt["dropna"], note)

    if isinstance(data, pd.DataFrame) and groupby is not None and (
        groupby in data.columns
    ):
        plot_data[groupby] = data[groupby]
        ungrouped = data[groupby].isnull().sum()
        if ungrouped > 0:
            print(f"{ungrouped} samples out of {len(data)} have no '{groupby}' "
                  "value and are not plotted.")

    fmt_diagram = {"title": fmt["title"]} if "title" in fmt else {}
    ax = pearce_granite_diagram(kind, fmt=fmt_diagram, ax=ax)

    # scatter writes its own title and axis labels
    scatter(plot_data, x_name, y_name,
            fmt={**fmt, "title": ax.get_title(), "show": False},
            opt={"dropna": opt["dropna"], "report": False}, ax=ax)
    _set_axis_labels(ax, kind)

    # Only the samples drawn: with both values and, when grouping, with a group
    points = plot_data.dropna()
    if len(points) > 0:
        ax.set_xlim(_widen_log(ax.get_xlim(), points[x_name].to_numpy()))
        ax.set_ylim(_widen_log(ax.get_ylim(), points[y_name].to_numpy()))

    if fmt["show"]:
        plt.show()
    return ax
