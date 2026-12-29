"""Jensen cation plot: komatiitic, tholeiitic and calc-alkaline volcanic rocks."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Union, Optional, Any, Dict, Sequence

from .._messages import _source_columns, _notify, _samples, _track
from ._common import (_arrays_to_frame, _check_unique, _group_legend,
                      _missing_message, _options, _read_amounts, _report_ungrouped,
                      _set_group_label, _split_groups)
from .trivar import convert_abc_to_xy, triangle, tridata
from ..utils import cation_percent

# All points are (A, F, M) in cation %: A = Al, F = Fe(total) + Ti, M = Mg. They
# are the left, top and right vertices. The values are those of Rickwood (1989,
# table 4, p. 254), checked against fig. 1 of Jensen (1976, p. 7).

# Tholeiitic - calc-alkaline boundary. Table 4 of Rickwood has misprints: the sums
# of (51.5, 29, 9.5) and (50.3, 25, 25.7) are not 100, and one of the points marked
# in his fig. 4 is not listed. These are the values corrected by Rollinson (1993,
# caption of fig. 3.11), which match the points marked in fig. 4 of Rickwood.
JENSEN_THOLEIITIC_CALCALKALINE = (
    (90, 10, 0), (53.5, 28.5, 18), (52.5, 29, 18.5), (51.5, 29, 19.5),
    (50.5, 27.5, 22), (50.3, 25, 24.7), (50.8, 20, 29.2), (51.5, 12.5, 36),
)

# Tholeiitic - komatiitic boundary
JENSEN_THOLEIITIC_KOMATIITIC = ((50, 0, 50), (22.5, 55, 22.5))

# Rock types within each series
JENSEN_SUBDIVISIONS = (
    # Basaltic - ultramafic komatiite, in the position of Jensen and Pyke (1982).
    # Jensen (1976) placed it at M = 70.
    ((40, 0, 60), (0, 40, 60)),
    # High-Fe - high-Mg tholeiitic basalt
    ((33.3, 33.3, 33.3), (50, 25, 25)),
    # Tholeiitic andesite - high-Fe tholeiitic basalt. The last point is
    # (51.5, 29, 9.5) in Rickwood, the same misprint as above.
    ((50, 50, 0), (50, 35, 15), (50, 33.5, 16.5), (51.5, 29, 19.5)),
    # Tholeiitic andesite - dacite and calc-alkaline basalt - andesite
    ((60, 40, 0), (60, 10, 30)),
    # Tholeiitic dacite - rhyolite and calc-alkaline andesite - dacite
    ((70, 30, 0), (70, 0, 30)),
    # Calc-alkaline dacite - rhyolite. Rickwood starts it at (80, 20, 0), but it
    # does not divide the tholeiitic rhyolites: as in Jensen (1976), it starts at
    # the calc-alkaline boundary, where A = 80.
    ((80, 15.07, 4.93), (80, 0, 20)),
)

# Center of the field names (x, y, rotation in degrees, name), in the coordinates
# of convert_abc_to_xy
_FIELD_LABELS = (
    (0.135, 0.175, 46, "Rhyolite"),
    (0.207, 0.246, -60, "Dacite"),
    (0.270, 0.320, -60, "Andesite"),
    (0.400, 0.360, 0, "High-Fe\ntholeiitic\nbasalt"),
    (0.453, 0.186, 0, "High-Mg\ntholeiitic\nbasalt"),
    (0.100, 0.035, 0, "Rhyolite"),
    (0.210, 0.070, -60, "Dacite"),
    (0.295, 0.095, -60, "Andesite"),
    (0.350, 0.160, -60, "Basalt"),
    (0.595, 0.180, 0, "Basaltic\nkomatiite"),
    (0.800, 0.110, 0, "Ultramafic\nkomatiite"),
)

# Names of the series, outside the triangle and next to their fields
_SERIES_LABELS = (
    (0.205, 0.415, 60, "THOLEIITIC"),
    (0.200, -0.035, 0, "CALC-ALKALINE"),
    (0.750, -0.035, 0, "KOMATIITIC"),
)

_OXIDES = ["Al2O3", "FeOT", "TiO2", "MgO"]


def _plot_boundary(points: Sequence[Sequence[float]], style: str, ax: plt.Axes) -> None:
    """Draw a line through (A, F, M) points."""
    a, f, m = np.array(points, dtype=float).T
    ax.plot(*convert_abc_to_xy(a, f, m), style, linewidth=1)


def jensen_diagram(fmt: Optional[Dict[str, Any]] = None,
                   ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the fields of the Jensen cation plot, without data.

    The vertices are Al (left), Fe(total) + Ti (top) and Mg (right), in cation %.
    Solid lines separate the calc-alkaline, tholeiitic and komatiitic series, and
    dashed lines the rock types within each one. The boundaries are those of
    Jensen (1976), with the coordinates listed by Rickwood (1989), except the one
    between basaltic and ultramafic komatiite: it is at Mg = 60 %, as modified by
    Jensen and Pyke (1982), and not at 70 %.

    Args:
        fmt: Overrides for 'title', 'vertsize' (font size of the vertices, 12)
            and 'show' (False by default). It is not modified.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the diagram. The boundaries are drawn only between
        the published points.
    """
    fmt_default = {"title": "Jensen cation plot (Jensen, 1976; Jensen and Pyke, 1982)",
                   "vertsize": 12, "show": False}
    fmt = _options("fmt", fmt_default, fmt)

    if ax is None:
        # The names of the smallest fields need more space than the default size
        _, ax = plt.subplots(figsize=(7, 6))

    triangle(fmt={"title": fmt["title"], "verts": ("Al", "Fe(total) + Ti", "Mg"),
                  "vertsize": fmt["vertsize"], "show": False}, ax=ax)
    _plot_boundary(JENSEN_THOLEIITIC_CALCALKALINE, "-k", ax)
    _plot_boundary(JENSEN_THOLEIITIC_KOMATIITIC, "-k", ax)
    for points in JENSEN_SUBDIVISIONS:
        _plot_boundary(points, "--k", ax)
    for x, y, rotation, name in _FIELD_LABELS + _SERIES_LABELS:
        ax.text(x, y, name, rotation=rotation, rotation_mode="anchor", fontsize=6,
                ha="center", va="center")

    if fmt["show"]:
        plt.show()
    return ax


@_track
def jensen(data: Union[pd.DataFrame, Sequence[np.ndarray]],
           fmt: Optional[Dict[str, Any]] = None,
           opt: Optional[Dict[str, Any]] = None,
           ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot samples on the Jensen cation plot (Jensen, 1976).

    Args:
        data: DataFrame with numeric 'Al2O3', 'FeOT', 'TiO2' and 'MgO' columns
            (wt%), or a sequence of three 1D arrays [A, F, M] with the cations
            Al, Fe(total) + Ti and Mg, in % or in any other molar unit. It is not
            modified. FeOT is the total iron as FeO: calculate it before with
            preproc or calculate_FeOT if the table has FeO and Fe2O3. Negative and
            infinite values are taken as missing, with a warning. The normalization
            to 100 wt% is not necessary, because it does not change the proportions.
        fmt: Overrides for 'title', 'vertsize', 'groupby', 'marker', 'linestyle', 'ms',
            'legend' and 'show' (True by default). It is not modified. Samples without a
            'groupby' value are in the group 'Others'.
        opt: Overrides for 'dropna' (True): drop samples with missing values. It
            is not modified. Samples with the three components equal to zero are
            never plotted.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the plot.

    Raises:
        TypeError: If data is neither a DataFrame nor a three-item sequence.
        ValueError: If a required column is missing, if a column used is repeated,
            or if the arrays are not 1D or have different lengths.
    """
    fmt_default = {"groupby": None, "marker": "o", "linestyle": "", "ms": 6,
                   "legend": True, "show": True}
    opt_default = {"dropna": True}
    fmt = _options("fmt", fmt_default, fmt, ("title", "vertsize"))
    opt = _options("opt", opt_default, opt)

    if isinstance(data, pd.DataFrame):
        missing_cols = [col for col in _OXIDES if col not in data.columns]
        if missing_cols:
            hint = ""
            if "FeOT" in missing_cols:
                hint = ". Calculate FeOT from FeO and Fe2O3 with calculate_FeOT"
            raise ValueError(
                f"Required columns not found: {', '.join(missing_cols)}{hint}"
            )
        _check_unique(data, _OXIDES + [fmt["groupby"]])
        _source_columns(_OXIDES)
        source = _read_amounts(data[_OXIDES]).reset_index(drop=True)
        cations = cation_percent(source)
        values = pd.DataFrame({"A": cations["Al2O3"],
                               "F": cations["FeOT"] + cations["TiO2"],
                               "M": cations["MgO"]})
    elif isinstance(data, (list, tuple)) and len(data) == 3:
        source = _arrays_to_frame(["A", "F", "M"], data)
        values = source
    else:
        raise TypeError("data must be a DataFrame or a sequence [A, F, M]")

    total = len(source)
    missing = source.isnull().any(axis=1)
    # Otherwise they would be divided by zero
    invalid = ~missing & (source.sum(axis=1) <= 0)
    _samples(~(invalid | missing))
    if missing.any():
        _notify(
            "missing_value",
            _missing_message(missing.sum(), total, source.columns, opt["dropna"]),
            mask=missing,
            columns=source.columns,
            dropped=opt["dropna"],
        )
    if invalid.any():
        _notify(
            "zero_total",
            f"{invalid.sum()} samples out of {total} have only zeros, and are not "
            "plotted.",
            mask=invalid,
            reason=True,
        )
    values = values[~(invalid | missing) if opt["dropna"] else ~invalid]

    groupby = fmt["groupby"]
    if groupby is not None and not (
        isinstance(data, pd.DataFrame) and groupby in data.columns
    ):
        _notify(
            "group_column_missing",
            f"Warning: Grouping column '{groupby}' not found. "
            "Plotting all data together.",
            column=groupby,
        )
        groupby = None

    fmt_diagram = {key: fmt[key] for key in ("title", "vertsize") if key in fmt}
    ax = jensen_diagram(fmt=fmt_diagram, ax=ax)

    fmt_plt = {key: fmt[key] for key in ("marker", "linestyle", "ms")}
    if groupby is None:
        tridata(*values.to_numpy().T, fmt={"fmt_plt": fmt_plt, "show": False}, ax=ax)
    else:
        groups = data[groupby].reset_index(drop=True)
        _report_ungrouped(groups, ~(missing | invalid))
        # Every group has a color, also those without valid samples
        groups, colors = _split_groups(groups)
        for name, group in values.groupby(groups[values.index], observed=True):
            tridata(*group.to_numpy().T, fmt={"show": False,
                    "fmt_plt": {**fmt_plt, "color": colors[name]}}, ax=ax)
            _set_group_label(ax.lines[-1], name)
        if fmt["legend"] and ax.get_legend_handles_labels()[0]:
            # In the empty corner to the right of the top vertex
            _group_legend(ax, bbox_to_anchor=(0.8, 1.0), loc="upper left",
                          borderaxespad=0.)

    if fmt["show"]:
        plt.show()
    return ax
