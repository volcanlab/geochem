"""MnO-TiO2-P2O5 diagram of Mullen (1983) for the tectonic setting of basalts."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Union, Optional, Any, Dict, Sequence

from .._messages import _source_columns, _notify, _track
from ._common import (_arrays_to_frame, _check_unique, _read_amounts, _missing_message,
                      _options)
from .trivar import ternary, triangle, triangle_boundary

# Points (left, top, right) = (MnO*10, TiO2, P2O5*10), in %, with the numbers of the table
# of fig. 5.22 of Rollinson (1993, p. 199), extracted from fig. 1 of Mullen (1983)
_POINTS = {
    1: (61, 39, 0),
    2: (61, 18, 21),
    3: (41, 59, 0),
    4: (41, 27, 32),
    5: (28, 27, 45),
    6: (21, 18, 61),
    7: (23, 77, 0),
    8: (30, 29, 41),
    9: (0, 45, 55),
    10: (8, 0, 92),
}

# Solid and broken lines, as in the same figure
MULLEN_LINES = (
    # MORB - IAT
    tuple(_POINTS[i] for i in (3, 4, 5)),
    # OIT - MORB, and OIA - MORB, IAT and CAB
    tuple(_POINTS[i] for i in (7, 8, 5, 6, 10)),
)
MULLEN_BROKEN_LINES = (
    # IAT - CAB
    tuple(_POINTS[i] for i in (1, 2, 6)),
    # OIT - OIA
    tuple(_POINTS[i] for i in (8, 9)),
)

# Corners of each field, with the same points as the lines. The boninites have no
# boundary in the figure: they are in the part of the CAB field that is rich in MnO
MULLEN_FIELDS = {
    "MORB": tuple(_POINTS[i] for i in (3, 7, 8, 5, 4)),
    "OIT": (_POINTS[7], (0, 100, 0), _POINTS[9], _POINTS[8]),
    "OIA": (_POINTS[8], _POINTS[9], (0, 0, 100), _POINTS[10], _POINTS[6], _POINTS[5]),
    "IAT": tuple(_POINTS[i] for i in (1, 3, 4, 5, 6, 2)),
    "CAB": ((100, 0, 0), _POINTS[1], _POINTS[2], _POINTS[6], _POINTS[10]),
}

# SiO2 (wt%) of the basalts and basaltic andesites of the diagram, both included
_SILICA_RANGE = (45, 54)

# Oxides in the order of the vertices (left, top, right), and their factors and names
_OXIDES = ("MnO", "TiO2", "P2O5")
_FACTORS = (10, 1, 10)
_VERTS = ("MnO*10", "TiO2", "P2O5*10")

# Center of the names, in the coordinates of convert_abc_to_xy
_LABELS = ((0.4, 0.445, "MORB"), (0.571, 0.477, "OIT"), (0.743, 0.246, "OIA"),
           (0.313, 0.313, "IAT"), (0.484, 0.082, "CAB"), (0.182, 0.13, "Bon"))


def mullen_diagram(fmt: Optional[Dict[str, Any]] = None,
                   ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the fields of the diagram of Mullen (1983), without data.

    The vertices are MnO*10 (left), TiO2 (top) and P2O5*10 (right), from wt%. The fields
    are MORB (mid-ocean ridge basalts), OIT (ocean-island or seamount tholeiites), OIA
    (ocean-island or seamount alkali basalts), IAT (island-arc tholeiites) and CAB
    (island-arc calc-alkaline basalts). Bon marks the boninites, in the part of the CAB
    field that is rich in MnO, without a boundary.

    The diagram is for basalts and basaltic andesites with 45-54 wt% SiO2. The lines,
    solid or broken, are those of Rollinson (1993, fig. 5.22).

    Args:
        fmt: Overrides for 'title', 'vertsize' (font size of the vertices, 12) and
            'show' (False by default). It is not modified.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the diagram.
    """
    fmt_default = {"title": "MnO-TiO2-P2O5 diagram (Mullen, 1983)", "vertsize": 12,
                   "show": False}
    fmt = _options("fmt", fmt_default, fmt)

    if ax is None:
        _, ax = plt.subplots(figsize=(7, 6))
    triangle(fmt={"title": fmt["title"], "verts": _VERTS,
                  "vertsize": fmt["vertsize"], "show": False}, ax=ax)
    for line in MULLEN_LINES:
        triangle_boundary(line, ax=ax)
    for line in MULLEN_BROKEN_LINES:
        triangle_boundary(line, ax=ax, fmt={"fmt_plt": {"linestyle": "--"}})
    for x, y, name in _LABELS:
        ax.text(x, y, name, fontsize=8, ha="center", va="center", clip_on=True)

    if fmt["show"]:
        plt.show()
    return ax


@_track
def mullen(data: Union[pd.DataFrame, Sequence[np.ndarray]],
           fmt: Optional[Dict[str, Any]] = None,
           opt: Optional[Dict[str, Any]] = None,
           ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot basalts and basaltic andesites on the diagram of Mullen (1983).

    The diagram is only for rocks with 45-54 wt% SiO2. The samples outside this range
    are plotted, but a message says how many they are.

    Args:
        data: DataFrame with the numeric columns 'MnO', 'TiO2' and 'P2O5', in wt%, or a
            sequence of three 1D arrays, in wt%, in this order: [MnO, TiO2, P2O5]. The
            factors of the vertices (MnO*10 and P2O5*10) are applied here. The column
            'SiO2' (wt%) is optional, and is used only to check the range of the
            diagram, without normalizing it to 100 wt%; it cannot be checked with
            arrays. It is not modified. Negative and infinite values are taken as
            missing, with a warning. Samples in which any of the three oxides is missing
            or zero are not plotted.
        fmt: Overrides for 'title', 'vertsize', 'groupby', 'marker', 'linestyle', 'ms',
            'legend' and 'show' (True by default). It is not modified. Samples without a
            'groupby' value are in the group 'Others'.
        opt: Overrides for 'dropna' (True): drop samples without a valid value of each
            oxide. It is not modified.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the plot.

    Raises:
        TypeError: If data is neither a DataFrame nor a three-item sequence.
        ValueError: If a required column is missing, if fmt['groupby'] is one of the
            oxides plotted, if a column used is repeated, or if the arrays are not
            1D or have different lengths.
    """
    fmt_default = {"groupby": None, "marker": "o", "linestyle": "", "ms": 6,
                   "legend": True, "show": True}
    opt_default = {"dropna": True}
    fmt = _options("fmt", fmt_default, fmt, ("title", "vertsize"))
    opt = _options("opt", opt_default, opt)

    oxides = list(_OXIDES)
    groupby = fmt["groupby"]
    if groupby in oxides:
        raise ValueError(f"fmt['groupby'] cannot be '{groupby}': it is an axis of "
                         "the diagram. Use another column to group the samples.")

    silica = None
    if isinstance(data, pd.DataFrame):
        missing_cols = [col for col in oxides if col not in data.columns]
        if missing_cols:
            raise ValueError(f"Required columns not found: {', '.join(missing_cols)}")
        _check_unique(data, oxides + ["SiO2", groupby])
        _source_columns(oxides)
        table = data[oxides]
        if "SiO2" in data.columns:
            # Text that is not a number does not stop the diagram: SiO2 is not plotted
            table = table.assign(SiO2=pd.to_numeric(data["SiO2"], errors="coerce"))
        values = _read_amounts(table).reset_index(drop=True)
        if "SiO2" in data.columns:
            silica = values.pop("SiO2")
    elif isinstance(data, (list, tuple)) and len(data) == 3:
        values = _arrays_to_frame(oxides, data)
    else:
        raise TypeError(f"data must be a DataFrame or a sequence [{', '.join(oxides)}]")

    zero = (values == 0).any(axis=1).sum()
    # The rows are kept, as NaN, so that every group has its color
    plot_data = values.mask(values == 0)
    missing = plot_data.isnull().any(axis=1)
    if missing.any():
        message = _missing_message(missing.sum(), len(values), oxides, opt["dropna"])
        if zero > 0:
            message += (f" Of these, {zero} have zeros, which are not valid in this "
                        "diagram.")
        _notify(
            "missing_value",
            message,
            mask=missing,
            columns=oxides,
            dropped=opt["dropna"],
        )
    low, high = _SILICA_RANGE
    if silica is not None:
        outside = (silica.notnull() & ~silica.between(low, high) & ~missing).sum()
        unknown = (silica.isnull() & ~missing).sum()
        if outside > 0:
            _notify(
                "silica_range",
                f"Warning: {outside} samples out of {len(values)} do not have SiO2 "
                f"between {low} and {high} wt%, the range of this diagram.",
                mask=silica.notnull() & ~silica.between(low, high) & ~missing,
                column="SiO2",
            )
        if unknown > 0:
            _notify(
                "silica_missing",
                f"Warning: {unknown} samples out of {len(values)} have no SiO2 value "
                f"to check the range of this diagram ({low}-{high} wt%).",
                mask=silica.isnull() & ~missing,
                column="SiO2",
            )
    elif isinstance(data, pd.DataFrame):
        _notify(
            "silica_column_missing",
            "Warning: without the column 'SiO2', the range of this diagram "
            f"({low}-{high} wt%) is not checked.",
            column="SiO2",
        )
    if isinstance(data, pd.DataFrame) and groupby is not None and (
        groupby in data.columns
    ):
        plot_data[groupby] = data[groupby].reset_index(drop=True)

    fmt_diagram = {key: fmt[key] for key in ("title", "vertsize") if key in fmt}
    ax = mullen_diagram(fmt=fmt_diagram, ax=ax)
    ternary(plot_data, oxides, fmt={**fmt, "triangle": False, "show": False},
            opt={"factors": _FACTORS, "dropna": opt["dropna"], "report": False}, ax=ax)

    if fmt["show"]:
        plt.show()
    return ax
