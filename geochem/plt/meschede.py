"""Zr-Nb-Y diagram of Meschede (1986) for the tectonic setting of basalts."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Union, Optional, Any, Dict, Sequence

from .._messages import _source_columns, _notify, _track
from ._common import (_arrays_to_frame, _check_unique, _read_amounts, _missing_message,
                      _options)
from .trivar import ternary, triangle, triangle_boundary

# Points (left, top, right) = (Zr/4, 2Nb, Y), in %, given by Meschede (1986) and listed
# by Rollinson (1993, caption of fig. 5.8, p. 183). The lines join them as in that
# figure. There, 4-5 and 2-1 look like straight lines; the points listed between their
# ends are up to 0.5 % away from them, and the lines drawn here pass through the points.
MESCHEDE_LINES = (
    # Outline of the fields: points 1, 12, 2, 3, 4, 7, 9, 14 and 5
    ((50, 0, 50), (53, 3, 44), (60, 12, 28), (52.5, 34, 13.5), (14, 79, 7),
     (16.5, 56.5, 27), (17, 50, 33), (21, 22, 57), (23, 0, 77)),
    # AI - AII: points 2, 6 and 7
    ((60, 12, 28), (33, 50, 17), (16.5, 56.5, 27)),
    # AII - C and AII - B: points 2, 8 and 9
    ((60, 12, 28), (37.5, 35, 27.5), (17, 50, 33)),
    # C - B and C - D: points 8, 10, 11 and 12
    ((37.5, 35, 27.5), (36, 31, 33), (37, 22, 41), (53, 3, 44)),
    # B - D: points 11, 13 and 14
    ((37, 22, 41), (33.5, 24, 42.5), (21, 22, 57)),
)

# Elements in the order of the vertices (left, top, right), and their factors and names
_ELEMENTS = ("Zr", "Nb", "Y")
_FACTORS = (1 / 4, 2, 1)
_VERTS = ("Zr/4", "2Nb", "Y")

# Center of the field names, in the coordinates of convert_abc_to_xy
_LABELS = ((0.455, 0.55, "AI"), (0.49, 0.42, "AII"), (0.57, 0.3, "B"),
           (0.43, 0.16, "C"), (0.61, 0.11, "D"))


def meschede_diagram(fmt: Optional[Dict[str, Any]] = None,
                     ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the fields of the diagram of Meschede (1986), without data.

    The vertices are Zr/4 (left), 2Nb (top) and Y (right). The fields are:
        AI: within-plate alkali basalts.
        AII: within-plate alkali basalts and within-plate tholeiites.
        B: E-type mid-ocean ridge basalts (MORB), also called P-type.
        C: within-plate tholeiites and volcanic-arc basalts.
        D: N-type MORB and volcanic-arc basalts.

    The lines have the coordinates of Meschede (1986) listed by Rollinson (1993).

    Args:
        fmt: Overrides for 'title', 'vertsize' (font size of the vertices, 12) and
            'show' (False by default). It is not modified.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the diagram.
    """
    fmt_default = {"title": "Zr-Nb-Y diagram (Meschede, 1986)", "vertsize": 12,
                   "show": False}
    fmt = _options("fmt", fmt_default, fmt)

    if ax is None:
        _, ax = plt.subplots(figsize=(7, 6))
    triangle(fmt={"title": fmt["title"], "verts": _VERTS,
                  "vertsize": fmt["vertsize"], "show": False}, ax=ax)
    for line in MESCHEDE_LINES:
        triangle_boundary(line, ax=ax)
    for x, y, name in _LABELS:
        ax.text(x, y, name, fontsize=8, ha="center", va="center", clip_on=True)

    if fmt["show"]:
        plt.show()
    return ax


@_track
def meschede(data: Union[pd.DataFrame, Sequence[np.ndarray]],
             fmt: Optional[Dict[str, Any]] = None,
             opt: Optional[Dict[str, Any]] = None,
             ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot basalts on the diagram of Meschede (1986).

    According to Rollinson (1993), the fields were defined with basalts with
    12 < CaO + MgO < 20 wt%, and only the within-plate alkali basalts and the E-type
    MORB can be identified without ambiguity. The composition of the samples is not
    checked here.

    Args:
        data: DataFrame with the numeric columns 'Zr', 'Nb' and 'Y', in ppm, or a
            sequence of three 1D arrays, in ppm, in this order: [Zr, Nb, Y]. The factors
            of the vertices (Zr/4 and 2Nb) are applied here. It is not modified.
            Negative and infinite values are taken as missing, with a warning. Samples
            in which any of the elements is missing or zero are not plotted.
        fmt: Overrides for 'title', 'vertsize', 'groupby', 'marker', 'linestyle', 'ms',
            'legend' and 'show' (True by default). It is not modified. Samples without a
            'groupby' value are in the group 'Others'.
        opt: Overrides for 'dropna' (True): drop samples without a valid value of each
            element. It is not modified.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the plot.

    Raises:
        TypeError: If data is neither a DataFrame nor a three-item sequence.
        ValueError: If a required column is missing, if fmt['groupby'] is one of the
            elements plotted, if a column used is repeated, or if the arrays are not
            1D or have different lengths.
    """
    fmt_default = {"groupby": None, "marker": "o", "linestyle": "", "ms": 6,
                   "legend": True, "show": True}
    opt_default = {"dropna": True}
    fmt = _options("fmt", fmt_default, fmt, ("title", "vertsize"))
    opt = _options("opt", opt_default, opt)

    elements = list(_ELEMENTS)
    groupby = fmt["groupby"]
    if groupby in elements:
        raise ValueError(f"fmt['groupby'] cannot be '{groupby}': it is an axis of "
                         "the diagram. Use another column to group the samples.")

    if isinstance(data, pd.DataFrame):
        missing_cols = [col for col in elements if col not in data.columns]
        if missing_cols:
            raise ValueError(f"Required columns not found: {', '.join(missing_cols)}")
        _check_unique(data, elements + [groupby])
        _source_columns(elements)
        values = _read_amounts(data[elements]).reset_index(drop=True)
    elif isinstance(data, (list, tuple)) and len(data) == 3:
        values = _arrays_to_frame(elements, data)
    else:
        raise TypeError("data must be a DataFrame or a sequence "
                        f"[{', '.join(elements)}]")

    zero = (values == 0).any(axis=1).sum()
    # The rows are kept, as NaN, so that every group has its color
    plot_data = values.mask(values == 0)
    missing = plot_data.isnull().any(axis=1)
    if missing.any():
        message = _missing_message(missing.sum(), len(values), elements, opt["dropna"])
        if zero > 0:
            message += (f" Of these, {zero} have zeros, which are not valid in this "
                        "diagram.")
        _notify(
            "missing_value",
            message,
            mask=missing,
            columns=elements,
            dropped=opt["dropna"],
        )
    if isinstance(data, pd.DataFrame) and groupby is not None and (
        groupby in data.columns
    ):
        plot_data[groupby] = data[groupby].reset_index(drop=True)

    fmt_diagram = {key: fmt[key] for key in ("title", "vertsize") if key in fmt}
    ax = meschede_diagram(fmt=fmt_diagram, ax=ax)
    ternary(plot_data, elements, fmt={**fmt, "triangle": False, "show": False},
            opt={"factors": _FACTORS, "dropna": opt["dropna"], "report": False}, ax=ax)

    if fmt["show"]:
        plt.show()
    return ax
