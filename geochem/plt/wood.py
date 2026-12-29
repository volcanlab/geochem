"""Th-Hf-Ta diagram of Wood (1980) for the tectonic setting of volcanic rocks."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Union, Optional, Any, Dict, Sequence

from .._messages import _source_columns, _notify, _track
from ._common import (_arrays_to_frame, _check_unique, _read_amounts, _missing_message,
                      _options)
from .trivar import ternary, triangle, triangle_boundary

# Points (left, top, right) = (Th, Hf/3, Ta), in %, extracted from fig. 1 of Wood (1980)
# and listed by Rollinson (1993, caption of fig. 5.9, p. 185). The lines join them as in
# that figure. Points 5 and 7 are not joined: the narrow band between the lines 5-4 and
# 7-6-4 does not belong to any field.
WOOD_LINES = (
    # Volcanic-arc basalts: points 1 to 5, in inverse order
    ((95, 0, 5), (56.5, 24.5, 19), (20, 69, 11), (15, 77, 8), (15, 85, 0)),
    # Outline of the other fields: points 3, 16 to 6, and 4
    ((15, 77, 8), (3, 87.5, 9.5), (7, 65, 28), (5, 55, 40), (13.5, 42.5, 44),
     (27, 33, 40), (32, 20, 48), (40, 12, 48), (63, 8, 29), (57, 20, 23),
     (55.5, 24.5, 20), (35, 46, 19), (20, 69, 11)),
    # N-type MORB - E-type MORB and within-plate tholeiites: points 6 and 15
    ((35, 46, 19), (7, 65, 28)),
    # The latter - alkaline within-plate basalts: points 8 and 12
    ((57, 20, 23), (27, 33, 40)),
)

# Intersect Th = Hf/3 with the segment between points 5 and 4, without rounding.
_p5, _p4 = WOOD_LINES[0][1:3]
_d5, _d4 = _p5[0] - _p5[1], _p4[0] - _p4[1]
_fraction = _d5 / (_d5 - _d4)
WOOD_ARC_INTERSECTION = tuple(a + _fraction * (b - a) for a, b in zip(_p5, _p4))

# Broken lines of the same figure. The first one is calculated: Hf/Th = 3 is the line
# Th = Hf/3, from the side of the triangle to the line between points 5 and 4. The others
# are not listed, so they are approximate: they were measured on the scanned page, with
# an affine fit to the listed lines. The points fitted in the same way differ from the
# list by up to 1 %.
WOOD_BROKEN_LINES = (
    # Island-arc tholeiites - calc-alkaline basalts
    ((50, 50, 0), WOOD_ARC_INTERSECTION),
    # Transitional zone on both sides of the line between points 6 and 15
    ((31, 52, 17), (6, 70.5, 23.5)),
    ((37.5, 43.5, 19), (6, 60.5, 33.5)),
    # Transitional zone on both sides of the line between points 8 and 12
    ((56.5, 21.5, 22), (13.5, 42.5, 44)),
    ((58, 18, 24), (28, 30.5, 41.5)),
)

# Elements in the order of the vertices (left, top, right), and their factors and names.
# Zr/117 and Nb/16 replace Hf/3 and Ta with Zr/Hf = 39 and Nb/Ta = 16 (Wood et al., 1979,
# in Rollinson, 1993, p. 182-183).
_KINDS = {
    "Th-Hf-Ta": {"elements": ("Th", "Hf", "Ta"), "factors": (1, 1 / 3, 1),
                 "verts": ("Th", "Hf/3", "Ta")},
    "Th-Zr-Nb": {"elements": ("Th", "Zr", "Nb"), "factors": (1, 1 / 117, 1 / 16),
                 "verts": ("Th", "Zr/117", "Nb/16")},
}

# Center of the field names, in the coordinates of convert_abc_to_xy
_LABELS = ((0.37, 0.52, "IAT"), (0.21, 0.2, "CAB"), (0.516, 0.64, "N-\nMORB"),
           (0.535, 0.375, "E-MORB\nWPT"), (0.45, 0.145, "WPA"))


def _check_kind(kind: str) -> None:
    """Raise ValueError if kind is not one of the diagrams."""
    if not isinstance(kind, str) or kind not in _KINDS:
        raise ValueError(f"Unknown kind '{kind}'. Expected one of: "
                         f"{', '.join(_KINDS)}")


def wood_diagram(kind: str = "Th-Hf-Ta", fmt: Optional[Dict[str, Any]] = None,
                 ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the fields of the diagram of Wood (1980), without data.

    The fields are N-MORB (N-type mid-ocean ridge basalts), E-MORB and WPT (E-type
    mid-ocean ridge basalts and within-plate tholeiites, which share one field), WPA
    (alkaline within-plate basalts) and the volcanic-arc basalts, divided by the line
    Hf/Th = 3 into IAT (island-arc tholeiites, Hf/Th > 3) and CAB (calc-alkaline
    basalts, Hf/Th < 3). The other broken lines limit the transitional zones between
    N-MORB, E-MORB + WPT and WPA.

    The solid lines have the coordinates of Wood (1980) listed by Rollinson (1993).
    The limits of the transitional zones are approximate, because they were measured
    in the figure of Rollinson (1993).

    Args:
        kind: Names of the vertices:
            'Th-Hf-Ta' (default): Th (left), Hf/3 (top) and Ta (right).
            'Th-Zr-Nb': Th (left), Zr/117 (top) and Nb/16 (right), for analyses
                without reliable Hf and Ta. It has the same lines, since the factors
                come from Zr/Hf = 39 and Nb/Ta = 16.
        fmt: Overrides for 'title', 'vertsize' (font size of the vertices, 12) and
            'show' (False by default). It is not modified.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the diagram.

    Raises:
        ValueError: If kind is unknown.
    """
    _check_kind(kind)
    fmt_default = {"title": f"{kind} diagram (Wood, 1980)", "vertsize": 12,
                   "show": False}
    fmt = _options("fmt", fmt_default, fmt)

    if ax is None:
        _, ax = plt.subplots(figsize=(7, 6))
    triangle(fmt={"title": fmt["title"], "verts": _KINDS[kind]["verts"],
                  "vertsize": fmt["vertsize"], "show": False}, ax=ax)
    for line in WOOD_LINES:
        triangle_boundary(line, ax=ax)
    for line in WOOD_BROKEN_LINES:
        triangle_boundary(line, ax=ax,
                          fmt={"fmt_plt": {"linestyle": "--", "linewidth": 0.7}})
    for x, y, name in _LABELS:
        ax.text(x, y, name, fontsize=6, ha="center", va="center", clip_on=True)

    if fmt["show"]:
        plt.show()
    return ax


@_track
def wood(data: Union[pd.DataFrame, Sequence[np.ndarray]], kind: str = "Th-Hf-Ta",
         fmt: Optional[Dict[str, Any]] = None, opt: Optional[Dict[str, Any]] = None,
         ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot volcanic rocks on the diagram of Wood (1980).

    According to Rollinson (1993), it can be used with basalts and also with
    intermediate and silicic lavas. Th can be mobile in altered rocks, crystal
    fractionation moves the samples toward Th, and the accumulation of magnetite,
    toward Ta. None of these conditions is checked here.

    Args:
        data: DataFrame with numeric columns, in ppm, of the three elements of the
            diagram: 'Th', 'Hf' and 'Ta', or 'Th', 'Zr' and 'Nb'. Or a sequence of three
            1D arrays, in ppm, in the same order: [Th, Hf, Ta] or [Th, Zr, Nb]. The
            factors of the vertices are applied here. It is not modified. Negative and
            infinite values are taken as missing, with a warning. Samples in which any
            of the elements is missing or zero are not plotted.
        kind: 'Th-Hf-Ta' (default) or 'Th-Zr-Nb' (see wood_diagram).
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
        ValueError: If kind is unknown, if a required column is missing, if
            fmt['groupby'] is one of the elements plotted, if a column used is
            repeated, or if the arrays are not 1D or have different lengths.
    """
    fmt_default = {"groupby": None, "marker": "o", "linestyle": "", "ms": 6,
                   "legend": True, "show": True}
    opt_default = {"dropna": True}
    fmt = _options("fmt", fmt_default, fmt, ("title", "vertsize"))
    opt = _options("opt", opt_default, opt)

    _check_kind(kind)
    elements = list(_KINDS[kind]["elements"])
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
    ax = wood_diagram(kind, fmt=fmt_diagram, ax=ax)
    ternary(plot_data, elements, fmt={**fmt, "triangle": False, "show": False},
            opt={"factors": _KINDS[kind]["factors"], "dropna": opt["dropna"],
                 "report": False}, ax=ax)

    if fmt["show"]:
        plt.show()
    return ax
