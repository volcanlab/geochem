"""Hf-Rb-Ta diagram of Harris et al. (1986) for the tectonic setting of granites."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Union, Optional, Any, Dict, Sequence, Tuple

from .._messages import _source_columns, _notify, _track
from ._common import (_arrays_to_frame, _check_unique, _read_amounts, _missing_message,
                      _options)
from .trivar import ternary, triangle, triangle_boundary


def _crossing(line: Sequence[Sequence[float]],
              other: Sequence[Sequence[float]]) -> Tuple[float, ...]:
    """Return the point (left, top, right), in %, where two ternary lines cross."""
    point = np.cross(np.cross(*np.array(line, dtype=float)),
                     np.cross(*np.array(other, dtype=float)))
    return tuple((100 * point / point.sum()).tolist())


# Points (left, top, right) = (Hf, Rb/30, Ta*3), in %, from fig. 5.27b of Rollinson (1993,
# p. 205), after fig. 6 of Harris et al. (1986). The numbers on its margin are the ends of
# the straight lines, extended to the sides of the triangle
_SYN_TOP = ((35, 65, 0), (0, 77, 23))
_SYN_LATE = ((40, 60, 0), (0, 30, 70))
# The left end has the number 27, but its mark and the line drawn are at 24
_LATE_WITHIN = ((76, 24, 0), (0, 20, 80))
# Left limit of the collisional granites: two lines, almost parallel
_ARC_SYN = ((58.5, 0, 41.5), (0, 95, 5))
_ARC_LATE = ((56, 0, 44), (0, 97.5, 2.5))

_TOP = _crossing(_ARC_SYN, _SYN_TOP)
_MIDDLE = _crossing(_ARC_LATE, _SYN_LATE)
_CORNER = _crossing(_ARC_LATE, _LATE_WITHIN)

# Limit between volcanic-arc and within-plate granites: a curve without coordinates,
# digitized from the same figure (about +/- 0.5 %). It ends on the line _ARC_LATE
_CURVE = ((71.0, 7.2, 21.8), (67.3, 10.1, 22.6), (64.4, 12.5, 23.1), (61.5, 14.6, 23.9),
          (58.6, 16.8, 24.6), (55.9, 18.6, 25.5), (53.3, 20.4, 26.3), (50.7, 21.9, 27.4),
          (48.2, 23.4, 28.4), (45.8, 24.7, 29.5), (43.5, 25.7, 30.8),
          _crossing(_ARC_LATE, ((73.3, 26.7, 0), (0, 26.7, 73.3))))

HARRIS_LINES = (
    (_CORNER, _MIDDLE, _TOP, _SYN_TOP[1]),
    (_MIDDLE, _SYN_LATE[1]),
    (_CORNER, _LATE_WITHIN[1]),
    _CURVE,
)

# Corners of each field, with the same points as the lines. The curve of the figure does
# not reach the base, so the two fields that it separates are not divided below its end
HARRIS_FIELDS = {
    "Volcanic-arc": (*_CURVE, _MIDDLE, _TOP, _SYN_TOP[1], (0, 100, 0), (92.8, 7.2, 0)),
    "Syn-collisional": (_MIDDLE, _TOP, _SYN_TOP[1], _SYN_LATE[1]),
    "Late and post-collisional": (_CORNER, _MIDDLE, _SYN_LATE[1], _LATE_WITHIN[1]),
    "Within-plate": (*_CURVE, _CORNER, _LATE_WITHIN[1], (0, 7.2, 92.8)),
    "Volcanic-arc or within-plate": ((100, 0, 0), (92.8, 7.2, 0), _CURVE[0],
                                     (0, 7.2, 92.8), (0, 0, 100)),
}

# Elements in the order of the vertices (left, top, right), and their factors and names
_ELEMENTS = ("Hf", "Rb", "Ta")
_FACTORS = (1, 1 / 30, 3)
_VERTS = ("Hf", "Rb/30", "Ta*3")

# Center of the field names, in the coordinates of convert_abc_to_xy
_LABELS = ((0.33, 0.33, "Volcanic-arc"), (0.59, 0.5, "Syn-\ncollisional"),
           (0.6, 0.265, "Late and post-\ncollisional"), (0.62, 0.115, "Within-plate"))


def harris_diagram(fmt: Optional[Dict[str, Any]] = None,
                   ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the fields of the diagram of Harris et al. (1986), without data.

    The vertices are Hf (left), Rb/30 (top) and Ta*3 (right). The fields are those of
    volcanic-arc, syn-collisional, late and post-collisional, and within-plate granites.

    The lines are those of Rollinson (1993, fig. 5.27b). The curve between volcanic-arc
    and within-plate granites was digitized, and ends at Rb/30 = 7.2 %, as in the
    figure: below it, these two fields are not divided.

    Args:
        fmt: Overrides for 'title', 'vertsize' (font size of the vertices, 12) and
            'show' (False by default). It is not modified.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the diagram.
    """
    fmt_default = {"title": "Hf-Rb-Ta diagram (Harris et al., 1986)",
                   "vertsize": 12, "show": False}
    fmt = _options("fmt", fmt_default, fmt)

    if ax is None:
        _, ax = plt.subplots(figsize=(7, 6))
    triangle(fmt={"title": fmt["title"], "verts": _VERTS,
                  "vertsize": fmt["vertsize"], "show": False}, ax=ax)
    for line in HARRIS_LINES:
        triangle_boundary(line, ax=ax)
    for x, y, name in _LABELS:
        ax.text(x, y, name, fontsize=8, ha="center", va="center", clip_on=True)

    if fmt["show"]:
        plt.show()
    return ax


@_track
def harris(data: Union[pd.DataFrame, Sequence[np.ndarray]],
            fmt: Optional[Dict[str, Any]] = None,
            opt: Optional[Dict[str, Any]] = None,
            ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot granites on the diagram of Harris et al. (1986).

    The composition of the samples is not checked here. The diagram is for
    intermediate and acid intrusive rocks.

    Args:
        data: DataFrame with the numeric columns 'Hf', 'Rb' and 'Ta', in ppm, or a
            sequence of three 1D arrays, in ppm, in this order: [Hf, Rb, Ta]. The
            factors of the vertices (Hf, Rb/30 and Ta*3) are applied here. It is not
            modified. Negative and infinite values are taken as missing, with a warning.
            Samples in which any of the elements is missing or zero are not plotted.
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
    ax = harris_diagram(fmt=fmt_diagram, ax=ax)
    ternary(plot_data, elements, fmt={**fmt, "triangle": False, "show": False},
            opt={"factors": _FACTORS, "dropna": opt["dropna"], "report": False}, ax=ax)

    if fmt["show"]:
        plt.show()
    return ax
