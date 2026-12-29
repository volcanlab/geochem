"""La-Y-Nb diagram of Cabanis and Lecolle (1989) for the tectonic setting of basalts."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Union, Optional, Any, Dict, Sequence, Tuple

from .._messages import _source_columns, _notify, _track
from ._common import (_arrays_to_frame, _check_unique, _read_amounts, _missing_message,
                      _options)
from .trivar import ternary, triangle, triangle_boundary

# Points (left, top, right) = (La/10, Y/15, Nb/8), in %, from the numbers on the margin
# of fig. 5.11 of Rollinson (1993, p. 187), after Cabanis and Lecolle (1989)
CABANIS_LINES = (
    # Field 1 - fields 2 and 3: from the vertex Y/15 to La/10 = 62 on the base
    ((0, 100, 0), (62, 0, 38)),
    # Field 2 - field 3: from the point of that line with Y/15 = 80 (its label, 20, is
    # 100 - Y/15) to La/10 = 38 on the base
    ((12.4, 80, 7.6), (38, 0, 62)),
)


def _normal_end(start: Sequence[float],
                line: Sequence[Sequence[float]]) -> Tuple[float, ...]:
    """
    Return where the normal to a side of the triangle, at start, cuts a line.

    Args:
        start: Point (left, top, right) on a side, so one of its components is zero.
        line: Two points (left, top, right). All of them add up to 100.
    """
    # Along the normal to a side, the difference of its two components is constant
    first, second = [i for i in range(3) if start[i] != 0]
    begin, end = np.array(line, dtype=float)
    fraction = ((start[first] - start[second] - begin[first] + begin[second])
                / (end[first] - end[second] - begin[first] + begin[second]))
    return tuple((begin + fraction * (end - begin)).tolist())


# Broken lines of the same figure. According to its caption, they are normal to the sides
# of the triangle. Only their ends on the sides are given, so the other ends are
# calculated: they are the intersections with the solid lines.
CABANIS_BROKEN_LINES = (
    # 1C - 1B and 1B - 1A: from La/10 = 32 and 43 on the left side
    ((32, 68, 0), _normal_end((32, 68, 0), CABANIS_LINES[0])),
    ((43, 57, 0), _normal_end((43, 57, 0), CABANIS_LINES[0])),
    # 2B - 2A: normal to the right side at Nb/8 = 32, drawn only inside field 2
    (_normal_end((0, 68, 32), CABANIS_LINES[0]),
     _normal_end((0, 68, 32), CABANIS_LINES[1])),
    # 3D - 3C, 3C - 3B and 3B - 3A: from Nb/8 = 24, 40 and 58 on the right side
    ((0, 76, 24), _normal_end((0, 76, 24), CABANIS_LINES[1])),
    ((0, 60, 40), _normal_end((0, 60, 40), CABANIS_LINES[1])),
    ((0, 42, 58), _normal_end((0, 42, 58), CABANIS_LINES[1])),
)

# Corners of each field, with the same points as the lines
(_L32, _L43, _R32, _R24, _R40, _R58) = CABANIS_BROKEN_LINES
_TOP, _BASE_62 = CABANIS_LINES[0]
_FORK, _BASE_38 = CABANIS_LINES[1]
CABANIS_FIELDS = {
    "1A": ((100, 0, 0), *_L43, _BASE_62),
    "1B": (_L43[0], *_L32, _L43[1]),
    "1C": (_L32[0], _TOP, _L32[1]),
    "2A": (_BASE_62, *_R32, _BASE_38),
    "2B": (_R32[0], _FORK, _R32[1]),
    "3A": (_BASE_38, _R58[1], _R58[0], (0, 0, 100)),
    "3B": (_R58[1], _R40[1], _R40[0], _R58[0]),
    "3C": (_R40[1], _R24[1], _R24[0], _R40[0]),
    "3D": (_R24[1], _FORK, _TOP, _R24[0]),
}

# Elements in the order of the vertices (left, top, right), and their factors and names
_ELEMENTS = ("La", "Y", "Nb")
_FACTORS = (1 / 10, 1 / 15, 1 / 8)
_VERTS = ("La/10", "Y/15", "Nb/8")

# Center of the field names, in the coordinates of convert_abc_to_xy
_LABELS = ((0.27, 0.23, "1A"), (0.38, 0.5, "1B"), (0.43, 0.64, "1C"),
           (0.49, 0.25, "2A"), (0.483, 0.53, "2B"), (0.74, 0.17, "3A"),
           (0.65, 0.385, "3B"), (0.587, 0.547, "3C"), (0.535, 0.69, "3D"))


def cabanis_diagram(fmt: Optional[Dict[str, Any]] = None,
                    ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the fields of the diagram of Cabanis and Lecolle (1989), without data.

    The vertices are La/10 (left), Y/15 (top) and Nb/8 (right). The fields are:
        1, volcanic-arc basalts: 1A, calc-alkali basalts; 1C, volcanic-arc tholeiites;
            1B, overlap between 1A and 1C.
        2, continental basalts: 2A, continental basalts; 2B, back-arc basin basalts
            (less well defined).
        3, oceanic basalts: 3A, alkali basalts from intercontinental rift; 3B and 3C,
            enriched and weakly enriched E-type mid-ocean ridge basalts (MORB); 3D,
            N-type MORB.

    The lines are those of Rollinson (1993, fig. 5.11): solid between the three main
    fields, and broken between their subdivisions.

    Args:
        fmt: Overrides for 'title', 'vertsize' (font size of the vertices, 12) and
            'show' (False by default). It is not modified.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the diagram.
    """
    fmt_default = {"title": "La-Y-Nb diagram (Cabanis and Lecolle, 1989)",
                   "vertsize": 12, "show": False}
    fmt = _options("fmt", fmt_default, fmt)

    if ax is None:
        _, ax = plt.subplots(figsize=(7, 6))
    triangle(fmt={"title": fmt["title"], "verts": _VERTS,
                  "vertsize": fmt["vertsize"], "show": False}, ax=ax)
    for line in CABANIS_LINES:
        triangle_boundary(line, ax=ax)
    for line in CABANIS_BROKEN_LINES:
        triangle_boundary(line, ax=ax, fmt={"fmt_plt": {"linestyle": "--"}})
    for x, y, name in _LABELS:
        ax.text(x, y, name, fontsize=8, ha="center", va="center", clip_on=True)

    if fmt["show"]:
        plt.show()
    return ax


@_track
def cabanis(data: Union[pd.DataFrame, Sequence[np.ndarray]],
            fmt: Optional[Dict[str, Any]] = None,
            opt: Optional[Dict[str, Any]] = None,
            ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot basalts on the diagram of Cabanis and Lecolle (1989).

    The composition of the samples is not checked here.

    Args:
        data: DataFrame with the numeric columns 'La', 'Y' and 'Nb', in ppm, or a
            sequence of three 1D arrays, in ppm, in this order: [La, Y, Nb]. The factors
            of the vertices (La/10, Y/15 and Nb/8) are applied here. It is not modified.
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
    ax = cabanis_diagram(fmt=fmt_diagram, ax=ax)
    ternary(plot_data, elements, fmt={**fmt, "triangle": False, "show": False},
            opt={"factors": _FACTORS, "dropna": opt["dropna"], "report": False}, ax=ax)

    if fmt["show"]:
        plt.show()
    return ax
