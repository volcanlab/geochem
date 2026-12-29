"""Diagrams of Pearce and Cann (1973) for the tectonic setting of basalts."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Union, Optional, Any, Dict, Sequence, Tuple

from .._messages import _source_columns, _notify, _track
from ._common import (_add_groups, _arrays_to_frame, _check_unique, _missing_message,
                      _options, _read_amounts, _titanium_ppm, _widen)
from .scatter import scatter
from .trivar import ternary, triangle, triangle_boundary

# Coordinates of Pearce and Cann (1973) listed by Rollinson (1993, captions of figs.
# 5.1-5.3, p. 176-178). Ternary points are (left, top, right), in %, after
# multiplying by the factors: (Zr, Ti/100, Y*3) and (Zr, Ti/100, Sr/2). The points of
# Ti-Zr are (Zr, Ti), in ppm. Two points do not come directly from the lists:
#   Ti-Zr-Y, point 12: the caption has Ti/100 = 42.5, Zr = 30 and Y*3 = 37.5, which
#     add up to 110. Y*3 = 27.5 gives 100 and agrees with fig. 5.1, where the point
#     measured on the scanned page is (29.7, 42.6, 27.6).
#   Ti-Zr-Sr, between points 10 and 7: fig. 5.3 has a vertex without number, not
#     listed. (20, 16, 64) is approximate: it was measured on the scanned page, with
#     an affine fit to the 11 listed points, which gives (20.10, 15.87, 64.03). A fit
#     to the lines gives (20.8, 16.8, 62.5), so the error is about 1-2 %.
#     As a check, K. Hollocher (Union College) digitized it as (20, 18, 62).
PEARCE_CANN_LINES = {
    "Ti-Zr-Y": (
        # Outline: points 1 to 10
        ((55.5, 24, 20.5), (59, 28, 13), (38.5, 50, 11.5), (24, 48, 28),
         (20.5, 39, 40.5), (26, 30, 44), (40, 19, 41), (55, 10, 35), (62.5, 10, 27.5),
         (63, 16, 21), (55.5, 24, 20.5)),
        # Within-plate basalts - other basalts: points 1, 11, 12 and 4
        ((55.5, 24, 20.5), (45, 29.5, 25.5), (30, 42.5, 27.5), (24, 48, 28)),
        # Island-arc tholeiites - shared field: points 12 and 6
        ((30, 42.5, 27.5), (26, 30, 44)),
        # Shared field - calc-alkali basalts: points 11 and 7
        ((45, 29.5, 25.5), (40, 19, 41)),
    ),
    "Ti-Zr-Sr": (
        # Outline: points 1 to 9
        ((55, 31, 14), (45.5, 40, 14.5), (33, 45, 22), (27, 41, 32), (15.5, 34, 50.5),
         (11, 20.5, 68.5), (15, 5, 80), (53, 9.5, 37.5), (53.5, 24, 22.5),
         (55, 31, 14)),
        # MORB - calc-alkali basalts and island-arc tholeiites: points 9, 10, 11 and 4
        ((53.5, 24, 22.5), (35, 24, 41), (28, 31, 41), (27, 41, 32)),
        # Island-arc tholeiites - calc-alkali basalts: point 10, vertex without number
        # and point 7
        ((35, 24, 41), (20, 16, 64), (15, 5, 80)),
    ),
    "Ti-Zr": (
        # Island-arc tholeiites, over the field of MORB: points 11, 1, 2, 3 and 15
        ((65, 2400), (12, 1700), (18, 4600), (52, 8500), (78, 6400)),
        # MORB: points 12, 13, 14, 4, 5, 6 and 7
        ((39, 3100), (31, 4100), (42, 6000), (84, 10400), (131, 13000), (167, 10900),
         (135, 7100)),
        # Lower limit of MORB and of the shared field: points 12, 17, 15, 18, 16 and 7
        ((39, 3100), (65, 5400), (78, 6400), (89, 7400), (113, 7400), (135, 7100)),
        # Calc-alkali basalts: points 7, 8, 9, 10, 11 and 17
        ((135, 7100), (192, 6600), (190, 3400), (113, 2400), (65, 2400), (65, 5400)),
    ),
}

# Elements in the order of the vertices (left, top, right) or of the axes (x, y),
# factors and names of the vertices, and center of the field names (x, y, name). In
# the ternary diagrams, x and y are the coordinates of convert_abc_to_xy. 'note' is
# the position of _SHARED_FIELD, which explains the name of the shared field, as
# fractions of the axes: it does not move when they are extended.
_KINDS = {
    "Ti-Zr-Y": {
        "elements": ("Zr", "Ti", "Y"), "factors": (1, 1 / 100, 3),
        "verts": ("Zr", "Ti/100", "Y*3"),
        "labels": ((0.385, 0.34, "WPB"), (0.55, 0.343, "IAT"),
                   (0.495, 0.262, "B"), (0.385, 0.16, "CAB")),
        "note": (0.5, 0.045, "center"),
    },
    "Ti-Zr-Sr": {
        "elements": ("Zr", "Ti", "Sr"), "factors": (1, 1 / 100, 1 / 2),
        "verts": ("Zr", "Ti/100", "Sr/2"),
        "labels": ((0.43, 0.295, "MORB"), (0.655, 0.22, "IAT"), (0.53, 0.14, "CAB")),
    },
    "Ti-Zr": {
        "elements": ("Zr", "Ti"), "xlim": (0, 200), "ylim": (0, 14000),
        "labels": ((26, 2900, "IAT"), (54, 5850, "B"), (118, 9700, "MORB"),
                   (125, 4800, "CAB")),
        "note": (0.02, 0.96, "left"),
    },
}

_SHARED_FIELD = "B: MORB, IAT or CAB"

# CaO + MgO (wt%) of the basalts used by Pearce and Cann (1973)
_BASALT_RANGE = (12, 20)


def _check_kind(kind: str) -> None:
    """Raise ValueError if kind is not one of the diagrams."""
    if not isinstance(kind, str) or kind not in _KINDS:
        raise ValueError(f"Unknown kind '{kind}'. Expected one of: "
                         f"{', '.join(_KINDS)}")


def _set_axis_labels(ax: plt.Axes) -> None:
    """Write the axis labels of the Ti-Zr diagram."""
    ax.set_xlabel("Zr (ppm)")
    ax.set_ylabel("Ti (ppm)")


def _concentrations(data: pd.DataFrame, kind: str, groupby: Any
                    ) -> Tuple[pd.DataFrame, Optional[pd.Series]]:
    """
    Check the columns and return the elements of the diagram, in ppm.

    It also returns whether each sample has CaO + MgO inside _BASALT_RANGE, or None if
    data does not have one column of each.
    """
    elements = list(_KINDS[kind]["elements"])
    others = [element for element in elements if element != "Ti"]
    titanium = [col for col in ("Ti", "TiO2") if col in data.columns]
    missing = [col for col in others if col not in data.columns]
    if not titanium:
        missing.append("TiO2 (or Ti)")
    if missing:
        raise ValueError(f"Required columns not found: {', '.join(missing)}")
    _check_unique(data, others + titanium + [groupby])
    _source_columns(others + titanium)

    table = data[others + titanium]
    has_range = all(col in data.columns and not isinstance(data[col], pd.DataFrame)
                    for col in ("CaO", "MgO"))
    if has_range:
        # Text that is not a number does not stop a diagram that does not use CaO or MgO
        table = table.assign(**{col: pd.to_numeric(data[col], errors="coerce")
                                for col in ("CaO", "MgO")})
    values = _read_amounts(table).reset_index(drop=True)
    in_range = None
    if has_range:
        total = values["CaO"] + values["MgO"]
        in_range = (total > _BASALT_RANGE[0]) & (total < _BASALT_RANGE[1])
    values["Ti"] = _titanium_ppm(values)
    return values[elements], in_range


def pearce_cann_diagram(kind: str, fmt: Optional[Dict[str, Any]] = None,
                        ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the fields of a diagram of Pearce and Cann (1973) for basalts, without data.

    The fields are IAT (island-arc tholeiites), CAB (calc-alkali basalts), MORB
    (mid-ocean ridge basalts) and WPB (within-plate basalts). Field B is shared by
    MORB, IAT and CAB. The boundaries have the coordinates of Pearce and
    Cann (1973) listed by Rollinson (1993).

    Args:
        kind: Diagram to draw:
            'Ti-Zr-Y': ternary, with Zr (left), Ti/100 (top) and Y*3 (right). It
                separates the within-plate basalts.
            'Ti-Zr-Sr': ternary, with Zr (left), Ti/100 (top) and Sr/2 (right). Only
                for fresh rocks, because alteration can change Sr. It has no WPB
                field.
            'Ti-Zr': Ti against Zr, in ppm. It has no WPB field.
        fmt: Overrides for 'title', 'vertsize' (font size of the vertices, 12) and
            'show' (False by default). It is not modified.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the diagram.

    Raises:
        ValueError: If kind is unknown.
    """
    _check_kind(kind)
    fmt_default = {"title": f"{kind} diagram for basalts (Pearce and Cann, 1973)",
                   "vertsize": 12, "show": False}
    fmt = _options("fmt", fmt_default, fmt)

    if kind == "Ti-Zr":
        if ax is None:
            _, ax = plt.subplots()
        for line in PEARCE_CANN_LINES[kind]:
            ax.plot(*zip(*line), "-k", linewidth=1)
        ax.set_xlim(_KINDS[kind]["xlim"])
        ax.set_ylim(_KINDS[kind]["ylim"])
        _set_axis_labels(ax)
        ax.set_title(fmt["title"])
    else:
        if ax is None:
            # The names of the smallest fields need more space than the default size
            _, ax = plt.subplots(figsize=(7, 6))
        triangle(fmt={"title": fmt["title"], "verts": _KINDS[kind]["verts"],
                      "vertsize": fmt["vertsize"], "show": False}, ax=ax)
        for line in PEARCE_CANN_LINES[kind]:
            triangle_boundary(line, ax=ax)
    # The narrow IAT field of Ti-Zr-Y needs a smaller size
    fontsize = 7 if kind == "Ti-Zr" else 6
    for x, y, name in _KINDS[kind]["labels"]:
        ax.text(x, y, name, fontsize=fontsize, ha="center", va="center", clip_on=True)
    if "note" in _KINDS[kind]:
        x, y, align = _KINDS[kind]["note"]
        ax.text(x, y, _SHARED_FIELD, fontsize=7, ha=align, va="center",
                transform=ax.transAxes)

    if fmt["show"]:
        plt.show()
    return ax


@_track
def pearce_cann(data: Union[pd.DataFrame, Sequence[np.ndarray]], kind: str,
                fmt: Optional[Dict[str, Any]] = None,
                opt: Optional[Dict[str, Any]] = None,
                ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot basalts on a diagram of Pearce and Cann (1973).

    The diagrams were made for basalts with CaO + MgO between 12 and 20 wt%. Rollinson
    (1993) limits them to tholeiitic basalts, and recommends leaving out the alkali
    basalts (low Y/Nb) and the rocks with many cumulate crystals. Of these conditions,
    only CaO + MgO is checked here.

    Args:
        data: DataFrame with numeric columns of Zr and, according to the diagram, Y or
            Sr, in ppm, and titanium as 'TiO2' (wt%) or 'Ti' (ppm). If it has both, Ti
            is used, and TiO2 only in the samples without a positive Ti. TiO2 is
            converted with Ti (ppm) = 5995 TiO2 (wt%). Or a sequence of 1D arrays, in
            ppm: [Zr, Ti, Y], [Zr, Ti, Sr] or [Zr, Ti]. The factors of the vertices are
            applied here. It is not modified, and the values are not normalized to 100
            wt%. Negative and infinite values are taken as missing, with a warning.
            Samples in which any of the elements is missing or zero are not plotted.
        kind: 'Ti-Zr-Y', 'Ti-Zr-Sr' or 'Ti-Zr' (see pearce_cann_diagram).
        fmt: Overrides for 'title', 'vertsize', 'groupby', 'marker', 'linestyle', 'ms',
            'legend' and 'show' (True by default). It is not modified. Samples without a
            'groupby' value are in the group 'Others'.
        opt: Overrides for the data processing. It is not modified.
            'basalt_range' (False): plot only the samples with 12 < CaO + MgO < 20
                wt%, without normalizing. It needs a DataFrame with 'CaO' and 'MgO';
                samples that lack any of them are left out. If False, a message says
                how many samples are outside, when the DataFrame has both columns.
            'dropna' (True): drop samples without a valid value of each element.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the plot. The axes of 'Ti-Zr' are those of
        pearce_cann_diagram, extended if any sample falls outside.

    Raises:
        TypeError: If data is neither a DataFrame nor a sequence with one item for
            each element.
        ValueError: If kind is unknown, if a required column is missing, if
            fmt['groupby'] is one of the elements plotted, if a column used is
            repeated, or if the arrays are not 1D or have different lengths.
    """
    fmt_default = {"groupby": None, "marker": "o", "linestyle": "", "ms": 6,
                   "legend": True, "show": True}
    opt_default = {"basalt_range": False, "dropna": True}
    others = ("title", "vertsize", "grid") if kind == "Ti-Zr" else ("title", "vertsize")
    fmt = _options("fmt", fmt_default, fmt, others)
    opt = _options("opt", opt_default, opt)

    _check_kind(kind)
    elements = list(_KINDS[kind]["elements"])
    groupby = fmt["groupby"]
    if groupby in elements:
        raise ValueError(f"fmt['groupby'] cannot be '{groupby}': it is an axis of "
                         "the diagram. Use another column to group the samples.")

    in_range = None
    if isinstance(data, pd.DataFrame):
        values, in_range = _concentrations(data, kind, groupby)
        if opt["basalt_range"]:
            missing_cols = [col for col in ("CaO", "MgO") if col not in data.columns]
            if missing_cols:
                raise ValueError("opt['basalt_range'] needs columns not found: "
                                 f"{', '.join(missing_cols)}")
            _check_unique(data, ["CaO", "MgO"])
    elif isinstance(data, (list, tuple)) and len(data) == len(elements):
        if opt["basalt_range"]:
            raise ValueError("opt['basalt_range'] needs a DataFrame with 'CaO' and "
                             "'MgO'")
        values = _arrays_to_frame(elements, data)
    else:
        raise TypeError("data must be a DataFrame or a sequence "
                        f"[{', '.join(elements)}]")

    total = len(values)
    zero = (values == 0).any(axis=1).sum()
    values = values.mask(values == 0)
    missing = values.isnull().any(axis=1)
    if missing.any():
        message = _missing_message(missing.sum(), total, elements, opt["dropna"])
        if zero > 0:
            message += (f" Of these, {zero} have zeros, which are not valid in these "
                        "diagrams.")
        _notify(
            "missing_value",
            message,
            mask=missing,
            columns=elements,
            dropped=opt["dropna"],
        )
    if in_range is not None and (~in_range & ~missing).any():
        low, high = _BASALT_RANGE
        message = (f"{(~in_range & ~missing).sum()} samples out of {total} do not have "
                   f"CaO + MgO between {low} and {high} wt%, the range of these "
                   "diagrams")
        if opt["basalt_range"]:
            _notify(
                "basalt_range",
                f"{message}, and are not plotted.",
                mask=~in_range & ~missing,
                reason=opt["basalt_range"],
                columns=["CaO", "MgO"],
            )
            # The rows are kept, as NaN, so that every group has its color
            values = values.mask(~in_range)
        else:
            _notify(
                "basalt_range",
                f"Warning: {message}. Use opt={{'basalt_range': True}} to leave "
                "them out.",
                mask=~in_range & ~missing,
                reason=opt["basalt_range"],
                columns=["CaO", "MgO"],
            )

    plot_data = values.copy()
    if kind == "Ti-Zr":
        _add_groups(plot_data, data, groupby)
    elif isinstance(data, pd.DataFrame) and groupby is not None and (
        groupby in data.columns
    ):
        # ternary reports the samples without a group
        plot_data[groupby] = data[groupby].reset_index(drop=True)

    fmt_diagram = {key: fmt[key] for key in ("title", "vertsize") if key in fmt}
    ax = pearce_cann_diagram(kind, fmt=fmt_diagram, ax=ax)

    if kind == "Ti-Zr":
        points = plot_data.dropna(subset=elements)
        # scatter writes its own title and axis labels
        fmt_samples = {key: fmt[key] for key in fmt if key != "vertsize"}
        scatter(plot_data, *elements,
                fmt={**fmt_samples, "title": ax.get_title(), "show": False},
                opt={"dropna": opt["dropna"], "report": False}, ax=ax)
        _set_axis_labels(ax)
        if len(points) > 0:
            ax.set_xlim(_widen(ax.get_xlim(), points["Zr"].to_numpy()))
            ax.set_ylim(_widen(ax.get_ylim(), points["Ti"].to_numpy()))
    else:
        ternary(plot_data, elements, fmt={**fmt, "triangle": False, "show": False},
                opt={"factors": _KINDS[kind]["factors"], "dropna": opt["dropna"],
                     "report": False}, ax=ax)

    if fmt["show"]:
        plt.show()
    return ax
