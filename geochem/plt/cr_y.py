"""Cr-Y diagram of Pearce (1982) for the tectonic setting of basalts."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Union, Optional, Any, Dict, Sequence

from ._common import (_arrays_to_frame, _check_unique, _finite, _options,
                      _report_missing, _widen_log)
from .scatter import scatter

# All points are (Y, Cr), in ppm. They were measured on the scanned page of Rollinson
# (1993, fig. 5.12a, p. 188), after Pearce (1982, fig. 2), so they are approximate: the
# error is about 3 % of each value. The numbers printed on the axes of the figure were
# used where they mark a line: Y = 11, 27, 40 and 47 at Cr = 10, and Cr = 68, 900 and
# 1400. The slope of the vertical axis in the scan was corrected.

# Upper left part of the outline, shared by MORB and WPB, from bottom to top
_SHARED = (
    (19.3, 336), (18.6, 398), (17.8, 471), (17.2, 535), (16.8, 607), (16.7, 647),
    (16.8, 690), (17, 735), (17.7, 783), (18.5, 831), (19.5, 862), (20.6, 876),
    (22.1, 900), (24.1, 886), (26.7, 864),
)

# Outlines of the fields. MORB is closed. VAB and WPB are open at the bottom, Cr = 10,
# where the figure ends
CR_Y_FIELDS = {
    "VAB": (
        (11, 10), (10.7, 12), (10.5, 15), (10.3, 17), (10, 20), (9.8, 26), (9.53, 34),
        (9.36, 44), (9.2, 56), (9.13, 73), (9.11, 94), (9.14, 132), (9.22, 170),
        (9.39, 219), (9.67, 282), (9.81, 396), (9.85, 533), (10, 688), (10.2, 833),
        (10.4, 946), (10.8, 1070), (11, 1140), (11.6, 1270), (12.3, 1350), (12.9, 1390),
        (13.6, 1400), (14.4, 1400), (15.6, 1400), (16.8, 1340), (17.7, 1300),
        (18, 1220), (18.4, 1080), (18.5, 948), (18.7, 890), (19.3, 690), (20, 570),
        (20.9, 442), (21.9, 366), (23, 309), (25.1, 240), (26, 220), (27.8, 186),
        (29.9, 144), (31.2, 122), (32.7, 94), (34, 73), (35, 57), (35.8, 40),
        (36.7, 26), (37.4, 21), (38.1, 16), (39, 12), (40, 10),
    ),
    "MORB": (
        *_SHARED,
        (29.6, 842), (32.9, 794), (36.5, 754), (38.4, 726), (40.4, 693), (44.8, 617),
        (49.7, 535), (55, 445), (58.2, 400), (60.9, 338), (63, 285), (64.2, 241),
        (65.4, 187), (65.8, 139), (64.9, 103), (63.8, 87), (63.1, 80), (61.4, 73),
        (59.8, 70), (56.7, 68), (51.1, 68), (43.7, 68), (35.4, 68), (30.3, 68),
        (27.3, 69), (25.9, 69), (24.4, 75), (23.9, 80), (23.4, 94), (23.1, 112),
        (22.1, 144), (21.4, 186), (20.6, 239),
        _SHARED[0],
    ),
    "WPB": (
        (27, 10), (26.1, 12), (25.6, 13), (25.2, 15), (25, 17), (24.9, 21), (24.8, 24),
        (25.3, 29), (25.6, 37), (25.8, 44), (25.7, 52), (25.6, 62), (25.3, 73),
        (24.9, 87), (24.5, 103), (23.9, 122), (23.3, 144), (22.4, 186), (21.2, 239),
        *_SHARED,
        (29.3, 785), (30.5, 737), (31.5, 692), (32.5, 649), (34, 572), (35.5, 504),
        (36.8, 434), (38.7, 337), (40.4, 261), (41.5, 186), (42.5, 144), (43.5, 122),
        (45.1, 103), (46.4, 87), (48.5, 73), (50, 62), (51.5, 52), (52.4, 44),
        (53.4, 37), (53.8, 29), (53.4, 24), (52.2, 21), (50.8, 17), (48.9, 15),
        (48, 12), (47, 10),
    ),
}

# The fields overlap, so each one has its own line and the color of its name: line
# style, color, position of the text, and end of its line (None without line). The
# colors are not in tab10, which has those of the groups of samples. MORB is the last
# one, so it is visible in the part of the outline that it shares with WPB
_FIELD_STYLES = {
    "VAB": ("--", "navy", (15, 60), None),
    "WPB": ("-", "saddlebrown", (78, 30), (47, 30)),
    "MORB": ("-", "darkgreen", (78, 800), (53, 350)),
}

_XLIM, _YLIM = (5, 100), (10, 2000)
_X, _Y = "Y", "Cr"


def _set_axis_labels(ax: plt.Axes) -> None:
    """Write the axis labels of the diagram."""
    ax.set_xlabel("Y (ppm)")
    ax.set_ylabel("Cr (ppm)")


def cr_y_diagram(fmt: Optional[Dict[str, Any]] = None,
                 ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the fields of the Cr-Y diagram of Pearce (1982), without data.

    The fields are VAB (volcanic-arc basalts, broken line), MORB (mid-ocean ridge
    basalts) and WPB (within-plate basalts). Both axes are logarithmic, in ppm. The
    three fields overlap: MORB and VAB in a narrow band, and WPB with both. MORB and WPB
    share the upper left part of their outlines, drawn with the color of MORB. The
    fields are approximate: they were measured in the figure of Rollinson (1993), which
    ends at Cr = 10 ppm.

    Args:
        fmt: Overrides for 'title' and 'show' (False by default). It is not modified.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the diagram.
    """
    fmt_default = {"title": "Cr-Y diagram (Pearce, 1982)", "show": False}
    fmt = _options("fmt", fmt_default, fmt)

    if ax is None:
        _, ax = plt.subplots()

    ax.set_xscale("log")
    ax.set_yscale("log")
    for name, (linestyle, color, position, end) in _FIELD_STYLES.items():
        ax.plot(*zip(*CR_Y_FIELDS[name]), linestyle=linestyle, color=color, linewidth=1)
        arrow = {"arrowstyle": "-", "linewidth": 0.8, "color": color}
        ax.annotate(name, xy=end or position, xytext=position, fontsize=9, color=color,
                    ha="center", va="center", annotation_clip=True, clip_on=True,
                    arrowprops=arrow if end else None)

    ax.set_xlim(_XLIM)
    ax.set_ylim(_YLIM)
    _set_axis_labels(ax)
    ax.set_title(fmt["title"])

    if fmt["show"]:
        plt.show()
    return ax


def cr_y(data: Union[pd.DataFrame, Sequence[np.ndarray]],
         fmt: Optional[Dict[str, Any]] = None,
         opt: Optional[Dict[str, Any]] = None,
         ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot basalts on the Cr-Y diagram of Pearce (1982).

    The composition of the samples is not checked here.

    Args:
        data: DataFrame with the numeric columns 'Y' and 'Cr', in ppm, or a sequence of
            two 1D arrays, in ppm, in this order: [Y, Cr]. It is not modified. Infinite
            values are treated as missing. Samples in which any of the elements is
            missing, zero or negative are not plotted.
        fmt: Overrides for 'title', 'groupby', 'marker', 'linestyle', 'ms', 'legend'
            and 'show' (True by default). It is not modified.
        opt: Overrides for 'dropna' (True): drop samples without a valid value of each
            element. It is not modified.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the plot. The axes are those of cr_y_diagram, extended if
        any sample falls outside. The fields are not extended.

    Raises:
        TypeError: If data is neither a DataFrame nor a two-item sequence.
        ValueError: If a required column is missing, if fmt['groupby'] is one of the
            axes, if a column used is repeated, or if the arrays are not 1D or have
            different lengths.
    """
    fmt_default = {"groupby": None, "marker": "o", "linestyle": "", "ms": 6,
                   "legend": True, "show": True}
    fmt = _options("fmt", fmt_default, fmt, ("title", "grid"))
    opt = _options("opt", {"dropna": True}, opt)

    elements = [_X, _Y]
    groupby = fmt["groupby"]
    if groupby in elements:
        raise ValueError(f"fmt['groupby'] cannot be '{groupby}': it is an axis of "
                         "the diagram. Use another column to group the samples.")

    if isinstance(data, pd.DataFrame):
        missing = [col for col in elements if col not in data.columns]
        if missing:
            raise ValueError(f"Required columns not found: {', '.join(missing)}")
        _check_unique(data, elements + [groupby])
        values = _finite(data[elements])
    elif isinstance(data, (list, tuple)) and len(data) == 2:
        values = _arrays_to_frame(elements, data)
    else:
        raise TypeError("data must be a DataFrame or a sequence [Y, Cr]")

    not_positive = (values <= 0).any(axis=1).sum()
    # The rows are kept, as NaN, so that every group has its color
    plot_data = values.mask(values <= 0)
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

    ax = cr_y_diagram({"title": fmt["title"]} if "title" in fmt else None, ax)

    # scatter writes its own title and axis labels
    scatter(plot_data, _X, _Y, fmt={**fmt, "title": ax.get_title(), "show": False},
            opt={"dropna": opt["dropna"], "report": False}, ax=ax)
    _set_axis_labels(ax)

    # Only the samples drawn: with both values and, when grouping, with a group
    points = plot_data.dropna()
    if len(points) > 0:
        ax.set_xlim(_widen_log(ax.get_xlim(), points[_X].to_numpy()))
        ax.set_ylim(_widen_log(ax.get_ylim(), points[_Y].to_numpy()))

    if fmt["show"]:
        plt.show()
    return ax
