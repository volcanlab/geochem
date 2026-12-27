"""Ti-V diagram of Shervais (1982) for the tectonic setting of basalts."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Union, Optional, Any, Dict, Sequence

from ._common import (_arrays_to_frame, _check_unique, _finite, _options,
                      _report_missing, _titanium_ppm, _widen)
from .scatter import scatter

# Ti/V ratios of the lines that divide the diagram, with both elements in ppm
SHERVAIS_RATIOS = (10, 20, 50, 100)

# Closed fields, as (Ti/1000, V), in ppm. They enclose the samples compiled by Shervais
# (1982), who does not list coordinates, so all of them are approximate: they were
# measured on the scanned page of Rollinson (1993, fig. 5.10, p. 186). The error is
# about 0.3 of Ti/1000 and 10 ppm of V. The left end of 'MORB and BAB' (Ti/1000 < 5) is
# less certain, because the shading of the calc-alkaline basalts covers it. The x-axis
# of that figure says Ti (ppm)/100, but its lines of Ti/V are only correct with
# Ti (ppm)/1000.
SHERVAIS_FIELDS = {
    "arc tholeiite": (
        (2.5, 60), (1.9, 73), (1.65, 91), (1.6, 120), (1.6, 156), (1.8, 192),
        (2.0, 221), (2.0, 239), (1.8, 257), (1.9, 286), (2.1, 322), (2.45, 346),
        (2.75, 389), (3.2, 436), (3.75, 476), (4.45, 513), (5.3, 524), (6.4, 533),
        (7.8, 540), (8.75, 541), (9.3, 535), (9.45, 522), (9.3, 504), (8.7, 468),
        (8.0, 432), (7.3, 396), (6.7, 364), (6.65, 350), (6.8, 335), (6.55, 330),
        (6.1, 311), (6.05, 298), (6.3, 284), (6.35, 267), (6.15, 249), (5.75, 236),
        (5.5, 224), (5.35, 192), (5.0, 159), (4.5, 127), (3.9, 112), (3.4, 87),
        (3.0, 68), (2.5, 60)),
    "calc-alkaline": (
        (3.85, 336), (4.45, 340), (5.1, 335), (5.4, 322), (5.5, 307), (5.35, 285),
        (5.4, 257), (5.5, 228), (5.4, 199), (5.1, 174), (4.85, 149), (4.5, 127),
        (3.8, 113), (3.4, 121), (3.2, 134), (3.35, 159), (3.6, 188), (3.85, 221),
        (4.1, 257), (4.1, 289), (3.9, 314), (3.75, 329), (3.85, 336)),
    "MORB and BAB": (
        (5.1, 169), (6.2, 177), (8.1, 193), (10.1, 218), (10.9, 236), (11.85, 249),
        (12.7, 265), (13.25, 296), (13.55, 332), (14.0, 365), (14.95, 396),
        (15.9, 425), (16.1, 446), (15.7, 472), (15.1, 496), (14.65, 518), (14.0, 523),
        (13.25, 518), (12.7, 496), (12.25, 475), (11.4, 439), (10.5, 414), (9.65, 400),
        (9.1, 399), (8.65, 396), (7.7, 368), (6.8, 337), (6.2, 321), (5.4, 305),
        (4.7, 289), (4.3, 262), (4.1, 235), (3.8, 200), (3.7, 175), (4.2, 168),
        (5.1, 169)),
    "continental flood": (
        (10.1, 247), (10.5, 245), (11.85, 248), (12.95, 258), (13.8, 265), (14.2, 286),
        (14.65, 325), (15.4, 365), (16.65, 389), (18.0, 406), (18.75, 429),
        (19.05, 458), (18.8, 482), (18.1, 498), (16.2, 501), (14.45, 499), (12.8, 496),
        (11.7, 488), (10.5, 465), (9.65, 449), (8.8, 429), (8.5, 407), (8.45, 382),
        (8.65, 357), (9.2, 322), (9.6, 293), (9.7, 257), (10.1, 247)),
    "ocean island and alkali": (
        (10.9, 232), (10.9, 203), (11.3, 199), (12.65, 202), (14.05, 210), (15.7, 217),
        (17.95, 220), (19.3, 222), (20.15, 207), (20.8, 183), (21.4, 166), (22.05, 163),
        (22.6, 175), (22.6, 192), (22.15, 210), (21.8, 232), (22.1, 258), (22.5, 289),
        (22.5, 315), (21.85, 328), (20.3, 335), (19.2, 346), (18.65, 351), (17.8, 343),
        (15.9, 332), (14.2, 318), (12.8, 296), (11.7, 260), (10.9, 232)),
}

# The fields overlap, so each one has its own line and the color of its name: line
# style, color, name, position of the text, and end of its line (None without line). The
# colors are not in tab10, which has those of the groups of samples
_FIELD_STYLES = {
    "arc tholeiite": ("-", "navy", "Arc\ntholeiite", (6.8, 470), None),
    "calc-alkaline": ("--", "purple", "Calc-alkaline\nbasalt", (11.5, 48),
                      (4.6, 133)),
    "MORB and BAB": ("-", "darkgreen", "MORB\nand BAB", (7.4, 230), None),
    "continental flood": ("--", "saddlebrown", "Continental\nflood basalt", (17.4, 545),
                          (17.0, 500)),
    "ocean island and alkali": ("-", "dimgray", "Ocean-island and\nalkali basalt",
                                (18.6, 275), None),
}

# Positions of the names of the lines, next to the upper or right end of each one
_RATIO_LABELS = {10: (5.6, 582, "Ti/V = 10", "right"), 20: (11.4, 582, "20", "right"),
                 50: (23.7, 490, "50", "right"), 100: (23.7, 250, "100", "right")}

_XLIM, _YLIM = (0, 24), (0, 600)
_X, _Y = "Ti/1000", "V"


def _set_axis_labels(ax: plt.Axes) -> None:
    """Write the axis labels of the diagram."""
    ax.set_xlabel("Ti (ppm)/1000")
    ax.set_ylabel("V (ppm)")


def shervais_diagram(fmt: Optional[Dict[str, Any]] = None,
                     ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the lines and fields of the Ti-V diagram of Shervais (1982), without data.

    The black lines have a constant Ti/V of 10, 20, 50 and 100. Between 10 and 20 plot
    the arc tholeiites; between 20 and 50, the mid-ocean ridge basalts (MORB), the
    continental flood basalts and part of the back-arc basin basalts (BAB); and between
    50 and 100, the ocean-island and alkali basalts. The calc-alkaline basalts have
    Ti/V from 15 to 50. The lines are exact. The fields, in color, are approximate and
    overlap: they were measured in the figure of Rollinson (1993).

    Args:
        fmt: Overrides for 'title' and 'show' (False by default). It is not modified.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the diagram.
    """
    fmt_default = {"title": "Ti-V diagram (Shervais, 1982)", "show": False}
    fmt = _options("fmt", fmt_default, fmt)

    if ax is None:
        _, ax = plt.subplots()

    # Unlike a segment, axline still reaches the frame if the axes are extended
    for ratio in SHERVAIS_RATIOS:
        ax.axline((0, 0), (ratio, 1000), color="black", linewidth=1)
        x, y, name, align = _RATIO_LABELS[ratio]
        ax.text(x, y, name, fontsize=8, ha=align, va="center", clip_on=True)
    for field, points in SHERVAIS_FIELDS.items():
        linestyle, color, name, position, end = _FIELD_STYLES[field]
        ax.plot(*zip(*points), linestyle=linestyle, color=color, linewidth=1)
        arrow = {"arrowstyle": "-", "linewidth": 0.8, "color": color}
        ax.annotate(name, xy=end or position, xytext=position, fontsize=8, color=color,
                    ha="center", va="center", annotation_clip=True, clip_on=True,
                    arrowprops=arrow if end else None)

    ax.set_xlim(_XLIM)
    ax.set_ylim(_YLIM)
    _set_axis_labels(ax)
    ax.set_title(fmt["title"])

    if fmt["show"]:
        plt.show()
    return ax


def shervais(data: Union[pd.DataFrame, Sequence[np.ndarray]],
             fmt: Optional[Dict[str, Any]] = None,
             opt: Optional[Dict[str, Any]] = None,
             ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot basalts on the Ti-V diagram of Shervais (1982).

    Args:
        data: DataFrame with numeric columns of vanadium, 'V' (ppm), and titanium, as
            'TiO2' (wt%) or 'Ti' (ppm). If it has both, Ti is used, and TiO2 only in
            the samples without a positive Ti. TiO2 is converted with Ti (ppm) = 5995
            TiO2 (wt%). Or a sequence of two 1D arrays [Ti, V], both in ppm: Ti is
            divided by 1000 here. It is not modified, and the values are not normalized
            to 100 wt%. Infinite values are treated as missing. Samples in which any of
            the elements is missing, zero or negative are not plotted.
        fmt: Overrides for 'title', 'groupby', 'marker', 'linestyle', 'ms', 'legend'
            and 'show' (True by default). It is not modified.
        opt: Overrides for 'dropna' (True): drop samples without a valid value of each
            element. It is not modified.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the plot. The axes are those of shervais_diagram, extended
        if any sample falls outside.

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

    groupby = fmt["groupby"]
    if groupby in (_X, _Y):
        raise ValueError(f"fmt['groupby'] cannot be '{groupby}': it is an axis of "
                         "the diagram. Use another column to group the samples.")

    if isinstance(data, pd.DataFrame):
        titanium = [col for col in ("Ti", "TiO2") if col in data.columns]
        missing = [] if titanium else ["TiO2 (or Ti)"]
        if "V" not in data.columns:
            missing.append("V")
        if missing:
            raise ValueError(f"Required columns not found: {', '.join(missing)}")
        _check_unique(data, titanium + ["V", groupby])
        values = _finite(data[titanium + ["V"]])
        values = pd.DataFrame({"Ti": _titanium_ppm(values), "V": values["V"]})
    elif isinstance(data, (list, tuple)) and len(data) == 2:
        values = _arrays_to_frame(["Ti", "V"], data)
    else:
        raise TypeError("data must be a DataFrame or a sequence [Ti, V]")

    not_positive = (values <= 0).any(axis=1).sum()
    values = values.mask(values <= 0)
    note = ""
    if not_positive > 0:
        note = (f"Of these, {not_positive} have zero or negative values, which are "
                "not valid in this diagram.")
    _report_missing(values, values, opt["dropna"], note)

    plot_data = pd.DataFrame({_X: values["Ti"] / 1000, _Y: values["V"]})
    if isinstance(data, pd.DataFrame) and groupby is not None and (
        groupby in data.columns
    ):
        plot_data[groupby] = data[groupby]
        ungrouped = data[groupby].isnull().sum()
        if ungrouped > 0:
            print(f"{ungrouped} samples out of {len(data)} have no '{groupby}' "
                  "value and are not plotted.")

    ax = shervais_diagram({"title": fmt["title"]} if "title" in fmt else None, ax)

    # scatter writes its own title and axis labels
    scatter(plot_data, _X, _Y, fmt={**fmt, "title": ax.get_title(), "show": False},
            opt={"dropna": opt["dropna"], "report": False}, ax=ax)
    _set_axis_labels(ax)

    # Only the samples drawn: with both values and, when grouping, with a group
    points = plot_data.dropna()
    if len(points) > 0:
        ax.set_xlim(_widen(ax.get_xlim(), points[_X].to_numpy()))
        ax.set_ylim(_widen(ax.get_ylim(), points[_Y].to_numpy()))

    if fmt["show"]:
        plt.show()
    return ax
