"""Diagrams of (La/Yb)N against YbN and of Sr/Y against Y to compare adakites."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Union, Optional, Any, Dict, Sequence

from ._common import (_arrays_to_frame, _check_unique, _finite, _report_missing,
                      _widen)
from .scatter import scatter
from ..parameters import getvalues_SM89

# Closed fields, as (x, y). The original articles do not list coordinates, so all of
# them are approximate, and the versions drawn by other authors differ.
#   (La/Yb)N-YbN: fields of Martin (1986), with the coordinates of the diagram 'LaYb'
#     of GCDkit 6.3 (Janousek et al., 2006), which uses the chondrite of Nakamura
#     (1974). Pingu r929 has the same adakite field, within 0.3 of YbN and 2 of
#     (La/Yb)N. The arc field is less certain: in Pingu its base is at 5, and not at
#     2, and its right end at 15, and not at 10.
#   Sr/Y-Y: fields of Defant and Drummond (1990) as redrawn by Martin (1999), with
#     the coordinates of Pingu r929 (J. L. Palma and J. Cortes). They were compared
#     with fig. 11A of Wang et al. (2021, American Journal of Science, 321, 680-707),
#     after Martin (1999): the differences are about 0.5 ppm of Y or 7 of Sr/Y.
# In the figures 'after Martin (1999)', the arc fields continue to the right of the
# diagram. Here they are closed where the digitized points end.
ADAKITE_FIELDS = {
    "(La/Yb)N-YbN": {
        "adakite": ((0.28, 150), (1.55, 150), (2.55, 70), (5.3, 40), (8.6, 25),
                    (8.6, 5), (3, 5), (1, 15), (0.28, 35), (0.28, 150)),
        "arc": ((4.5, 2), (4.5, 30), (20, 10), (20, 2), (4.5, 2)),
    },
    "Sr/Y-Y": {
        "adakite": ((1.2, 450), (4, 448), (5, 430), (6, 400), (8, 350), (9, 320),
                    (11, 260), (12, 220), (13, 190), (14, 150), (15, 100), (15, 90),
                    (14.9, 80), (14, 60), (13, 40), (11, 28), (10, 28), (8, 30),
                    (7, 31), (5, 40), (4, 50), (3, 60), (2.2, 70), (1.8, 80),
                    (1.2, 100), (1, 130), (1, 160), (0.8, 200), (0.7, 300), (1, 400),
                    (1.2, 450)),
        "arc": ((13, 60), (13.5, 70), (14, 78), (15, 80), (16, 80), (17, 80),
                (18, 79), (19, 79), (20, 78), (24, 70), (31, 60), (38.8, 50),
                (45, 40), (51, 30), (50.9, 9), (40, 8), (30, 7), (20, 8), (17, 10),
                (16, 11), (15, 12), (14, 15), (13, 20), (12.6, 30), (12.6, 40),
                (12.8, 50), (13, 60)),
    },
}

# Elements of the ratio, names and labels of the axes, axis limits, and field names
# (name, position of the text, end of its line). The names are outside the fields,
# which are narrow, so that the samples do not cover them.
_DIAGRAMS = {
    "(La/Yb)N-YbN": {
        "elements": ("La", "Yb"), "x": "YbN", "y": "(La/Yb)N",
        "xlabel": "Yb$_N$", "ylabel": "(La/Yb)$_N$",
        "xlim": (0, 25), "ylim": (0, 175),
        "title": "(La/Yb)$_N$-Yb$_N$ diagram (Martin, 1986)",
        "labels": (("Adakites and\nArchean TTG", (8, 110), (1.8, 85)),
                   ("Classical arc rocks", (18, 45), (15, 12))),
    },
    "Sr/Y-Y": {
        "elements": ("Sr", "Y"), "x": "Y", "y": "Sr/Y",
        "xlabel": "Y (ppm)", "ylabel": "Sr/Y",
        "xlim": (0, 55), "ylim": (0, 500),
        "title": "Sr/Y-Y diagram (after Martin, 1999)",
        "labels": (("Adakites and\nArchean TTG", (22, 320), (8, 250)),
                   ("Classical arc rocks", (40, 130), (33, 40))),
    },
}

# La and Yb of the chondrites (ppm)
_CHONDRITES = {
    "N74": {"La": 0.329, "Yb": 0.220},  # Nakamura (1974)
    "SM89": {name: getvalues_SM89("chondrite")[name] for name in ("La", "Yb")},
    "MS95": {"La": 0.237, "Yb": 0.161},  # McDonough and Sun (1995)
}


def _chondrite(normalization: Union[str, Dict[str, float]]) -> Dict[str, float]:
    """Return the La and Yb (ppm) used to normalize, or raise ValueError."""
    if isinstance(normalization, str) and normalization in _CHONDRITES:
        return _CHONDRITES[normalization]
    if isinstance(normalization, dict) and {"La", "Yb"} <= set(normalization):
        try:
            values = {name: float(normalization[name]) for name in ("La", "Yb")}
        except (TypeError, ValueError):
            values = {}
        if values and all(0 < value < np.inf for value in values.values()):
            return values
    raise ValueError(f"Invalid opt['normalization'] {normalization!r}. Expected one "
                     f"of: {', '.join(_CHONDRITES)}, or a dictionary with positive "
                     "'La' and 'Yb' (ppm)")


def _set_axis_labels(ax: plt.Axes, kind: str) -> None:
    """Write the axis labels of the diagram."""
    ax.set_xlabel(_DIAGRAMS[kind]["xlabel"])
    ax.set_ylabel(_DIAGRAMS[kind]["ylabel"])


def _draw_diagram(kind: str, fmt: Optional[Dict[str, Any]],
                  ax: Optional[plt.Axes]) -> plt.Axes:
    """Draw the fields of one of the diagrams, without data."""
    diagram = _DIAGRAMS[kind]
    fmt = {"title": diagram["title"], "show": False, **(fmt or {})}

    if ax is None:
        _, ax = plt.subplots()

    for field in ADAKITE_FIELDS[kind].values():
        ax.plot(*zip(*field), "-k", linewidth=1)
    for name, position, end in diagram["labels"]:
        ax.annotate(name, xy=end, xytext=position, fontsize=9, ha="center",
                    va="center", annotation_clip=True, clip_on=True,
                    arrowprops={"arrowstyle": "-", "linewidth": 0.8})

    ax.set_xlim(diagram["xlim"])
    ax.set_ylim(diagram["ylim"])
    _set_axis_labels(ax, kind)
    ax.set_title(fmt["title"])

    if fmt["show"]:
        plt.show()
    return ax


def _plot_samples(data: Union[pd.DataFrame, Sequence[np.ndarray]], kind: str,
                  reference: Dict[str, float], fmt: Optional[Dict[str, Any]],
                  dropna: bool, ax: Optional[plt.Axes]) -> plt.Axes:
    """
    Plot samples on one of the diagrams.

    Args:
        data: As in la_yb and sr_y.
        kind: Key of _DIAGRAMS.
        reference: Value that divides each element of a DataFrame. Arrays already
            have the values of the axes.
        fmt: As in la_yb and sr_y.
        dropna: Whether to drop the samples without a valid x or y.
        ax: Axes to draw on, or None.
    """
    fmt_default = {"groupby": None, "marker": "o", "linestyle": "", "ms": 6,
                   "legend": True, "show": True}
    fmt = {**fmt_default, **(fmt or {})}

    x_name, y_name = _DIAGRAMS[kind]["x"], _DIAGRAMS[kind]["y"]
    groupby = fmt["groupby"]
    if groupby in (x_name, y_name):
        raise ValueError(f"fmt['groupby'] cannot be '{groupby}': it is an axis of "
                         "the diagram. Use another column to group the samples.")

    if isinstance(data, pd.DataFrame):
        top, bottom = _DIAGRAMS[kind]["elements"]
        missing = [col for col in (top, bottom) if col not in data.columns]
        if missing:
            raise ValueError(f"Required columns not found: {', '.join(missing)}")
        _check_unique(data, [top, bottom, groupby])
        values = _finite(data[[top, bottom]])
        positive = values.mask(values <= 0)
        x = positive[bottom] / reference[bottom]
        # An extremely small denominator can give an infinite ratio
        plot_data = _finite(pd.DataFrame({
            x_name: x, y_name: positive[top] / reference[top] / x}))
    elif isinstance(data, (list, tuple)) and len(data) == 2:
        values = _arrays_to_frame([x_name, y_name], data)
        plot_data = values.mask(values <= 0)
    else:
        raise TypeError(f"data must be a DataFrame or a sequence [{x_name}, {y_name}]")

    not_positive = (values <= 0).any(axis=1).sum()
    note = ""
    if not_positive > 0:
        note = (f"Of these, {not_positive} have zero or negative values, which are "
                "not valid in this diagram.")
    _report_missing(plot_data, plot_data, dropna, note)

    if isinstance(data, pd.DataFrame) and groupby is not None and (
        groupby in data.columns
    ):
        plot_data[groupby] = data[groupby]
        ungrouped = data[groupby].isnull().sum()
        if ungrouped > 0:
            print(f"{ungrouped} samples out of {len(data)} have no '{groupby}' "
                  "value and are not plotted.")

    ax = _draw_diagram(kind, {"title": fmt["title"]} if "title" in fmt else None, ax)

    # scatter writes its own title and axis labels
    scatter(plot_data, x_name, y_name,
            fmt={**fmt, "title": ax.get_title(), "show": False},
            opt={"dropna": dropna, "report": False}, ax=ax)
    _set_axis_labels(ax, kind)

    # Only the samples drawn: with both values and, when grouping, with a group
    points = plot_data.dropna()
    if len(points) > 0:
        ax.set_xlim(_widen(ax.get_xlim(), points[x_name].to_numpy()))
        ax.set_ylim(_widen(ax.get_ylim(), points[y_name].to_numpy()))

    if fmt["show"]:
        plt.show()
    return ax


def la_yb_diagram(fmt: Optional[Dict[str, Any]] = None,
                  ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the fields of the (La/Yb)N-YbN diagram of Martin (1986), without data.

    One field has the adakites and the Archean TTG (tonalite, trondhjemite and
    granodiorite), and the other one the classical arc rocks. They overlap. The
    boundaries are approximate: they have the coordinates of GCDkit 6.3 (Janousek et
    al., 2006), and correspond to values normalized to the chondrite of Nakamura
    (1974), La = 0.329 and Yb = 0.220 ppm.

    Args:
        fmt: Overrides for 'title' and 'show' (False by default). It is not
            modified.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the diagram.
    """
    return _draw_diagram("(La/Yb)N-YbN", fmt, ax)


def la_yb(data: Union[pd.DataFrame, Sequence[np.ndarray]],
          fmt: Optional[Dict[str, Any]] = None,
          opt: Optional[Dict[str, Any]] = None,
          ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot samples on the (La/Yb)N-YbN diagram of Martin (1986).

    Args:
        data: DataFrame with numeric columns 'La' and 'Yb' (ppm), which are
            normalized here, or a sequence of two 1D arrays already normalized, [YbN,
            (La/Yb)N]. It is not modified. Infinite values are treated as missing.
            Samples in which any of the values is missing, zero or negative are not
            plotted.
        fmt: Overrides for 'title', 'groupby', 'marker', 'linestyle', 'ms',
            'legend' and 'show' (True by default). It is not modified.
        opt: Overrides for the data processing. It is not modified.
            'normalization' ('N74'): chondrite used to normalize a DataFrame: 'N74'
                (Nakamura, 1974), 'SM89' (Sun and McDonough, 1989), 'MS95'
                (McDonough and Sun, 1995), or a dictionary with 'La' and 'Yb' in
                ppm. The fields correspond to 'N74' and do not change. With 'SM89' or
                'MS95', YbN is 29% or 37% higher, so a sample can change of field.
            'dropna' (True): drop samples without a valid x or y.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the plot. The axes are those of la_yb_diagram, extended
        if any sample falls outside.

    Raises:
        TypeError: If data is neither a DataFrame nor a two-item sequence.
        ValueError: If a required column is missing, if fmt['groupby'] is one of the
            axes, if a column used is repeated, if the arrays are not 1D or have
            different lengths, if opt['normalization'] is not valid, or if it is
            given with arrays.
    """
    opt_default = {"normalization": "N74", "dropna": True}
    if "normalization" in (opt or {}) and not isinstance(data, pd.DataFrame):
        raise ValueError("opt['normalization'] needs a DataFrame with 'La' and 'Yb'. "
                         "The arrays [YbN, (La/Yb)N] must be already normalized")
    opt = {**opt_default, **(opt or {})}
    return _plot_samples(data, "(La/Yb)N-YbN", _chondrite(opt["normalization"]), fmt,
                         opt["dropna"], ax)


def sr_y_diagram(fmt: Optional[Dict[str, Any]] = None,
                 ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the fields of the Sr/Y-Y diagram of Defant and Drummond (1990), without data.

    One field has the adakites and the Archean TTG (tonalite, trondhjemite and
    granodiorite), and the other one the classical arc rocks. They overlap. The
    boundaries are approximate: they were digitized from the version of Martin
    (1999).

    Args:
        fmt: Overrides for 'title' and 'show' (False by default). It is not
            modified.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the diagram.
    """
    return _draw_diagram("Sr/Y-Y", fmt, ax)


def sr_y(data: Union[pd.DataFrame, Sequence[np.ndarray]],
         fmt: Optional[Dict[str, Any]] = None,
         opt: Optional[Dict[str, Any]] = None,
         ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot samples on the Sr/Y-Y diagram of Defant and Drummond (1990).

    Args:
        data: DataFrame with numeric columns 'Sr' and 'Y' (ppm), or a sequence of two
            1D arrays [Y, Sr/Y], with Y in ppm. It is not modified. Infinite values
            are treated as missing. Samples in which any of the values is missing,
            zero or negative are not plotted.
        fmt: Overrides for 'title', 'groupby', 'marker', 'linestyle', 'ms',
            'legend' and 'show' (True by default). It is not modified.
        opt: Overrides for the data processing. It is not modified.
            'dropna' (True): drop samples without a valid x or y.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the plot. The axes are those of sr_y_diagram, extended if
        any sample falls outside.

    Raises:
        TypeError: If data is neither a DataFrame nor a two-item sequence.
        ValueError: If a required column is missing, if fmt['groupby'] is one of the
            axes, if a column used is repeated, or if the arrays are not 1D or have
            different lengths.
    """
    opt = {"dropna": True, **(opt or {})}
    return _plot_samples(data, "Sr/Y-Y", {"Sr": 1, "Y": 1}, fmt, opt["dropna"], ax)
