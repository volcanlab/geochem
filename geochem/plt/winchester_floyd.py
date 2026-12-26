"""Diagrams of Winchester and Floyd (1977) to classify altered volcanic rocks."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Union, Optional, Any, Dict, Sequence

from ._common import (_arrays_to_frame, _check_unique, _finite, _normalize_major,
                      _report_missing, _warn_incomplete_closure, _widen,
                      _widen_log)
from .scatter import scatter

# All points are (x, y): Nb/Y, Zr/TiO2 (both in ppm, that is, Zr / (10000 TiO2 wt%))
# and SiO2 in wt%. Winchester and Floyd (1977) do not list coordinates, so these are
# approximate: they were digitized from the figures by K. Hollocher (Union College,
# winchester_floyd_1977.xlsx in https://muse.union.edu/hollochk/kurt-hollocher/
# petrology/whole-rock-geochemical-discriminant-diagrams) and are rounded here to
# three or four significant figures. Pingu has the same points with three decimals.
# They were compared with other digitizations. The differences are:
#   Zr/TiO2-Nb/Y, with GCDkit 6.3 (from NewPet): up to 0.03 log units.
#   SiO2-Zr/TiO2, with GCDkit 6.3: up to 0.03 log units or 0.6 wt% SiO2. GCDkit has
#     the base of comendite/pantellerite at 66 wt%, instead of 66.5.
#   SiO2-Nb/Y, with fig. 18 of Kraus et al. (2013), Andean Geology 40, 1-40: up to
#     0.03 log units or 0.6 wt% SiO2, where that figure keeps the original lines.
# The open ends of some lines have different lengths in each source.
WINCHESTER_FLOYD_LINES = {
    "Zr/TiO2-Nb/Y": (
        # Top of the subalkaline and alkali basalts, and basanite/nephelinite -
        # trachyandesite
        ((0.0288, 0.00465), (0.172, 0.00524), (0.181, 0.00531), (0.190, 0.00549),
         (0.211, 0.00618), (0.234, 0.00701), (0.264, 0.00805), (0.287, 0.00890),
         (0.344, 0.0109), (0.412, 0.0130), (0.494, 0.0151), (0.568, 0.0169),
         (0.652, 0.0186), (0.735, 0.0200), (0.827, 0.0213), (0.932, 0.0225),
         (1.05, 0.0232), (1.18, 0.0239), (1.33, 0.0240), (1.52, 0.0237),
         (1.73, 0.0228), (1.98, 0.0213), (2.26, 0.0196), (2.58, 0.0176),
         (2.94, 0.0156), (3.64, 0.0195), (4.32, 0.0244), (4.96, 0.0306),
         (5.52, 0.0382)),
        # Andesite/basalt - andesite
        ((0.0596, 0.0116), (0.0946, 0.0117), (0.150, 0.0119), (0.239, 0.0124),
         (0.273, 0.0126), (0.332, 0.0131), (0.405, 0.0139), (0.494, 0.0151)),
        # Andesite - rhyodacite/dacite
        ((0.0207, 0.0607), (0.311, 0.0269), (0.374, 0.0260), (0.450, 0.0257),
         (0.542, 0.0258), (0.652, 0.0265)),
        # Rhyodacite/dacite - rhyolite
        ((0.196, 0.119), (0.688, 0.0846)),
        # Subalkaline - alkaline rocks
        ((0.652, 0.00164), (0.652, 0.0693), (0.665, 0.0781), (0.688, 0.0846),
         (0.951, 0.136)),
        # Rhyolite - comendite/pantellerite, and trachyandesite - trachyte
        ((0.317, 0.704), (0.951, 0.136), (1.22, 0.0946), (5.52, 0.0382),
         (10, 0.0395)),
        # Comendite/pantellerite - trachyte and phonolite
        ((1.22, 0.0946), (1.32, 0.113), (1.39, 0.137), (1.45, 0.167), (1.77, 1.37),
         (1.52, 3.02)),
        # Trachyte - phonolite
        ((1.77, 1.37), (1.98, 0.760), (2.07, 0.630), (2.22, 0.522), (2.45, 0.433),
         (2.79, 0.359), (3.25, 0.298), (3.71, 0.261), (4.49, 0.224), (5.44, 0.196),
         (6.59, 0.175), (7.99, 0.160), (9.67, 0.148)),
        # Alkali basalt - basanite/nephelinite
        ((2.87, 0.00429), (2.94, 0.0156)),
    ),
    "SiO2-Nb/Y": (
        # Top of the basalts
        ((0.0180, 53), (4.39, 53)),
        # Andesite and trachyandesite - more evolved rocks, and phonolite - basanite
        ((0.0358, 63), (0.272, 63), (0.347, 62.95), (0.430, 62.85), (0.541, 62.7),
         (0.702, 62.5), (1.64, 60), (2.14, 58.75), (2.50, 57.9), (3.10, 56.5),
         (3.53, 55.4), (4.00, 54.2), (4.39, 53), (7.90, 51)),
        # Rhyodacite/dacite - rhyolite, and rhyolite - comendite/pantellerite
        ((0.0811, 73), (0.750, 73), (0.855, 74.1), (0.943, 74.7), (1.06, 75.4),
         (1.17, 75.9), (1.33, 76.5), (1.54, 77)),
        # Subalkaline - alkaline rocks
        ((0.702, 45), (0.702, 62.5), (0.721, 66.5), (0.750, 73)),
        # Trachyte - comendite/pantellerite
        ((0.721, 66.5), (10.6, 66.5)),
        # Phonolite - trachyte
        ((1.64, 60), (10.6, 60)),
        # Alkali basalt - basanite/nephelinite
        ((1.35, 42), (1.64, 42.8), (2.03, 43.7), (2.43, 44.7), (2.77, 45.5),
         (3.06, 46.5), (4.39, 53)),
    ),
    "SiO2-Zr/TiO2": (
        # Top of the basalts and basanite
        ((0.00207, 53), (0.0169, 53), (0.0214, 53.07), (0.0286, 53.15), (0.0319, 53),
         (0.153, 48.5)),
        # Andesite and trachyandesite - more evolved rocks
        ((0.00545, 63), (0.0206, 63), (0.0266, 62.95), (0.0319, 62.8),
         (0.0376, 62.5), (0.0390, 62.5), (0.0459, 62.3), (0.0547, 61.95),
         (0.0629, 61.6), (0.0743, 61), (0.0835, 60.5), (0.0953, 59.9)),
        # Rhyodacite/dacite - rhyolite
        ((0.00994, 73), (0.246, 73)),
        # Andesite - trachyandesite
        ((0.0143, 53), (0.0376, 62.5)),
        # Rhyodacite/dacite and rhyolite - trachyte and comendite/pantellerite
        ((0.0390, 62.5), (0.0794, 66.5), (0.246, 73), (0.658, 79)),
        # Trachyte - comendite/pantellerite
        ((0.0794, 66.5), (1.31, 66.5)),
        # Trachyandesite - phonolite, and phonolite - trachyte
        ((0.0214, 53.07), (0.0254, 54.2), (0.0299, 55.2), (0.0348, 56),
         (0.0424, 56.9), (0.0503, 57.6), (0.0587, 58.2), (0.0733, 59),
         (0.0953, 59.9), (0.107, 60.1), (0.121, 60.2), (1.89, 62)),
        # Subalkaline basalt - alkali basalt
        ((0.00859, 47.5), (0.0169, 53)),
        # Alkali basalt - basanite/trachybasanite/nephelinite
        ((0.00958, 44.5), (0.0319, 53)),
    ),
}

# Names of the axes, axis limits, and center of the field names (x, y, name)
_KINDS = {
    "Zr/TiO2-Nb/Y": {
        "x": "Nb/Y", "y": "Zr/TiO2", "xlim": (0.01, 10), "ylim": (0.001, 10),
        "labels": ((0.13, 0.0025, "Subalkaline basalt"),
                   (0.047, 0.0077, "Andesite/basalt"), (0.045, 0.024, "Andesite"),
                   (0.05, 0.085, "Rhyodacite/dacite"), (0.28, 0.25, "Rhyolite"),
                   (0.8, 1.2, "Comendite\nPantellerite"), (5, 1.5, "Phonolite"),
                   (2.7, 0.13, "Trachyte"), (1.5, 0.041, "Trachyandesite"),
                   (1.4, 0.007, "Alkali basalt"), (5.4, 0.0095, "Basanite\nNephelinite")),
    },
    "SiO2-Nb/Y": {
        "x": "Nb/Y", "y": "SiO2", "xlim": (0.01, 10), "ylim": (40, 80),
        "labels": ((0.12, 49, "Subalkaline basalt"), (0.05, 58, "Andesite"),
                   (0.05, 68, "Rhyodacite/dacite"), (0.2, 76.5, "Rhyolite"),
                   (3.5, 71, "Comendite\nPantellerite"), (3.5, 63.3, "Trachyte"),
                   (6, 56.5, "Phonolite"), (1.5, 55, "Trachyandesite"),
                   (1.5, 49, "Alkali basalt"), (5.6, 46, "Basanite\nNephelinite")),
    },
    "SiO2-Zr/TiO2": {
        "x": "Zr/TiO2", "y": "SiO2", "xlim": (0.001, 10), "ylim": (40, 80),
        "labels": ((0.0035, 49.5, "Subalkaline\nbasalt"), (0.0155, 50, "AB"),
                   (0.06, 45, "Basanite\nTrachybasanite\nNephelinite"),
                   (0.0035, 58, "Andesite"), (0.044, 59.7, "TrA"),
                   (0.006, 68, "Rhyodacite/dacite"), (0.02, 76.5, "Rhyolite"),
                   (1.5, 72, "Comendite\nPantellerite"), (0.5, 64, "Trachyte"),
                   (0.5, 55, "Phonolite")),
    },
}

_COLUMNS = {"Nb/Y": ("Nb", "Y"), "Zr/TiO2": ("Zr", "TiO2"), "SiO2": ("SiO2",)}
_AXIS_LABELS = {"Nb/Y": "Nb/Y", "Zr/TiO2": "Zr/TiO$_2$ (ppm/ppm)",
                "SiO2": "SiO$_2$ (wt%)"}


def _check_kind(kind: str) -> None:
    """Raise ValueError if kind is not one of the diagrams."""
    if not isinstance(kind, str) or kind not in _KINDS:
        raise ValueError(f"Unknown kind '{kind}'. Expected one of: "
                         f"{', '.join(_KINDS)}")


def _set_axis_labels(ax: plt.Axes, kind: str) -> None:
    """Write the axis labels of the diagram."""
    ax.set_xlabel(_AXIS_LABELS[_KINDS[kind]["x"]])
    ax.set_ylabel(_AXIS_LABELS[_KINDS[kind]["y"]])


def _axis_values(values: pd.DataFrame, name: str) -> pd.Series:
    """Calculate one axis from positive or missing (NaN) concentrations."""
    if name == "Nb/Y":
        return values["Nb"] / values["Y"]
    if name == "Zr/TiO2":
        # 1 wt% = 10000 ppm
        return values["Zr"] / (values["TiO2"] * 10000)
    return values["SiO2"]


def winchester_floyd_diagram(kind: str, fmt: Optional[Dict[str, Any]] = None,
                             ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the fields of a diagram of Winchester and Floyd (1977), without data.

    The ratios Nb/Y and Zr/TiO2 use elements that are nearly immobile during the
    alteration of volcanic rocks. Their axes are logarithmic. Zr/TiO2 has both terms
    in ppm: Zr (ppm) / (10000 TiO2 (wt%)). Other authors write it as
    'Zr/TiO2*0.0001'. The boundaries are approximate, since they were digitized from
    the figures, and are drawn only between the digitized points.

    Args:
        kind: Diagram to draw, as 'y-x':
            'Zr/TiO2-Nb/Y': the only one without SiO2, which can be mobile.
            'SiO2-Nb/Y'.
            'SiO2-Zr/TiO2': two narrow fields have short names, 'AB' (alkali
                basalt) and 'TrA' (trachyandesite).
        fmt: Overrides for 'title' and 'show' (False by default). It is not
            modified.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the diagram.

    Raises:
        ValueError: If kind is unknown.
    """
    _check_kind(kind)
    title = kind.replace("O2", "O$_2$")
    fmt_default = {"title": f"{title} diagram (Winchester and Floyd, 1977)",
                   "show": False}
    fmt = {**fmt_default, **(fmt or {})}

    if ax is None:
        _, ax = plt.subplots()

    ax.set_xscale("log")
    ax.set_yscale("linear" if _KINDS[kind]["y"] == "SiO2" else "log")
    for line in WINCHESTER_FLOYD_LINES[kind]:
        ax.plot(*zip(*line), "-k")
    for x, y, name in _KINDS[kind]["labels"]:
        ax.text(x, y, name, fontsize=8, ha="center", va="center", clip_on=True)

    ax.set_xlim(_KINDS[kind]["xlim"])
    ax.set_ylim(_KINDS[kind]["ylim"])
    _set_axis_labels(ax, kind)
    ax.set_title(fmt["title"])

    if fmt["show"]:
        plt.show()
    return ax


def winchester_floyd(data: Union[pd.DataFrame, Sequence[np.ndarray]], kind: str,
                     fmt: Optional[Dict[str, Any]] = None,
                     opt: Optional[Dict[str, Any]] = None,
                     ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot samples on a diagram of Winchester and Floyd (1977).

    Args:
        data: DataFrame with a numeric column for each component of the diagram: Nb,
            Y and Zr in ppm, and TiO2 and SiO2 in wt%. Or a sequence of two 1D arrays
            [x, y] with the values of the axes, for example [Nb/Y, Zr/TiO2]; there,
            Zr/TiO2 must be Zr (ppm) / (10000 TiO2 (wt%)). It is not modified.
            Infinite values are treated as missing. Samples in which any of the
            components is missing, zero or negative are not plotted.
        kind: 'Zr/TiO2-Nb/Y', 'SiO2-Nb/Y' or 'SiO2-Zr/TiO2' (see
            winchester_floyd_diagram).
        fmt: Overrides for 'title', 'groupby', 'marker', 'linestyle', 'ms',
            'legend' and 'show' (True by default). It is not modified.
        opt: Overrides for the data processing. It is not modified.
            'closure' (True): normalize the major oxides of a DataFrame to 100 wt%,
                only to plot SiO2. The ratios always use the original values. The
                correct way is to use the ten of getnames_major(). Samples without
                TiO2, MnO or P2O5 are normalized with the others, as a first
                approximation, and a warning is printed ('SiO2-Zr/TiO2' always
                needs TiO2). Samples that lack SiO2, Al2O3, FeOT, MgO, CaO, Na2O or
                K2O are not plotted; if one of these columns does not exist, SiO2
                is plotted without normalizing. Arrays are never normalized.
            'dropna' (True): drop samples without a valid x or y.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the plot. The axes are those of
        winchester_floyd_diagram, extended if any sample falls outside. The
        boundaries are not extended.

    Raises:
        TypeError: If data is neither a DataFrame nor a two-item sequence.
        ValueError: If kind is unknown, if a required column is missing, if
            fmt['groupby'] is one of the axes, if a column used is repeated, or if
            the arrays are not 1D or have different lengths.
    """
    fmt_default = {"groupby": None, "marker": "o", "linestyle": "", "ms": 6,
                   "legend": True, "show": True}
    opt_default = {"closure": True, "dropna": True}
    fmt = {**fmt_default, **(fmt or {})}
    opt = {**opt_default, **(opt or {})}

    _check_kind(kind)
    x_name, y_name = _KINDS[kind]["x"], _KINDS[kind]["y"]
    groupby = fmt["groupby"]
    if groupby in (x_name, y_name):
        raise ValueError(f"fmt['groupby'] cannot be '{groupby}': it is an axis of "
                         "the diagram. Use another column to group the samples.")

    if isinstance(data, pd.DataFrame):
        required = [*_COLUMNS[x_name], *_COLUMNS[y_name]]
        missing = [col for col in required if col not in data.columns]
        if missing:
            raise ValueError(f"Required columns not found: {', '.join(missing)}")
        _check_unique(data, required + [groupby])
        components = _finite(data[required])
        positive = components.mask(components <= 0)
        values = pd.DataFrame({x_name: _axis_values(positive, x_name),
                               y_name: _axis_values(positive, y_name)})
    elif isinstance(data, (list, tuple)) and len(data) == 2:
        components = _arrays_to_frame([x_name, y_name], data)
        values = components.mask(components <= 0)
    else:
        raise TypeError(f"data must be a DataFrame or a sequence [{x_name}, {y_name}]")

    plot_data = values.copy()
    normalize = isinstance(data, pd.DataFrame) and y_name == "SiO2" and opt["closure"]
    if normalize:
        normalized = _normalize_major(data, ["SiO2"])["SiO2"]
        plot_data["SiO2"] = normalized.mask(values["SiO2"].isnull())

    not_positive = (components <= 0).any(axis=1).sum()
    note = ""
    if not_positive > 0:
        note = (f"Of these, {not_positive} have zero or negative values, which are "
                "not valid in these diagrams.")
    _report_missing(values, plot_data, opt["dropna"], note)

    if isinstance(data, pd.DataFrame) and groupby is not None and (
        groupby in data.columns
    ):
        plot_data[groupby] = data[groupby]
        ungrouped = data[groupby].isnull().sum()
        if ungrouped > 0:
            print(f"{ungrouped} samples out of {len(data)} have no '{groupby}' "
                  "value and are not plotted.")
    if normalize:
        _warn_incomplete_closure(data, plot_data)

    fmt_diagram = {"title": fmt["title"]} if "title" in fmt else {}
    ax = winchester_floyd_diagram(kind, fmt=fmt_diagram, ax=ax)

    # scatter writes its own title and axis labels
    scatter(plot_data, x_name, y_name,
            fmt={**fmt, "title": ax.get_title(), "show": False},
            opt={"dropna": opt["dropna"], "report": False}, ax=ax)
    _set_axis_labels(ax, kind)

    # Only the samples drawn: with both values and, when grouping, with a group
    points = plot_data.dropna()
    if len(points) > 0:
        widen_y = _widen if y_name == "SiO2" else _widen_log
        ax.set_xlim(_widen_log(ax.get_xlim(), points[x_name].to_numpy()))
        ax.set_ylim(widen_y(ax.get_ylim(), points[y_name].to_numpy()))

    if fmt["show"]:
        plt.show()
    return ax
