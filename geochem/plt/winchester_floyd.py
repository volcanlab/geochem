"""Diagrams of Winchester and Floyd (1977) to classify altered volcanic rocks."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Union, Optional, Any, Dict, Sequence

from ._common import (_arrays_to_frame, _check_unique, _normalize_major, _options,
                      _read_major, _report_missing, _warn_incomplete_closure, _widen,
                      _widen_log)
from .scatter import scatter

# All points are (x, y): Nb/Y, Zr/TiO2 (both in ppm, that is, Zr / (10000 TiO2 wt%))
# and SiO2 in wt%. Winchester and Floyd (1977) do not list coordinates, so these are
# approximate. They were digitized here from figures of other articles that redraw the
# diagrams (docs/data/THIRD_PARTY.md):
#   Altermann (1991, figs. 2 and 3A): the subalkaline fields and the curves in the three
#     diagrams. His figures do not show all the alkaline fields.
#   Dusel-Bacon et al. (2007, fig. B4, U.S. Geological Survey, public domain): the rest
#     of Zr/TiO2-Nb/Y, and the outer end of three lines.
#   Kraus et al. (2013, fig. 18, CC BY 4.0): the rest of SiO2-Nb/Y.
#   Bylina (2006, fig. 10B): only the outer ends of three lines of SiO2-Zr/TiO2.
# The horizontal lines are at round values: the figures differ from them by up to 0.5
# wt% SiO2. Where two figures have the same line, they differ by up to 0.04 log units
# or 0.6 wt% SiO2, so this is the uncertainty of the boundaries.
WINCHESTER_FLOYD_LINES = {
    "Zr/TiO2-Nb/Y": (
        # Top of the subalkaline and alkali basalts, and basanite/nephelinite -
        # trachyandesite
        ((0.0264, 0.0050), (0.0491, 0.00466), (0.140, 0.00490), (0.183, 0.00497),
         (0.211, 0.00551), (0.237, 0.00673), (0.260, 0.00790), (0.316, 0.0103),
         (0.362, 0.0121), (0.420, 0.0138), (0.485, 0.0157), (0.650, 0.0190),
         (0.851, 0.0218), (1.06, 0.0240), (1.19, 0.0244), (1.44, 0.0241),
         (1.64, 0.0227), (2.83, 0.0161), (5.22, 0.0427)),
        # Andesite/basalt - andesite
        ((0.0604, 0.0114), (0.110, 0.0117), (0.192, 0.0121), (0.239, 0.0126),
         (0.315, 0.0133), (0.391, 0.0143), (0.485, 0.0157)),
        # Andesite - rhyodacite/dacite
        ((0.0217, 0.0646), (0.0598, 0.0443), (0.141, 0.0343), (0.349, 0.0262),
         (0.390, 0.0259), (0.487, 0.0262), (0.650, 0.0276)),
        # Rhyodacite/dacite - rhyolite
        ((0.190, 0.125), (0.660, 0.0850)),
        # Subalkaline - alkaline rocks
        ((0.650, 0.00156), (0.650, 0.0567), (0.660, 0.0850), (0.920, 0.140)),
        # Rhyolite - comendite/pantellerite, and trachyandesite - trachyte
        ((0.330, 0.720), (0.440, 0.447), (0.920, 0.140), (1.17, 0.0984), (2.16, 0.0677),
         (3.99, 0.0466), (5.22, 0.0427), (9.63, 0.0427)),
        # Comendite/pantellerite - trachyte and phonolite
        ((1.17, 0.0984), (1.84, 1.32), (1.57, 4.92)),
        # Trachyte - phonolite
        ((1.84, 1.32), (2.03, 0.592), (2.72, 0.355), (5.99, 0.189), (9.63, 0.141)),
        # Alkali basalt - basanite/nephelinite
        ((2.83, 0.00423), (2.83, 0.0161)),
    ),
    "SiO2-Nb/Y": (
        # Top of the basalts
        ((0.0180, 53), (4.30, 53)),
        # Andesite and trachyandesite - more evolved rocks, and phonolite - basanite
        ((0.0311, 63), (0.297, 63), (0.448, 62.8), (0.670, 62.6), (1.02, 61.4),
         (1.62, 60), (1.86, 59.5), (2.19, 58.6), (2.72, 57.1), (3.32, 55.9),
         (3.71, 54.8), (4.30, 53), (7.52, 50.7)),
        # Rhyodacite/dacite - rhyolite, and rhyolite - comendite/pantellerite
        ((0.0750, 73), (0.740, 73), (1.13, 75.6), (1.56, 76.9)),
        # Subalkaline - alkaline rocks
        ((0.670, 45.7), (0.670, 62.6), (0.710, 66.5), (0.740, 73)),
        # Trachyte - comendite/pantellerite
        ((0.710, 66.5), (10.3, 66.5)),
        # Phonolite - trachyte
        ((1.62, 60), (10.7, 60)),
        # Alkali basalt - basanite/nephelinite
        ((1.33, 42.3), (2.61, 45.2), (2.90, 46.1), (3.26, 48.1), (4.30, 53)),
    ),
    "SiO2-Zr/TiO2": (
        # Top of the basalts and basanite
        ((0.00209, 53), (0.0163, 53), (0.0208, 53), (0.0310, 53), (0.148, 48.5)),
        # Andesite and trachyandesite - more evolved rocks
        ((0.00561, 63), (0.0199, 63), (0.0284, 62.9), (0.0370, 62.7), (0.0417, 62.5),
         (0.0498, 62), (0.0612, 61.5), (0.0733, 60.9), (0.0922, 59.9)),
        # Rhyodacite/dacite - rhyolite
        ((0.00982, 73), (0.247, 73)),
        # Andesite - trachyandesite
        ((0.0142, 53), (0.0370, 62.7)),
        # Rhyodacite/dacite and rhyolite - trachyte and comendite/pantellerite
        ((0.0370, 62.7), (0.0746, 66.5), (0.247, 73), (0.698, 79)),
        # Trachyte - comendite/pantellerite
        ((0.0746, 66.5), (1.30, 66.5)),
        # Trachyandesite - phonolite, and phonolite - trachyte
        ((0.0208, 53), (0.0266, 54.5), (0.0329, 55.6), (0.0403, 56.6), (0.0606, 58.2),
         (0.0922, 59.9), (0.229, 60.5), (4.98, 62)),
        # Subalkaline basalt - alkali basalt
        ((0.00972, 48.4), (0.0163, 53)),
        # Alkali basalt - basanite/trachybasanite/nephelinite
        ((0.00875, 44), (0.0310, 53)),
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
    figures that redraw the originals, and are drawn only between the digitized points.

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
    fmt = _options("fmt", fmt_default, fmt)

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
        data: DataFrame with a numeric column for each component of the diagram: Nb, Y
            and Zr in ppm, and TiO2 and SiO2 in wt%. Or a sequence of two 1D arrays [x,
            y] with the values of the axes, for example [Nb/Y, Zr/TiO2]; there, Zr/TiO2
            must be Zr (ppm) / (10000 TiO2 (wt%)). It is not modified. Negative and
            infinite values are taken as missing, with a warning. Samples in which any
            of the components is missing or zero are not plotted.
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
    fmt = _options("fmt", fmt_default, fmt, ("title", "grid"))
    opt = _options("opt", opt_default, opt)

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
        amounts, normalize = _read_major(data, required,
                                         y_name == "SiO2" and opt["closure"])
        components = amounts[required]
        positive = components.mask(components == 0)
        values = pd.DataFrame({x_name: _axis_values(positive, x_name),
                               y_name: _axis_values(positive, y_name)})
    elif isinstance(data, (list, tuple)) and len(data) == 2:
        components = _arrays_to_frame([x_name, y_name], data)
        values = components.mask(components == 0)
        normalize = False
    else:
        raise TypeError(f"data must be a DataFrame or a sequence [{x_name}, {y_name}]")

    plot_data = values.copy()
    if normalize:
        normalized = _normalize_major(amounts, ["SiO2"])["SiO2"]
        plot_data["SiO2"] = normalized.mask(values["SiO2"].isnull())

    zero = (components == 0).any(axis=1).sum()
    note = ""
    if zero > 0:
        note = (f"Of these, {zero} have zeros, which are not valid in these "
                "diagrams.")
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
        _warn_incomplete_closure(amounts, plot_data)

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
