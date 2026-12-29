"""Piper diagram: relative proportions of the major ions of water analyses."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from typing import Any, Dict, Optional, Sequence, Tuple, Union

from .._messages import _notify, _samples, _track
from ._common import (_check_unique, _group_legend, _options, _report_ungrouped,
                      _set_group_label, _split_groups)
from ..water import PIPER_GAP, _major_meq, _piper_percent, _piper_xy

_HEIGHT = np.sqrt(3) / 2
_LEFT = 100 + PIPER_GAP  # x of the lower left vertex of the triangle of the anions
_TICKS = (20, 40, 60, 80)

# Order and columns (x, y) of the three fields
_FIELDS = (("x_cation", "y_cation"), ("x_anion", "y_anion"), ("x_diamond", "y_diamond"))


def _cation(calcium: float, magnesium: float, alkalis: float) -> Tuple[float, float]:
    """Return the position of a composition (%) in the triangle of the cations."""
    return alkalis + magnesium / 2, magnesium * _HEIGHT


def _anion(carbonate: float, sulfate: float, chloride: float) -> Tuple[float, float]:
    """Return the position of a composition (%) in the triangle of the anions."""
    return _LEFT + chloride + sulfate / 2, sulfate * _HEIGHT


def _diamond(alkalis: float, carbonate: float) -> Tuple[float, float]:
    """Return the position in the diamond from Na + K and HCO3 + CO3 (%)."""
    right = _LEFT + 100 - carbonate
    return (alkalis + right) / 2, (right - alkalis) * _HEIGHT


def _line(ax: plt.Axes, start: Tuple[float, float], end: Tuple[float, float],
          **style: Any) -> None:
    """Draw a straight line of the template."""
    ax.plot(*zip(start, end), **style)


def _draw_grid(ax: plt.Axes, size: float) -> None:
    """Draw the lines of the grid, every 20 %, and their numbers."""
    style = {"color": "0.8", "linewidth": 0.6, "zorder": 1}
    text = {"fontsize": size, "color": "0.35", "ha": "center", "va": "center",
            "rotation_mode": "anchor"}
    for p in _TICKS:
        q = 100 - p
        for place in (_cation, _anion):
            _line(ax, place(p, q, 0), place(p, 0, q), **style)
            _line(ax, place(q, p, 0), place(0, p, q), **style)
            _line(ax, place(q, 0, p), place(0, q, p), **style)
        _line(ax, _diamond(p, 0), _diamond(p, 100), **style)
        _line(ax, _diamond(0, p), _diamond(100, p), **style)

        # Each number is next to the end of its line, on the side where it increases
        x, y = _cation(p, 0, q)
        ax.text(x, y - 4, f"{p}", **text)
        x, y = _cation(q, p, 0)
        ax.text(x - 4, y + 1.5, f"{p}", **text)
        x, y = _cation(0, q, p)
        ax.text(x + 4, y + 1.5, f"{p}", **text)
        x, y = _anion(q, 0, p)
        ax.text(x, y - 4, f"{p}", **text)
        x, y = _anion(p, q, 0)
        ax.text(x - 4, y + 1.5, f"{p}", **text)
        x, y = _anion(0, p, q)
        ax.text(x + 4, y + 1.5, f"{p}", **text)
        x, y = _diamond(0, q)  # SO4 + Cl = p
        ax.text(x - 4, y + 1.5, f"{p}", **text)
        x, y = _diamond(q, 0)  # Ca + Mg = p
        ax.text(x + 4, y + 1.5, f"{p}", **text)


def _draw_names(ax: plt.Axes, size: float) -> None:
    """Write the name of each side, with an arrow where its percentage increases."""
    text = {"fontsize": size, "ha": "center", "va": "center",
            "rotation_mode": "anchor"}
    out = 9.5  # distance to the side
    dx, dy = out * _HEIGHT, out / 2
    x, y = _cation(50, 0, 50)
    ax.text(x, y - out, "\u2190 Ca", **text)
    x, y = _cation(50, 50, 0)
    ax.text(x - dx, y + dy, "Mg \u2192", rotation=60, **text)
    x, y = _cation(0, 50, 50)
    ax.text(x + dx, y + dy, "Na + K \u2192", rotation=-60, **text)
    x, y = _anion(50, 0, 50)
    ax.text(x, y - out, "Cl \u2192", **text)
    x, y = _anion(50, 50, 0)
    ax.text(x - dx, y + dy, "\u2190 HCO$_3$ + CO$_3$", rotation=60, **text)
    x, y = _anion(0, 50, 50)
    ax.text(x + dx, y + dy, "\u2190 SO$_4$", rotation=-60, **text)
    x, y = _diamond(0, 50)
    ax.text(x - dx, y + dy, "SO$_4$ + Cl \u2192", rotation=60, **text)
    x, y = _diamond(50, 0)
    ax.text(x + dx, y + dy, "\u2190 Ca + Mg", rotation=-60, **text)
    for x, name in ((50, "Cations"), (_LEFT + 50, "Anions")):
        ax.text(x, -18, f"{name} (% meq)", fontsize=size, ha="center", va="center")


def _draw_facies(ax: plt.Axes, size: float) -> None:
    """Draw the limits of Back (1966) and the names of the fields."""
    style = {"color": "tab:brown", "linewidth": 1, "linestyle": "--", "zorder": 1.2}
    for place in (_cation, _anion):
        _line(ax, place(50, 50, 0), place(50, 0, 50), **style)
        _line(ax, place(50, 50, 0), place(0, 50, 50), **style)
        _line(ax, place(50, 0, 50), place(0, 50, 50), **style)
    for p in (10, 50, 90):
        _line(ax, _diamond(p, 0), _diamond(p, 100), **style)
        _line(ax, _diamond(0, p), _diamond(100, p), **style)

    # Under the samples, which have zorder 2
    text = {"fontsize": size, "color": "tab:brown", "ha": "center", "va": "center",
            "zorder": 1.5}
    third = 100 / 3
    for x, y, name in (
        (*_cation(67, 16.5, 16.5), "Calcium"),
        (*_cation(16.5, 67, 16.5), "Magnesium"),
        (*_cation(16.5, 16.5, 67), "Sodium-\npotassium"),
        (*_cation(third, third, third), "No\ndominant"),
        (*_anion(67, 16.5, 16.5), "Bicarbonate"),
        (*_anion(16.5, 67, 16.5), "Sulfate"),
        (*_anion(16.5, 16.5, 67), "Chloride"),
        (*_anion(third, third, third), "No\ndominant"),
        (*_diamond(30, 70), "Ca-HCO$_3$"), (*_diamond(30, 30), "Ca-SO$_4$-Cl"),
        (*_diamond(70, 30), "Na-Cl"), (*_diamond(70, 70), "Na-HCO$_3$"),
    ):
        ax.text(x, y, name, **text)


def piper_diagram(fmt: Optional[Dict[str, Any]] = None,
                  ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the Piper diagram (Piper, 1944) without samples.

    The triangle of the cations has the vertices Ca (0, 0), Na + K (100, 0) and Mg
    (top), and that of the anions, HCO3 + CO3 (120, 0), Cl (220, 0) and SO4 (top). The
    position of a sample in the diamond is the intersection of the parallels to the
    outer sides of the triangles. piper_coordinates() gives the positions of the
    samples in these axes.

    Args:
        fmt: Overrides for these keys. It is not modified.
            'title': title of the diagram ("Piper diagram").
            'vertsize': font size of the names of the sides (10). The numbers and the
                names of the facies are smaller.
            'grid': draw the lines every 20 %, with their numbers (True).
            'facies': draw the limits of the hydrochemical facies of Back (1966): 50 %
                in the triangles, and 10, 50 and 90 % in the diamond (False). The names
                of the four quarters of the diamond are only descriptive.
            'show': call plt.show() at the end (False).
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the diagram.
    """
    fmt_default = {"title": "Piper diagram", "vertsize": 10, "grid": True,
                   "facies": False, "show": False}
    fmt = _options("fmt", fmt_default, fmt)
    if ax is None:
        fig, ax = plt.subplots(figsize=(8.5, 8))
        fig.subplots_adjust(left=0.03, right=0.97, bottom=0.03, top=0.93)

    side = {"color": "black", "linewidth": 1.2, "zorder": 1.4}
    for place in (_cation, _anion):
        corners = (place(100, 0, 0), place(0, 100, 0), place(0, 0, 100))
        for i in range(3):
            _line(ax, corners[i], corners[(i + 1) % 3], **side)
    corners = (_diamond(0, 100), _diamond(0, 0), _diamond(100, 0), _diamond(100, 100))
    for i in range(4):
        _line(ax, corners[i], corners[(i + 1) % 4], **side)

    if fmt["grid"]:
        _draw_grid(ax, 0.7 * fmt["vertsize"])
    if fmt["facies"]:
        _draw_facies(ax, 0.75 * fmt["vertsize"])
    _draw_names(ax, fmt["vertsize"])

    ax.set_frame_on(False)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_aspect("equal")
    ax.set_xlim(-12, 100 + _LEFT + 12)
    ax.set_ylim(-23, (100 + _LEFT) * _HEIGHT + 6)
    ax.set_title(fmt["title"])
    if fmt["show"]:
        plt.show()
    return ax


@_track
def piper(data: Union[pd.DataFrame, Sequence[np.ndarray]],
          fmt: Optional[Dict[str, Any]] = None,
          opt: Optional[Dict[str, Any]] = None,
          ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot water analyses on the Piper diagram (Piper, 1944).

    Each sample has three points: % of the cations, % of the anions, both in meq, and
    their projection on the diamond. The diagram does not show the total concentration.

    Args:
        data: DataFrame with the columns 'Ca', 'Mg', 'Na', 'K', 'Cl', 'SO4' and 'HCO3',
            and 'CO3' if it was measured, or a sequence of 1D arrays in this order.
            It is not modified. CO3 is added to HCO3, in meq; without the column,
            HCO3 is used alone. It can be the total alkalinity as HCO3, with the
            conditions of ion_balance.
            Negative and infinite values are taken as missing, with a warning. Samples
            without one of the seven ions, or with an unreadable text, are never
            plotted: a missing ion is not zero.
        fmt: Overrides for these keys. It is not modified.
            'title', 'vertsize', 'grid', 'facies': as in piper_diagram.
            'groupby': column used to color the samples by group (None). Those without a
                group are in 'Others', in gray.
            'marker', 'linestyle', 'ms': symbols of the samples ("o", "", 6).
            'legend': add a legend when using groupby (True).
            'show': call plt.show() at the end (True).
        opt: Overrides for these keys. It is not modified.
            'units': units of data, 'mg/L' (default) or 'meq/L'.
            'censored': 'half' (default) takes the text '<x' as x/2, as preproc;
                'missing' takes it as missing.
            'tolerance': a warning counts the samples with a charge balance error larger
                than this value, in % (5). None skips it.
            'drop_unbalanced': leave out these samples (False).
            'dropna': leave out the samples that cannot be plotted (True). With False
                they are gaps in a line that joins the samples.
            'report': print the messages about the samples (True). Negative and
                infinite concentrations are always reported.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the plot.

    Raises:
        TypeError: If data is neither a DataFrame nor a sequence of seven or eight
            arrays.
        ValueError: If a column used is missing or repeated, if the arrays are not 1D or
            have different lengths, if there are booleans, dates or complex numbers, or
            if an option is not valid.
    """
    fmt_default = {"groupby": None, "marker": "o", "linestyle": "", "ms": 6,
                   "legend": True, "show": True}
    opt_default = {"units": "mg/L", "censored": "half", "tolerance": 5,
                   "drop_unbalanced": False, "dropna": True, "report": True}
    template = ("title", "vertsize", "grid", "facies")
    fmt = _options("fmt", fmt_default, fmt, template)
    opt = _options("opt", opt_default, opt)
    groupby = fmt["groupby"]
    if isinstance(data, pd.DataFrame):
        _check_unique(data, [groupby])

    meq = _major_meq(data, opt, "plotted")
    points = _piper_xy(_piper_percent(meq, "plotted", opt["report"]))
    valid = points.notna().all(axis=1)
    _samples(valid)
    if opt["dropna"]:
        points = points.dropna()

    if groupby is not None and not (
        isinstance(data, pd.DataFrame) and groupby in data.columns
    ):
        _notify(
            "group_column_missing",
            f"Warning: Grouping column '{groupby}' not found. "
            "Plotting all data together.",
            column=groupby,
        )
        groupby = None

    ax = piper_diagram(fmt={key: fmt[key] for key in template if key in fmt}, ax=ax)
    # The base functions tridata and scatter have only one field for each sample
    style = {key: fmt[key] for key in ("marker", "linestyle", "ms")}
    if groupby is None:
        for x, y in _FIELDS:
            ax.plot(points[x], points[y], color="tab:blue", **style)
    else:
        groups = data[groupby].reset_index(drop=True)
        _report_ungrouped(groups, valid)
        # Every group has a color, also those without valid samples
        groups, colors = _split_groups(groups)
        groups = groups[points.index]
        for name, group in points.groupby(groups, observed=True):
            for i, (x, y) in enumerate(_FIELDS):
                # Only one of the three has a name, for the legend
                line, = ax.plot(group[x], group[y], color=colors[name],
                                label="_nolegend_", **style)
                if i == 0:
                    _set_group_label(line, name)
        if fmt["legend"] and ax.get_legend_handles_labels()[0]:
            # In the empty corner to the right of the diamond
            _group_legend(ax, bbox_to_anchor=(1.0, 1.0), loc="upper right",
                          borderaxespad=0., fontsize=9)

    if fmt["show"]:
        plt.show()
    return ax
