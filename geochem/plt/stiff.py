"""Stiff diagrams: a polygon for each water analysis, in meq/L."""

import math
from numbers import Real

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import cbook
from matplotlib.patches import Patch, Polygon
from typing import Any, Dict, Mapping, Optional, Sequence, Tuple, Union

from .._messages import _collecting, _notify, _samples, _track
from ._common import (_check_unique, _group_legend, _options, _report_ungrouped,
                      _set_group_label, _split_groups)
from ..water import MAJOR_IONS, OPTIONAL_IONS, _exceeds, _major_meq

# Rows from top to bottom, (cation, anion), in the order of Hem (1985, p. 175, fig. 32)
_ROWS = (("Na + K", "Cl"), ("Ca", "HCO$_3$"), ("Mg", "SO$_4$"))
_WITH_CO3 = (_ROWS[0], ("Ca", "HCO$_3$ + CO$_3$"), _ROWS[2])

_OPT_DEFAULT = {"units": "mg/L", "censored": "half", "tolerance": 5,
                "drop_unbalanced": False, "report": True}
_COLOR = "tab:blue"
# More panels than these are not legible, and the image could be too large to draw
_MAX_PANELS = 100


def _stiff_widths(meq: pd.DataFrame) -> pd.DataFrame:
    """Return the widths of the rows, in meq/L: three cations and three anions."""
    carbonate = meq["HCO3"]
    if "CO3" in meq.columns:
        # _major_meq has already reported the samples without CO3
        carbonate = carbonate + meq["CO3"].fillna(0)
    return pd.DataFrame({"Na+K": meq["Na"] + meq["K"], "Ca": meq["Ca"], "Mg": meq["Mg"],
                         "Cl": meq["Cl"], "HCO3+CO3": carbonate, "SO4": meq["SO4"]})


def _round_up(value: float) -> float:
    """Return the first round number that is not less than value."""
    power = 10.0 ** math.floor(math.log10(value))
    for step in (1, 1.5, 2, 3, 4, 5, 6, 8, 10):
        # Without the tolerance, 0.3 could be taken as larger than 3 * 0.1
        if value <= step * power * (1 + 1e-9):
            return step * power
    return 10 * power


def _check_scale(scale: Any, words: Sequence[str]) -> None:
    """Raise a ValueError if scale is neither one of words nor a positive number."""
    if isinstance(scale, str) and scale in words:
        return
    if (isinstance(scale, (bool, np.bool_)) or not isinstance(scale, Real)
            or not 0 < scale < np.inf):
        options = "".join(f"{word!r}, or " for word in words)
        raise ValueError(f"fmt['scale'] must be {options}a positive number (meq/L), "
                         f"not {scale!r}")


def _check_inside(widths: pd.DataFrame, scale: float) -> None:
    """Raise a ValueError if any sample is wider than the scale given by the user."""
    largest = widths.max().max()
    if _exceeds(largest, scale):
        raise ValueError(f"fmt['scale'] is {scale:g} meq/L, but the samples have "
                         f"values up to {largest:.4g} meq/L, and their shape would be "
                         "cut")


def _polygon_style(fmt_plt: Optional[Dict[str, Any]], color: Any) -> Dict[str, Any]:
    """Return the properties of the polygon: the defaults and those of the user."""
    user = cbook.normalize_kwargs(fmt_plt, Polygon)
    # 'color' is that of the face and of the edge, and Matplotlib warns if all are given
    colors = {} if "color" in user else {"facecolor": color, "edgecolor": "black"}
    return {**colors, "linewidth": 1, "alpha": 0.75, "zorder": 2, **user}


def _draw_polygon(ax: plt.Axes, widths: pd.Series, style: Dict[str, Any]) -> None:
    """Add the polygon of a sample, clockwise from the upper left corner."""
    points = [(widths["Cl"], 0), (widths["HCO3+CO3"], -1), (widths["SO4"], -2),
              (-widths["Mg"], -2), (-widths["Ca"], -1), (-widths["Na+K"], 0)]
    ax.add_patch(Polygon(points, closed=True, **style))


def stiff_diagram(fmt: Optional[Dict[str, Any]] = None,
                  ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the axes of a Stiff diagram (Stiff, 1951) without samples.

    The cations are to the left of the central line and the anions to the right, both in
    meq/L. The rows are at y = 0, -1 and -2, in the order of Hem (1985, p. 175): Na + K
    and Cl, Ca and HCO3, Mg and SO4.

    Args:
        fmt: Overrides for these keys. It is not modified.
            'title': title of the diagram ("").
            'scale': meq/L at both ends of the horizontal axis (10).
            'labels': names of the rows, three pairs (cation, anion) from top to bottom.
            'labelsize': font size of the names of the rows (9).
            'show': call plt.show() at the end (False).
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the diagram.

    Raises:
        ValueError: If 'scale' or 'labels' is not valid.
    """
    fmt_default = {"title": "", "scale": 10, "labels": _ROWS, "labelsize": 9,
                   "show": False}
    fmt = _options("fmt", fmt_default, fmt)
    scale = fmt["scale"]
    _check_scale(scale, ())
    labels = [tuple(pair) for pair in fmt["labels"]]
    if len(labels) != 3 or any(len(pair) != 2 for pair in labels):
        raise ValueError("fmt['labels'] must have three pairs of names, "
                         "(cation, anion)")
    if ax is None:
        _, ax = plt.subplots(figsize=(5, 2.6))

    ax.axvline(0, color="black", linewidth=1, zorder=2.5)
    for i, pair in enumerate(labels):
        ax.axhline(-i, color="0.8", linewidth=0.8, zorder=1)
        for x, side, name in ((-0.02, "right", pair[0]), (1.02, "left", pair[1])):
            ax.text(x, -i, name, transform=ax.get_yaxis_transform(), ha=side,
                    va="center", fontsize=fmt["labelsize"])
    ax.set_xlim(-scale, scale)
    ax.set_ylim(-2.4, 0.4)
    ax.set_yticks([])
    ticks = [-scale, -scale / 2, 0, scale / 2, scale]
    # Both sides are positive amounts
    ax.set_xticks(ticks, [f"{abs(tick):g}" for tick in ticks])
    ax.tick_params(axis="x", labelsize=0.9 * fmt["labelsize"])
    ax.set_xlabel("Cations (meq/L)  |  Anions (meq/L)", fontsize=0.9 * fmt["labelsize"])
    for side in ("left", "right", "top"):
        ax.spines[side].set_visible(False)
    ax.set_title(fmt["title"], fontsize=1.1 * fmt["labelsize"])
    if fmt["show"]:
        plt.show()
    return ax


def _one_sample(data: Any) -> Union[pd.DataFrame, list]:
    """Return a single analysis as a table of one row, or as arrays of one value."""
    if isinstance(data, pd.DataFrame):
        if len(data) != 1:
            raise ValueError(f"data has {len(data)} samples, and stiff_sample draws "
                             "only one. Use stiff() to draw all of them")
        return data
    if isinstance(data, (pd.Series, Mapping)):
        items = [(name, value) for name, value in data.items()
                 if isinstance(name, str) and name in MAJOR_IONS + OPTIONAL_IONS]
        table = pd.DataFrame([[value for _, value in items]], dtype=object)
        # Repeated names stay, and are rejected as in a DataFrame
        return table.set_axis([name for name, _ in items], axis=1)
    if isinstance(data, (list, tuple, np.ndarray)) and np.ndim(data) == 1:
        return [[value] for value in data]
    raise TypeError("data must be a sample: a row of a DataFrame, a DataFrame with one "
                    "row, or a sequence of numbers: "
                    f"{', '.join(MAJOR_IONS)}[, {OPTIONAL_IONS[0]}]")


@_track
def stiff_sample(data: Union[pd.Series, pd.DataFrame, Mapping, Sequence[float]],
                 fmt: Optional[Dict[str, Any]] = None,
                 opt: Optional[Dict[str, Any]] = None,
                 ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the Stiff diagram of one sample.

    To compare several samples drawn with this function, give all of them the same
    'scale'. stiff() does it.

    Args:
        data: One analysis: a row of a DataFrame (df.loc[label]), a DataFrame with one
            row, a dictionary, or a sequence of numbers in the order Ca, Mg, Na, K, Cl,
            SO4, HCO3 and, if it was measured, CO3. It is not modified. CO3 is added to
            HCO3, in meq, and the name of the row says it. HCO3 can be the total
            alkalinity as HCO3, with the conditions of ion_balance.
        fmt: Overrides for these keys. It is not modified.
            'title', 'labels', 'labelsize': as in stiff_diagram.
            'scale': meq/L at both ends of the axis, or 'sample' (default) for a round
                number just larger than the values of the sample.
            'fmt_plt': properties of the polygon, added to the defaults, such as
                {'facecolor': 'tab:orange', 'alpha': 1}.
            'show': call plt.show() at the end (True).
        opt: Overrides for 'units', 'censored', 'tolerance' and 'report', as in stiff.
            Negative and infinite concentrations are always reported.
            It is not modified.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the plot.

    Raises:
        TypeError: If data is not a sample as described above.
        ValueError: If an ion is missing (also a negative or infinite value) or
            unreadable, if all of them are zero, if a value is larger than 'scale', or
            if an option is not valid.
    """
    fmt_default = {"scale": "sample", "fmt_plt": None, "show": True}
    template = ("title", "labels", "labelsize")
    fmt = _options("fmt", fmt_default, fmt, template)
    opt = _options("opt", {key: value for key, value in _OPT_DEFAULT.items()
                           if key != "drop_unbalanced"}, opt)
    _check_scale(fmt["scale"], ("sample",))
    meq = _major_meq(_one_sample(data), {**opt, "drop_unbalanced": False}, "plotted")
    widths = _stiff_widths(meq)
    if widths.isna().any(axis=None):
        raise ValueError("The sample cannot be drawn: an ion is missing, also if it is "
                         "negative or infinite, or is not a number. A missing ion is "
                         "not zero")
    if widths.max().max() <= 0:
        raise ValueError("The sample cannot be drawn: all the ions are zero")
    scale = fmt["scale"]
    if scale == "sample":
        scale = _round_up(widths.max().max())
    _check_inside(widths, scale)

    fmt_diagram = {"labels": _labels(meq), "scale": scale,
                   **{key: fmt[key] for key in template if key in fmt}}
    ax = stiff_diagram(fmt=fmt_diagram, ax=ax)
    _draw_polygon(ax, widths.iloc[0], _polygon_style(fmt["fmt_plt"], _COLOR))
    if fmt["show"]:
        plt.show()
    return ax


def _labels(meq: pd.DataFrame) -> Tuple[Tuple[str, str], ...]:
    """Return the names of the rows, which say if any sample has CO3."""
    has_co3 = "CO3" in meq.columns and meq["CO3"].notna().any()
    return _WITH_CO3 if has_co3 else _ROWS


def _sample_names(data: Any, label: Any, count: int) -> list:
    """Return the title of each panel: a column, the index, or the position."""
    if not isinstance(data, pd.DataFrame):
        if label is not None:
            _notify(
                "label_missing",
                f"Warning: Column '{label}' not found. The titles are the positions "
                "of the samples.",
                column=label,
            )
        return [str(i) for i in range(count)]
    if label is None and "Sample" in data.columns:
        label = "Sample"
    if label is not None and label not in data.columns:
        _notify(
            "label_missing",
            f"Warning: Column '{label}' not found. The titles are the index of data.",
            column=label,
        )
        label = None
    if label is None:
        return [str(name) for name in data.index]
    _check_unique(data, [label])
    # A sample without a name is identified by the index
    return [str(index) if pd.isna(name) else str(name)
            for name, index in zip(data[label], data.index)]


@_track
def stiff(data: Union[pd.DataFrame, Sequence[np.ndarray]],
          fmt: Optional[Dict[str, Any]] = None,
          opt: Optional[Dict[str, Any]] = None) -> plt.Figure:
    """
    Draw the Stiff diagram of each sample, in a grid with the same scale.

    The shape shows which ions dominate, and the width, how concentrated the water is.
    The widths can be compared only if all the panels have the same scale.

    Args:
        data: DataFrame with the columns 'Ca', 'Mg', 'Na', 'K', 'Cl', 'SO4' and 'HCO3',
            and 'CO3' if it was measured, or a sequence of 1D arrays in this order.
            It is not modified. CO3 is added to HCO3, in meq, and the name of the row
            says it. HCO3 can be the total alkalinity as HCO3, with the conditions of
            ion_balance.
            Negative and infinite values are taken as missing, with a warning. Samples
            without one of the seven ions, or with an unreadable text, are never
            plotted: a missing ion is not zero.
        fmt: Overrides for these keys. It is not modified.
            'title': title of the figure ("Stiff diagrams").
            'label': column with the names of the samples, for the title of each panel.
                By default (None), 'Sample' if it exists, or the index.
            'groupby': column used to color the samples by group (None). Those without a
                group are in 'Others', in gray.
            'scale': 'common' (default) uses the same scale in all the panels; 'sample',
                one for each panel, so that the widths cannot be compared; a number is
                the common scale, in meq/L. The figure says which one was used.
            'ncols': number of columns of the grid (3).
            'labelsize': font size of the names of the rows (9).
            'fmt_plt': properties of the polygons, added to the defaults, such as
                {'alpha': 1}. The color of the faces is not used with 'groupby'.
            'legend': add a legend when using groupby (True).
            'show': call plt.show() at the end (True).
        opt: Overrides for these keys. It is not modified.
            'units': units of data, 'mg/L' (default) or 'meq/L'.
            'censored': 'half' (default) takes the text '<x' as x/2, as preproc;
                'missing' takes it as missing.
            'tolerance': a warning counts the samples with a charge balance error larger
                than this value, in % (5). None skips it.
            'drop_unbalanced': leave out these samples (False).
            'report': print the messages about the samples (True). Negative and
                infinite concentrations are always reported.

    Returns:
        The Figure, with an Axes for each sample, in the order of data.

    Raises:
        TypeError: If data is neither a DataFrame nor a sequence of seven or eight
            arrays.
        ValueError: If a column used is missing or repeated, if the arrays are not 1D or
            have different lengths, if there are booleans, dates or complex numbers, if
            no sample can be drawn or there are more than 100, if a value is larger than
            the 'scale' given, or if an option is not valid.
    """
    fmt_default = {"title": "Stiff diagrams", "label": None, "groupby": None,
                   "scale": "common", "ncols": 3, "labelsize": 9, "fmt_plt": None,
                   "legend": True, "show": True}
    fmt = _options("fmt", fmt_default, fmt)
    opt = _options("opt", _OPT_DEFAULT, opt)
    _check_scale(fmt["scale"], ("common", "sample"))
    ncols = fmt["ncols"]
    if isinstance(ncols, bool) or not isinstance(ncols, (int, np.integer)) or ncols < 1:
        raise ValueError(f"fmt['ncols'] must be a positive integer, not {ncols!r}")
    groupby = fmt["groupby"]
    if isinstance(data, pd.DataFrame):
        _check_unique(data, [groupby])

    meq = _major_meq(data, opt, "plotted")
    widths = _stiff_widths(meq)
    total = len(widths)
    empty = widths.max(axis=1) <= 0
    if empty.any() and (opt["report"] or _collecting()):
        _notify(
            "zero_total",
            f"{empty.sum()} samples out of {total} have only zeros and are not "
            "plotted.",
            mask=empty,
            reason=True,
            emit=opt["report"],
        )
    _samples(~empty & widths.notna().all(axis=1))
    widths = widths[~empty].dropna()

    colors = {}
    groups = None
    if groupby is not None and not (
        isinstance(data, pd.DataFrame) and groupby in data.columns
    ):
        _notify(
            "group_column_missing",
            f"Warning: Grouping column '{groupby}' not found. "
            "Plotting all data together.",
            column=groupby,
        )
    elif groupby is not None:
        groups = data[groupby].reset_index(drop=True)
        _report_ungrouped(groups, groups.index.isin(widths.index))
        # Every group has a color, also those without valid samples
        groups, colors = _split_groups(groups)
    if widths.empty:
        raise ValueError("No sample can be drawn")
    if len(widths) > _MAX_PANELS:
        raise ValueError(f"There are {len(widths)} samples to draw, and the limit is "
                         f"{_MAX_PANELS}. Select fewer samples")

    names = _sample_names(data, fmt["label"], total)
    if isinstance(fmt["scale"], str):
        common = _round_up(widths.max().max())
    else:
        common = fmt["scale"]
        _check_inside(widths, common)

    ncols = min(ncols, len(widths))
    nrows = math.ceil(len(widths) / ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(max(5, 4 * ncols), 2 * nrows + 1),
                             squeeze=False)
    fmt_plt = cbook.normalize_kwargs(fmt["fmt_plt"], Polygon)
    if colors:
        for key in ("color", "facecolor"):
            if fmt_plt.pop(key, None) is not None:
                _notify(
                    "unused_color",
                    f"The {key} of fmt['fmt_plt'] is not used with 'groupby': each "
                    "group has its own color.",
                )
    for ax, (row, sample) in zip(axes.flat, widths.iterrows()):
        scale = _round_up(sample.max()) if fmt["scale"] == "sample" else common
        stiff_diagram(fmt={"title": names[row], "scale": scale, "labels": _labels(meq),
                           "labelsize": fmt["labelsize"]}, ax=ax)
        color = colors[groups[row]] if colors else _COLOR
        _draw_polygon(ax, sample, _polygon_style(fmt_plt, color))
    for ax in axes.flat[len(widths):]:
        ax.remove()

    if fmt["scale"] == "sample":
        note = "Each panel has its own scale: do not compare the widths"
    else:
        note = f"Same scale in all the panels: {common:g} meq/L on each side"
    # The heights are in inches, so that they do not depend on the number of rows
    height = fig.get_size_inches()[1]
    title = fig.suptitle(fmt["title"], fontsize=14, y=1 - 0.1 / height, va="top")
    # The space for the title is already in rect, below: do not leave it twice
    title.set_in_layout(False)
    fig.text(0.5, 1 - 0.42 / height, note, ha="center", va="top", fontsize=10)
    bottom = 0.0
    if colors and fmt["legend"]:
        used = groups[widths.index]
        handles = []
        for name, color in colors.items():
            if (used == name).any():
                handle = Patch(**_polygon_style(fmt_plt, color))
                _set_group_label(handle, name)
                handles.append(handle)
        columns = min(len(handles), max(1, 2 * ncols))
        lines = math.ceil(len(handles) / columns)
        bottom = (0.22 * lines + 0.15) / height
        _group_legend(fig, handles, [handle.get_label() for handle in handles],
                      loc="lower center", ncol=columns, fontsize=9,
                      bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, bottom, 1, 1 - 0.7 / height))
    # Otherwise, Jupyter would cut it out of the image
    title.set_in_layout(True)
    if fmt["show"]:
        plt.show()
    return fig
