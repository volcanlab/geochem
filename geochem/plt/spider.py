#!/usr/bin/env python
"""Spider diagrams: normalized multi-element patterns on a logarithmic axis."""

import textwrap
from numbers import Integral

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib import cbook
from matplotlib.category import UnitData
from matplotlib.colors import to_rgba
from matplotlib.gridspec import GridSpec
from matplotlib.layout_engine import LayoutEngine, PlaceHolderLayoutEngine
from matplotlib.lines import Line2D
from typing import Union, Iterable, List, Optional, Any, Dict, Sequence, Tuple

from .._messages import (_collecting, _defer, _notify, _samples, _source_columns,
                         _track)
from ._common import (_TI_PPM, _check_unique, _group_colors, _group_label,
                      _group_legend, _is_ungrouped, _options, _set_group_label,
                      _split_groups,
                      _ungrouped_message)
from ..parameters import getvalues_SM89
from ..utils import _discard_impossible, _impossible, _to_float

# Element (ppm) in 1 wt% of its oxide. K and P: 10000 * (mass of the element in the
# oxide) / (molecular weight of the oxide), with the weights of getvalues_molwt
_OXIDE_FACTORS = {"K": ("K2O", 8302), "Ti": ("TiO2", _TI_PPM), "P": ("P2O5", 4364)}

# Every adjustment of the data has its own option. 'as_reported' turns off all of them
_ADJUSTMENTS = ("dropna", "drop_nonpositive", "drop_empty", "bridge_gaps",
                "calc_from_oxides")
_OPT_DEFAULT = {"dropna": False, "drop_nonpositive": True, "drop_empty": True,
                "bridge_gaps": True, "max_gap": None, "calc_from_oxides": False,
                "as_reported": False, "report": True}

_NOTE_GID = "spider_note"

# What to draw: the samples, the area that they cover, or both
_MODES = ("samples", "area", "both")

# Width of the dashed edges of an area, in points
_AREA_GAP_WIDTH = 0.9

_MARKERS = ("o", "s", "^", "v", "<", ">", "p", "x", "H", "+", "*", "D", "|", "_", "d")

# Place in a message for the text about the hollow markers, known only after drawing
_HOLLOW = "<hollow>"


def _off(option: str) -> str:
    """Return the text that explains how to turn off an option."""
    return f"To turn it off: opt={{'{option}': False}}."


def _counts(table: pd.DataFrame) -> str:
    """Return 'Nb 1, Cr 11' from a boolean table, without the columns with none."""
    return ", ".join(f"{name} {count}" for name, count in table.sum().items() if count)


def _spider_options(opt: Optional[Dict[str, Any]]) -> Tuple[Dict[str, Any], List[str]]:
    """
    Return the complete options, and the messages about them.

    Raises:
        ValueError: If 'max_gap' is neither None nor an integer of 0 or more.
    """
    user = opt or {}
    opt = _options("opt", _OPT_DEFAULT, opt)
    max_gap = opt["max_gap"]
    if max_gap is not None and (isinstance(max_gap, bool)
                                or not isinstance(max_gap, Integral) or max_gap < 0):
        raise ValueError("opt['max_gap'] must be None or an integer of 0 or more, not "
                         f"{max_gap!r}")
    messages = []
    if not opt["as_reported"]:
        if max_gap is not None and not opt["bridge_gaps"]:
            messages.append(
                _defer(
                    "ignored_gap",
                    "Option ignored because of 'bridge_gaps': False: max_gap.",
                )
            )
        return opt, messages
    messages.append(
        _defer(
            "as_reported",
            "Data plotted as reported, without the adjustments of this "
            "function: zeros are kept, nothing is calculated or joined across "
            "gaps, and no element is left out for being empty. Only negative "
            "and infinite values are taken as missing. Changes made before are "
            "part of the data, for example those of preproc(), which replaces "
            "'<x' with x/2.",
        )
    )
    ignored = [name for name in _ADJUSTMENTS if user.get(name)]
    if max_gap is not None:
        ignored.append("max_gap")
    if ignored:
        messages.append(
            _defer(
                "ignored_options",
                f"Options ignored because of 'as_reported': {', '.join(ignored)}.",
                keys=ignored,
            )
        )
    return {**opt, **{name: False for name in _ADJUSTMENTS}}, messages


def _is_number(value: Any) -> bool:
    """Return whether a value of the data is a number, or is missing."""
    try:
        float(value)
    except (TypeError, ValueError):
        return bool(pd.isna(value))
    return True


def _numeric(data: pd.DataFrame, columns: Sequence[str]) -> pd.DataFrame:
    """
    Return the columns as floats, with NaN where a value is missing.

    Text that is not a number, such as '<3', is never converted here, because the value
    for a detection limit is a decision of the user.

    Raises:
        ValueError: If a value is not a number. The message identifies it.
    """
    selected = data[columns]
    try:
        return _to_float(selected)
    except (TypeError, ValueError):
        # By position: the index can have repeated labels
        wrong = [(i, j) for j in range(selected.shape[1])
                 for i, value in enumerate(selected.iloc[:, j])
                 if not _is_number(value)]
        if not wrong:
            raise
    i, j = wrong[0]
    where = f"index {data.index[i]}"
    names = [k for k, name in enumerate(data.columns) if str(name).strip() == "Sample"]
    if names:
        where = f"sample {str(data.iloc[i, names[0]])!r}, {where}"
    others = f" There are {len(wrong) - 1} more." if len(wrong) > 1 else ""
    raise ValueError(
        f"Column {str(selected.columns[j])!r} has a value that is not a number: "
        f"{str(selected.iat[i, j])!r} ({where}).{others} Prepare the DataFrame with "
        "gc.preproc(df) before. It replaces values such as '<x' with x/2, half of the "
        "detection limit, and any other text with a missing value. For another "
        "treatment, change these values yourself.")


def _spaced_names(data: pd.DataFrame, names: Sequence[str]) -> str:
    """Return a warning if any of the names is in data only with spaces around it."""
    spaced = [repr(name) for name in data.columns
              if isinstance(name, str) and name not in names
              and name.strip() in names and name.strip() not in data.columns]
    if not spaced:
        return ""
    return ("Warning: columns not used because their names have spaces: "
            f"{', '.join(spaced)}. gc.preproc(df) removes the spaces.")


def _as_table(data: Union[pd.DataFrame, np.ndarray],
              elements: Sequence[str]) -> pd.DataFrame:
    """Return data if it is a DataFrame, or an array as a DataFrame of elements."""
    if isinstance(data, pd.DataFrame):
        return data
    if not isinstance(data, np.ndarray):
        raise TypeError("Input data must be a pandas DataFrame or a 2D numpy array.")
    array = np.atleast_2d(data)
    if array.ndim != 2 or array.shape[1] != len(elements):
        raise ValueError(f"Array shape {array.shape} does not match elements length "
                         f"{len(elements)}")
    if len(set(elements)) != len(elements):
        raise ValueError("elements has repeated names")
    return pd.DataFrame(array, columns=elements)


def _concentrations(data: pd.DataFrame, elements: Sequence[str],
                    opt: Dict[str, Any], positions: bool
                    ) -> Tuple[pd.DataFrame, pd.DataFrame, List[str]]:
    """
    Read the elements and apply the adjustments that act on single values.

    Args:
        data: DataFrame from _as_table. It is not modified.
        elements: Elements to plot, in order.
        opt: Complete options, from _spider_options.
        positions: The samples do not have labels, because they come from an array.

    Returns:
        The values (float, NaN where missing), a boolean table of the same shape that
        is True where the value was calculated from an oxide, and the messages.
    """
    messages = []
    elements = list(dict.fromkeys(elements))
    absent = [name for name in elements if name not in data.columns]
    sources = {name: oxide for name, (oxide, _) in _OXIDE_FACTORS.items()
               if name in elements and oxide in data.columns}
    present = [name for name in elements if name not in absent]
    _check_unique(data, present)
    raw = _numeric(data, present)
    used = list(elements)
    if opt["calc_from_oxides"]:
        used += [oxide for name, (oxide, _) in _OXIDE_FACTORS.items()
                 if name in elements]
    spaced = _spaced_names(data, used)
    if spaced:
        messages.append(_defer("spaced_names", spaced))

    # An oxide can be plotted and also used to estimate an element. Check it once.
    oxide_names = list(sources.values()) if opt["calc_from_oxides"] else []
    extra_oxides = [name for name in oxide_names if name not in present]
    _check_unique(data, extra_oxides)
    _source_columns(present + extra_oxides,
                    estimates=sources if opt["calc_from_oxides"] else None)
    table = pd.concat([raw, _numeric(data, extra_oxides)], axis=1) if extra_oxides else raw
    unclean = table
    table, text = _impossible(table, positions=positions)
    if text:
        wrong = unclean.notna() & table.isna()
        if opt["report"]:
            messages.append(
                _defer(
                    "impossible_values", f"{text} No option turns this off.", mask=wrong
                )
            )
        else:
            _notify("impossible_values", text, mask=wrong)
    values, oxides = table[present], table[oxide_names]

    zero = values == 0
    if zero.any(axis=None):
        if opt["drop_nonpositive"]:
            values = values.mask(zero)
            messages.append(
                _defer(
                    "zero_removed",
                    "Zeros taken as missing, because a logarithmic "
                    "axis cannot show them: "
                    f"{_counts(zero)}. {_off('drop_nonpositive')}",
                    mask=zero,
                )
            )
        else:
            messages.append(
                _defer(
                    "zero_kept",
                    f"Zeros kept: {_counts(zero)}. A logarithmic "
                    "axis cannot show them, so "
                    "their lines go down to the edge of the plot.",
                    mask=zero,
                )
            )

    calculated = pd.DataFrame(False, index=values.index, columns=values.columns)
    if opt["calc_from_oxides"]:
        values, calculated, done = _calculate_from_oxides(oxides, elements, sources,
                                                          values)
        messages.extend(done)
        # Values that are in the data, but were not valid
        discarded = calculated[present] & raw.notna()
        if discarded.any(axis=None):
            messages.append(
                _defer(
                    "estimate_replaced",
                    "Some of these estimates take the place of a zero, "
                    "negative or infinite value in the data: "
                    f"{_counts(discarded)}.",
                    mask=discarded,
                )
            )
        absent = [name for name in absent if name not in values.columns]
    if absent:
        text = f"Not in the data, so not plotted: {', '.join(absent)}."
        available = [name for name in absent if name in sources]
        if available and not opt["calc_from_oxides"]:
            text += (f" {', '.join(available)} could be estimated from "
                     f"{', '.join(sources[name] for name in available)} with "
                     "opt={'calc_from_oxides': True}, but the result can be "
                     "unrealistic.")
        messages.append(_defer("element_missing", text, columns=absent))
    return values, calculated, messages


def _calculate_from_oxides(oxides: pd.DataFrame, elements: Sequence[str],
                           sources: Dict[str, str], values: pd.DataFrame
                           ) -> Tuple[pd.DataFrame, pd.DataFrame, List[str]]:
    """
    Estimate K, Ti and P (ppm) from K2O, TiO2 and P2O5 (wt%) where they are missing.

    Args:
        oxides: Columns of the oxides in sources (wt%), without impossible values.
        elements: Elements to plot, in order.
        sources: Oxide available in data for each of the elements K, Ti and P.
        values: Concentrations of the elements that data has.

    Returns:
        The values with the estimates, the table of _concentrations that is True where
        they are, and the messages. _draw_patterns replaces _HOLLOW in them.
    """
    table = values.reindex(columns=[name for name in elements
                                    if name in values.columns or name in sources])
    calculated = pd.DataFrame(False, index=table.index, columns=table.columns)
    done = []
    for name, oxide in sources.items():
        factor = _OXIDE_FACTORS[name][1]
        usable = table[name].isna() & (oxides[oxide] > 0)
        table[name] = table[name].where(~usable, factor * oxides[oxide])
        calculated[name] = usable
        if usable.any():
            done.append(f"{name} (ppm) = {factor} x {oxide} (wt%) in {usable.sum()} "
                        "samples")
    # An element without column and without any estimate is still not in the data
    empty = [name for name in sources
             if name not in values.columns and not calculated[name].any()]
    table = table.drop(columns=empty)
    calculated = calculated.drop(columns=empty)
    if done:
        text = (f"Warning: calculated, not measured{_HOLLOW}: {'; '.join(done)}"
                ". The oxides must be in wt% and the elements in ppm. The estimates "
                "can be unrealistic. Valid measured values are not replaced. "
                f"{_off('calc_from_oxides')}")
    else:
        text = ("Nothing was calculated from oxides: there are no missing K, Ti or P "
                "values with K2O, TiO2 or P2O5 columns to estimate them.")
    code = "oxide_estimate" if done else "no_estimate"
    return table, calculated, [_defer(code, text, mask=calculated, sources=sources)]


def _merge_order(current: List[str], new: Sequence[str]) -> List[str]:
    """Insert the new elements in the current ones, next to their neighbors in new."""
    order = list(current)
    for i, name in enumerate(new):
        if name in order:
            continue
        if i > 0:
            order.insert(order.index(new[i - 1]) + 1, name)
        else:
            known = [order.index(other) for other in new if other in order]
            order.insert(min(known) if known else len(order), name)
    return order


def _set_elements(ax: plt.Axes, elements: List[str], shown: List[str]
                  ) -> Tuple[List[str], Dict[str, Any], List[str]]:
    """
    Add elements to the x-axis, in order, together with those of previous calls.

    The state is kept in the units of the axis: Matplotlib discards them in ax.clear()
    and shares them between axes with the same x-axis.

    Args:
        ax: Axes to draw on.
        elements: Elements requested in this call, in order.
        shown: Those that need a position on the axis.

    Returns:
        The elements on the axis, in order; the state, with the 'records' of the
        samples and the 'areas' drawn before (see _draw_sample and _draw_area); and the
        elements that this call inserted among those of previous calls.
    """
    units = ax.xaxis.get_units()
    present = list(getattr(units, "_mapping", []))
    state = getattr(units, "_spider", None)
    if state is None:
        # The names could come from other plots of the user, so they do not move
        state = {"elements": present, "records": [], "areas": [], "notes": {}}
        order = present + [name for name in elements if name not in present]
    else:
        order = state["elements"] + [name for name in present
                                     if name not in state["elements"]]
        order = _merge_order(order, elements)
    state["elements"] = order
    on_axis = [name for name in order if name in present or name in shown]
    added = [name for name in on_axis if name not in present]
    if added:
        if present:
            # Every line of the axes moves to the new positions of its elements
            ax.xaxis.set_units(UnitData(on_axis))
        else:
            ax.xaxis.update_units(on_axis)
        ax.xaxis.get_units()._spider = state
    elif units is not None:
        units._spider = state
    return on_axis, state, added if state["records"] or state["areas"] else []


def _split_gaps(valid: np.ndarray, max_gap: Optional[int]
                ) -> Tuple[List[Tuple[int, int]], List[Tuple[int, int]]]:
    """
    Find the gaps between the positions that have a value.

    Args:
        valid: Positions with a value, in order.
        max_gap: Maximum number of consecutive missing elements to join, or None.

    Returns:
        The gaps to join and those to leave open, as the positions at both sides.
    """
    gaps = [(i, j) for i, j in zip(valid[:-1], valid[1:]) if j - i > 1]
    joined = [(i, j) for i, j in gaps if max_gap is None or j - i - 1 <= max_gap]
    return joined, [gap for gap in gaps if gap not in joined]


def _calculated_marker(line: Line2D) -> str:
    """Return a marker that, hollow, differs from the marker of the line."""
    marker = line.get_marker()
    face = to_rgba(line.get_markerfacecolor())
    solid = face[3] > 0 and face[:3] != (1, 1, 1) and line.get_fillstyle() != "none"
    if marker in Line2D.filled_markers and marker != "." and solid:
        return marker
    return "D" if marker == "o" else "o"


def _update_sample(record: Dict[str, Any], on_axis: List[str]) -> None:
    """
    Draw a sample with the elements that are now on the axis.

    Args:
        record: Sample from _draw_sample. Its lines, 'joined' and 'cut' are updated.
        on_axis: Elements on the axis, in order.
    """
    record["joined"], record["cut"] = set(), set()
    line = record["line"]
    ax = line.axes
    if ax is None:
        return  # Removed by the user
    values = np.array([record["values"].get(name, np.nan) for name in on_axis])
    line.set_data(on_axis, values)
    calculated = [i for i, name in enumerate(on_axis) if name in record["calculated"]]
    style = {"color": line.get_color(), "alpha": line.get_alpha(),
             "label": "_nolegend_"}
    if calculated:
        line.set_markevery([i for i in np.flatnonzero(~np.isnan(values))
                            if i not in calculated])
        points = ([on_axis[i] for i in calculated], values[calculated])
        if record["points"] is None:
            has_marker = line.get_marker() not in ("", " ", "None", None)
            record["points"], = ax.plot(
                *points, linestyle="", marker=_calculated_marker(line),
                markerfacecolor="white", markeredgecolor=line.get_color(),
                markersize=line.get_markersize() if has_marker else 5,
                zorder=line.get_zorder() + 0.1, gid="spider_calculated", **style)
        else:
            record["points"].set_data(*points)

    if not record["bridge"]:
        return
    gaps, cut = _split_gaps(np.flatnonzero(~np.isnan(values)), record["max_gap"])
    record["joined"] = {(on_axis[i], on_axis[j]) for i, j in gaps}
    record["cut"] = {(on_axis[i], on_axis[j]) for i, j in cut}
    if record["area"] is not None:
        # Where the area has no thickness, its dashed line is in the same place
        gaps = [(i, j) for i, j in gaps
                if (on_axis[i], on_axis[j]) not in record["area"]["flat"]]
    if not gaps and record["gaps"] is not None:
        # New elements made the gaps longer than max_gap, or the area draws them
        if record["gaps"].axes is not None:
            record["gaps"].remove()
        record["gaps"] = None
    if gaps:
        # One line for all the gaps of the sample, with a NaN between them
        names = [on_axis[i] for i, j in gaps for i in (i, j, j)]
        heights = [y for i, j in gaps for y in (values[i], values[j], np.nan)]
        if record["gaps"] is None:
            width = 0.8 * line.get_linewidth()
            # The dashes have to differ from the line of the user
            linestyle = (0, (4, 3)) if line.get_linestyle() == "-" else (0, (1, 2))
            if record["area"] is not None and line.get_linestyle() == "-":
                # As long as those of the area. If the lines are close, the dashes of
                # one do not fill the spaces of the other
                scale = _AREA_GAP_WIDTH / max(width, 0.1)
                linestyle = (0, (4 * scale, 3 * scale))
            record["gaps"], = ax.plot(
                names, heights, linestyle=linestyle, marker="", linewidth=width,
                zorder=line.get_zorder() - 0.1, gid="spider_gaps", **style)
        else:
            record["gaps"].set_data(names, heights)


def _draw_sample(ax: plt.Axes, on_axis: List[str], values: pd.Series,
                 calculated: pd.Series, opt: Dict[str, Any], style: Dict[str, Any],
                 area: Optional[Dict[str, Any]]) -> Dict[str, Any]:
    """
    Draw one sample.

    Args:
        ax: Axes to draw on.
        on_axis: Elements on the axis, in order.
        values: Values of the sample, with the elements in the index.
        calculated: True for the elements calculated from an oxide.
        opt: Complete options, from _spider_options.
        style: Arguments of ax.plot for the measured values.
        area: Area of the group of the sample, from _draw_area, or None.

    Returns:
        Record of the sample, which lets a later call on the same axes insert more
        elements: 'line' (Line2D of the measured values), 'gaps' and 'points' (those
        of the gaps and of the calculated values, or None), 'values', 'calculated',
        'area', 'bridge', 'max_gap', and the gaps that are 'joined' and 'cut' (longer
        than 'max_gap'), as sets with the elements at both sides of each one.
    """
    line, = ax.plot(on_axis, values.reindex(on_axis).to_numpy(), **style)
    record = {"line": line, "gaps": None, "points": None, "area": area,
              "values": values.dropna().to_dict(),
              "calculated": set(calculated.index[calculated]),
              # Without a line between contiguous elements, there is none in the gaps
              "bridge": opt["bridge_gaps"] and (
                  line.get_linestyle() not in ("None", "", " ")),
              "max_gap": opt["max_gap"]}
    _update_sample(record, on_axis)
    return record


def _darker(color: Any, tone: float = 0.6) -> Tuple[float, float, float, float]:
    """Return a darker tone of a color: 0 is black and 1 is the same color."""
    red, green, blue, alpha = to_rgba(color)
    return tone * red, tone * green, tone * blue, alpha


def _next_color(ax: plt.Axes) -> Any:
    """Take the next color of the axes, as ax.plot does, without drawing anything."""
    line, = ax.plot([], [])
    line.remove()
    return line.get_color()


def _has_area(ax: plt.Axes, area: Dict[str, Any]) -> bool:
    """Return whether an area is still on the axes."""
    return any(artist.axes is ax for artist in area["artists"])


def _update_area(area: Dict[str, Any], on_axis: List[str]) -> None:
    """
    Draw an area again with the elements that are now on the axis.

    Contiguous elements with a value make an area with a solid edge. A joined gap has a
    paler fill and dashed edges, or only a dashed line if the area has no thickness. An
    element without neighbors is a vertical bar.

    Args:
        area: Area from _draw_area. Its artists and its gaps are updated.
        on_axis: Elements on the axis, in order.
    """
    ax = area["ax"]
    area["joined"], area["cut"], area["flat"] = set(), set(), set()
    if area["artists"]:
        if not _has_area(ax, area):
            return  # Removed by the user
        for artist in area["artists"]:
            if artist.axes is not None:
                artist.remove()

    low = np.array([area["low"].get(name, np.nan) for name in on_axis])
    high = np.array([area["high"].get(name, np.nan) for name in on_axis])
    valid = np.flatnonzero(~np.isnan(low))
    *rgb, opacity = to_rgba(area["color"])
    edge = _darker(area["color"])

    def fill(positions: Sequence[int], alpha: float, **style: Any) -> Any:
        return ax.fill_between([on_axis[i] for i in positions], low[positions],
                               high[positions], facecolor=(*rgb, alpha * opacity),
                               edgecolor=edge, label="_nolegend_", **style)

    areas, bars, others = [], [], []
    for run in np.split(valid, np.flatnonzero(np.diff(valid) > 1) + 1):
        if len(run) > 1:
            areas.append(fill(run, 0.25, linewidth=1.3, zorder=area["zorder"],
                              gid="spider_area"))
        else:
            name, i = on_axis[run[0]], run[0]
            bars += ax.plot([name, name], [low[i], high[i]], color=edge, linewidth=1.6,
                            marker="_", markersize=8, markeredgewidth=1.6,
                            label="_nolegend_", zorder=area["zorder"],
                            gid="spider_area")

    if area["bridge"]:
        gaps, cut = _split_gaps(valid, area["max_gap"])
        area["joined"] = {(on_axis[i], on_axis[j]) for i, j in gaps}
        area["cut"] = {(on_axis[i], on_axis[j]) for i, j in cut}
        for i, j in gaps:
            sides = (on_axis[i], on_axis[j])
            edges = [low, high]
            if low[i] == high[i] and low[j] == high[j]:
                area["flat"].add(sides)
                edges = [low]
            else:
                others.append(fill([i, j], 0.08, linewidth=0, gid="spider_area_gaps",
                                   zorder=area["zorder"] - 0.001))
            # Both from left to right: the outline of the fill would come back over
            # the lower edge, and the dashes of a thin area would fill each other
            for limit in edges:
                others += ax.plot(sides, limit[[i, j]], color=edge,
                                  linewidth=_AREA_GAP_WIDTH, linestyle=(0, (4, 3)),
                                  marker="", label="_nolegend_",
                                  zorder=area["zorder"] - 0.001,
                                  gid="spider_area_edges")

    points = [(name, y) for name, limits in area["calculated"].items() for y in limits]
    if points:
        others += ax.plot(*zip(*points), linestyle="", marker="o", markersize=5,
                          markerfacecolor="white", markeredgecolor=edge,
                          label="_nolegend_", zorder=2.1, gid="spider_calculated")

    area["artists"] = areas + bars + others
    if area["grouped"]:
        _set_group_label(area["artists"][0], area["label"])
    elif area["label"] is not None:
        area["artists"][0].set_label(str(area["label"]))


def _draw_area(ax: plt.Axes, on_axis: List[str], values: pd.DataFrame,
               calculated: pd.DataFrame, color: Any, label: Any, zorder: float,
               opt: Dict[str, Any], mark: bool, grouped: bool) -> Dict[str, Any]:
    """
    Draw the area from the minimum to the maximum of each element in some samples.

    Args:
        ax: Axes to draw on.
        on_axis: Elements on the axis, in order.
        values: Values of the samples, with a column for each element.
        calculated: True where the value was calculated from an oxide.
        color: Color of the fill. The edge has a darker tone.
        label: Name in the legend, or None.
        zorder: Order of drawing, below the lines of the samples (2).
        opt: Complete options, from _spider_options.
        mark: Whether to put a hollow marker on the limits that are calculated values.
        grouped: Whether the label is a group name rather than a user label.

    Returns:
        Record of the area, which lets a later call insert more elements: 'ax',
        'artists', 'color', 'label', 'zorder', the limits 'low' and 'high' of each
        element, the limits that are 'calculated', the elements with estimates that are
        not limits ('inside'), 'bridge', 'max_gap', the gaps 'joined' and 'cut', as in
        _draw_sample, and those joined where the area has no thickness ('flat').
    """
    low, high = values.min().dropna(), values.max().dropna()
    # A limit of zero would hide the positive values between the limits
    positive = values.where(values > 0).min().min()
    if not np.isnan(positive):
        ax.update_datalim([(0, positive)], updatex=False)
    limits, inside = {}, []
    if mark:
        measured = values.mask(calculated)
        for name in low.index:
            limits[name] = [y for y in dict.fromkeys((low[name], high[name]))
                            if not (measured[name] == y).any()]
            if calculated[name].any() and not limits[name]:
                inside.append(name)
    area = {"ax": ax, "artists": [], "color": color, "label": label, "zorder": zorder,
            "grouped": grouped, "low": low.to_dict(), "high": high.to_dict(),
            "calculated": {name: found for name, found in limits.items() if found},
            "inside": inside, "bridge": opt["bridge_gaps"], "max_gap": opt["max_gap"]}
    _update_area(area, on_axis)
    return area


def _area_order(values: pd.DataFrame, areas: List[List[int]]) -> List[float]:
    """
    Return the zorder of each area, from 1 to 1.5, with the smallest ones on top.

    Args:
        values: Values to plot.
        areas: Positions of the samples of each area.
    """
    sizes = []
    for members in areas:
        samples = values.iloc[members]
        low, high = samples.min(), samples.max()
        # A limit of zero goes down to the edge of the plot
        ratio = (high / low.where(low > 0)).fillna(np.inf)[low.notna()]
        sizes.append(np.log10(ratio).mean())
    ranks = np.argsort(np.argsort([-size for size in sizes], kind="stable"))
    return [1 + 0.5 * rank / len(areas) for rank in ranks]


def _new_axes(legend: bool) -> plt.Axes:
    """Create a figure with space for the note and, beside the axes, for the legend."""
    width, height = plt.rcParams["figure.figsize"]
    _, ax = plt.subplots(figsize=(width + 2 if legend else width, height),
                         layout="constrained")
    return ax


def _layout_engine(ax: plt.Axes) -> Optional[LayoutEngine]:
    """Return the active layout engine of the figure, or None."""
    engine = ax.figure.get_layout_engine()
    return None if isinstance(engine, PlaceHolderLayoutEngine) else engine


def _write_note(ax: plt.Axes, records: List[Dict[str, Any]],
                areas: List[Dict[str, Any]]) -> None:
    """
    Explain, under the axes, the areas, the gaps and the calculated markers.

    The note replaces that of previous calls on the same axes. It hangs from the label
    of the x-axis, so it moves with it and with the names of the elements.
    """
    records = [record for record in records if record["line"].axes is ax]
    areas = [area for area in areas if _has_area(ax, area)]
    for text in list(ax.texts):
        if text.get_gid() == _NOTE_GID:
            text.remove()

    gaps = {record["line"].get_linestyle() == "-" for record in records
            if record["gaps"] is not None and record["gaps"].axes is ax}
    if any(area["flat"] for area in areas):
        gaps.add(True)
    calculated = set().union(*(record["calculated"] for record in [*records, *areas]))
    sentences = []
    if areas:
        sentences.append("Areas: from the minimum to the maximum of each element.")
    if any(area["joined"] - area["flat"] for area in areas):
        sentences.append("Paler areas with dashed edges: no sample of the area has a "
                         "valid value for the elements in between; they are not data.")
    if gaps:
        kinds = [name for name, solid in (("Dashed", True), ("dotted", False))
                 if solid in gaps]
        sentences.append(f"{' or '.join(kinds).capitalize()} lines: no valid value for "
                         "the elements in between; they are not data.")
    if calculated:
        names = [name for name in _OXIDE_FACTORS if name in calculated]
        oxides = [_OXIDE_FACTORS[name][0] for name in names]
        sentences.append(f"Hollow markers: {', '.join(names)} calculated from "
                         f"{', '.join(oxides)}, not measured.")
    if not sentences:
        return

    note = ax.annotate(" ".join(sentences), xy=(0, 0),
                       xycoords=("axes fraction", ax.xaxis.label), xytext=(0, -3),
                       textcoords="offset points", ha="left", va="top", fontsize=8,
                       color="dimgray", annotation_clip=False, gid=_NOTE_GID)
    # As wide as the axes, so that it does not reach a legend or other axes beside it.
    # The layout must not consider it before it is divided into lines
    note.set_in_layout(False)
    engine = _layout_engine(ax)
    if engine is not None:
        # The second .figure goes from a subfigure to its parent
        engine.execute(ax.figure.figure)
    outside = ax.get_tightbbox()  # also updates the position of the label
    frame = ax.get_window_extent()
    width = frame.width
    if engine is None:
        # A later tight_layout would take the space of the legend from the axes
        width = max(0.4 * width, width - max(0, outside.x1 - frame.x1))
    text = note.get_text()
    characters = int(0.92 * len(text) * width / note.get_window_extent().width)
    note.set_text("\n".join(textwrap.wrap(text, max(20, characters),
                                          break_long_words=False)))
    note.set_in_layout(True)
    if engine is None:
        _make_room(ax, note)


def _update_notes(ax: plt.Axes, note: bool, shared: bool) -> None:
    """
    Write or remove the note of the axes, for all the samples that they have.

    Args:
        ax: Axes of this call. The last call on them decides if they have a note.
        note: Whether these axes have a note.
        shared: Whether to update also the axes that share the x-axis, because new
            elements can open gaps in their samples. Each one keeps its own decision.
    """
    state = getattr(ax.xaxis.get_units(), "_spider", None)
    if state is None:
        return  # Nothing was drawn, neither now nor before
    state["notes"][ax] = note
    targets = [ax]
    if shared:
        drawn = [record["line"].axes for record in state["records"]]
        drawn += [area["ax"] for area in state["areas"] if _has_area(area["ax"], area)]
        targets = list(dict.fromkeys(axes for axes in [*drawn, ax] if axes is not None))
    for target in targets:
        if state["notes"].get(target):
            _write_note(target, state["records"], state["areas"])
        else:
            _write_note(target, [], [])


def _raise_bottom(ax: plt.Axes, missing: float) -> bool:
    """
    Raise the bottom of the axes by a fraction of the figure, unless it gets too small.

    In a grid of subplots every row changes, so that they keep the same height, and a
    later call to tight_layout still works.
    """
    fig = ax.figure
    spec = ax.get_subplotspec()
    grid = None if spec is None else spec.get_gridspec()
    if not isinstance(grid, GridSpec) or not ax.get_in_layout() or (
        grid.bottom is not None or grid.hspace is not None
    ):
        # Axes with a position of its own
        x0, y0, width, height = ax.get_position().bounds
        if missing > 0.5 * height:
            return False
        in_layout = ax.get_in_layout()
        ax.set_position([x0, y0 + missing, width, height - missing])
        ax.set_in_layout(in_layout)
        return True

    rows, params = grid.nrows, fig.subplotpars
    height = (params.top - params.bottom) / (rows + params.hspace * (rows - 1))
    space = params.hspace * height
    bottom = params.bottom
    if spec.rowspan.stop == rows:
        bottom += missing
    else:
        space += missing
    new_height = (params.top - bottom - (rows - 1) * space) / rows
    if new_height < 0.5 * height:
        return False
    fig.subplots_adjust(bottom=bottom, hspace=space / new_height)
    return True


def _make_room(ax: plt.Axes, note: plt.Annotation) -> None:
    """
    Raise the bottom of the axes if the note does not fit under them.

    It is not necessary with a layout engine, and a later call to tight_layout also
    considers the note.
    """
    fig = ax.figure
    points = fig.dpi / 72
    for _ in range(3):  # the space needed can change with the new size
        ax.get_tightbbox()  # updates the position of the label
        box, frame = note.get_window_extent(), ax.get_window_extent()
        limit = fig.bbox.y0
        for other in fig.axes:
            if other is ax or not other.get_visible():
                continue
            # Axes below this one, with their titles, or the space to write one
            tight, below = other.get_tightbbox(), other.get_window_extent()
            if (tight is not None and below.y1 <= frame.y0
                    and tight.x0 < box.x1 and box.x0 < tight.x1):
                title = 6 + 1.3 * other.title.get_fontsize()
                limit = max(limit, tight.y1, below.y1 + title * points)
        margin = 4 * points
        if not ax.get_xlabel():
            # The user can still write it, and it would push the note down
            margin += 1.4 * ax.xaxis.label.get_fontsize() * points
        missing = limit + margin - box.y0
        if missing < 0.5:
            return
        if not _raise_bottom(ax, missing / fig.bbox.height):
            note.remove()
            _notify(
                "note_size",
                "The axes are too small for the note about the dashed lines and "
                "hollow markers. Use a larger figure or a layout engine, for example "
                "plt.subplots(layout='constrained').",
            )
            return


def _area_messages(areas: List[Dict[str, Any]], opt: Dict[str, Any]) -> List[str]:
    """Return the messages about the gaps and the calculated limits of the areas."""
    messages = []
    joined = sum(len(area["joined"]) for area in areas)
    flat = sum(len(area["flat"]) for area in areas)
    if joined:
        how = "a paler fill and dashed edges"
        if flat == joined:
            how = "a dashed line, since their minimum and maximum are the same"
        elif flat:
            how += f" ({flat} with only a dashed line, since they have no thickness)"
        messages.append(
            _defer(
                "area_gaps",
                f"{joined} gaps in the areas joined with {how}, "
                "because no sample of the area has a value for the "
                "elements in between. "
                f"They are not data. {_off('bridge_gaps')}",
            )
        )
    cut = sum(len(area["cut"]) for area in areas)
    if cut:
        messages.append(
            _defer(
                "area_limits",
                f"{cut} gaps in the areas left open, because they have more than "
                f"{opt['max_gap']} consecutive elements of the axis "
                "without a value. To "
                "join all the gaps: opt={'max_gap': None}.",
            )
        )
    names = [name for name in _OXIDE_FACTORS
             if any(name in area["calculated"] for area in areas)]
    if names:
        messages.append(
            _defer(
                "area_estimates",
                "Limits of the areas that are values calculated from oxides, "
                f"with hollow markers: {', '.join(names)}.",
            )
        )
    inside = [name for name in _OXIDE_FACTORS if name not in names
              and any(name in area["inside"] for area in areas)]
    if inside:
        messages.append(
            _defer(
                "area_inside",
                f"No markers in the areas for {', '.join(inside)}, because the "
                "calculated values are not limits of the areas.",
            )
        )
    return messages


def _draw_patterns(values: pd.DataFrame, calculated: pd.DataFrame,
                   groups: Optional[pd.Series], fmt: Dict[str, Any],
                   opt: Dict[str, Any], messages: List[str], ax: plt.Axes) -> None:
    """
    Draw every sample, print what was done and write the note.

    Args:
        values: Values to plot, with a column for each element, in order.
        calculated: True where the value was calculated from an oxide.
        groups: Group of each sample, or None.
        fmt: Complete formats of spiderplot.
        opt: Complete options, from _spider_options.
        messages: Messages about the previous steps, to print with the others.
        ax: Axes to draw on.
    """
    values = values.rename(columns=str)
    calculated = calculated.rename(columns=str)
    elements = list(values.columns)
    messages = list(messages)

    empty = [name for name in elements if values[name].isna().all()]
    shown = elements
    if empty and opt["drop_empty"]:
        shown = [name for name in elements if name not in empty]
        # Those of previous plots on the same axes stay there
        present = getattr(ax.xaxis.get_units(), "_mapping", {})
        left_out = [name for name in empty if name not in present]
        if left_out:
            messages.append(
                _defer(
                    "empty_elements",
                    "Elements without any valid value, left out of the axis: "
                    f"{', '.join(left_out)}. The line joins their neighbors "
                    f"directly. {_off('drop_empty')}",
                    columns=left_out,
                )
            )
        if len(left_out) < len(empty):
            messages.append(
                _defer(
                    "previous_elements",
                    "Elements without any valid value in this call, but on the "
                    "axis because of previous plots: "
                    f"{', '.join(n for n in empty if n in present)}.",
                )
            )
    elif empty:
        messages.append(
            _defer(
                "empty_kept",
                f"Elements without any valid value, kept on the axis: "
                f"{', '.join(empty)}.",
                columns=empty,
            )
        )

    keep = values[shown].notna().any(axis=1)
    if not keep.all():
        messages.append(
            _defer(
                "no_valid_elements",
                f"{(~keep).sum()} samples out of {len(values)} have no valid "
                "value in these elements, so there is nothing to plot.",
                mask=~keep,
                reason=True,
            )
        )
    if opt["dropna"] and shown:
        incomplete = keep & values[shown].isna().any(axis=1)
        if incomplete.any():
            keep &= ~incomplete
            messages.append(
                _defer(
                    "incomplete_pattern",
                    f"{incomplete.sum()} samples out of {len(values)} removed "
                    "because they lack at least one element of the axis. "
                    f"{_off('dropna')}",
                    mask=incomplete,
                    reason=True,
                )
            )
    _samples(keep, values=(values, shown))
    colors = {}
    ungrouped_count = 0
    if groups is not None:
        ungrouped_mask = keep & _is_ungrouped(groups)
        ungrouped_count = (keep & _is_ungrouped(groups)).sum()
        groups, colors = _split_groups(groups)

    # By position: the index can have repeated labels
    keep = np.flatnonzero(keep.to_numpy())
    modes = _group_modes(fmt, None if groups is None else colors)
    markers = _MARKERS if fmt["markers"] is None else fmt["markers"]
    size = 6 if fmt["markersize"] is None else fmt["markersize"]
    # In 'both', thin lines with small dots, only to see the values without neighbors.
    # They let the area be seen, and the area is in the legend
    thin_markers = ["."] if fmt["markers"] is None else fmt["markers"]
    thin = {"linewidth": 0.5, "alpha": 0.55, "label": "_nolegend_",
            "markersize": 4 if fmt["markersize"] is None else fmt["markersize"]}
    styles = {}
    by_group = {}
    if groups is not None:
        for i in keep:
            by_group.setdefault(groups.iloc[i], []).append(i)
        for k, (name, automatic) in enumerate(colors.items()):
            colors[name], color = _color_pair(fmt, name, automatic, modes[name])
            for i in by_group.get(name, []):
                if modes[name] == "both":
                    styles[i] = {"marker": thin_markers[k % len(thin_markers)],
                                 "color": color, "linestyle": "-", **thin}
                    styles[i]["alpha"] *= to_rgba(color)[3]
                    continue
                styles[i] = {"marker": markers[k % len(markers)], "color": color,
                             "linestyle": "-", "ms": size}
                if "both" in modes.values():
                    styles[i]["zorder"] = 2.06  # over the thin lines
        # The thin lines of the groups with fewer samples go on top of the others
        by_size = sorted((by_group[name] for name in colors
                          if name in by_group and modes[name] == "both"),
                         key=len, reverse=True)
        for rank, members in enumerate(by_size):
            for i in members:
                styles[i]["zorder"] = 2 + 0.05 * rank / len(by_size)
    elif modes[None] != "samples":
        user = fmt["fmt_plt"] or {}
        if len(keep):
            by_group[None] = list(keep)
            colors[None] = user.get("color")
            if colors[None] is None:
                colors[None] = _next_color(ax)
            # The opacity of fmt_plt is only for the lines
            colors[None] = to_rgba(colors[None])[:3]
        styles = {i: {"marker": thin_markers[0], "color": _darker(colors[None], 0.75),
                      "linestyle": "-", **thin, **user, "label": "_nolegend_"}
                  for i in keep}
    elif fmt["fmt_plt"] is not None:
        styles = {i: {"label": fmt["label"], **fmt["fmt_plt"]} for i in keep}
    else:
        cmap = plt.colormaps["tab10" if len(values) <= 10 else "viridis"]
        by_sample = cmap(np.linspace(0, 1, len(values)))
        styles = {i: {"marker": markers[i % len(markers)], "color": by_sample[i],
                      "linestyle": "-", "ms": size} for i in keep}
    # Groups with an area, in the order of the legend
    with_area = [name for name in colors
                 if name in by_group and modes[name] != "samples"]
    lines_of = {i: name for name, members in by_group.items() for i in members}
    for i, style in styles.items():
        # A marker can also be an array of vertices
        dot = isinstance(style.get("marker"), str) and style["marker"] == "."
        if dot and modes.get(lines_of.get(i)) == "both":
            style.setdefault("markeredgewidth", 0)

    added = []
    symbol_axes = []  # axes that receive areas, dashed lines or hollow markers now
    areas = []
    drawn = []
    if styles:
        on_axis, state, added = _set_elements(ax, elements, shown)
        records = state["records"]
        # First the areas: the samples of 'both' depend on them
        new_area_gaps = new_area_cuts = 0
        for area in state["areas"] if added else []:
            joined, cut = area["joined"], area["cut"]
            _update_area(area, on_axis)
            if area["joined"] - joined:
                new_area_gaps += len(area["joined"] - joined)
                symbol_axes.append(area["ax"])
            new_area_cuts += len(area["cut"] - cut)
        new_gaps = []
        new_cuts = []
        for record in records:
            joined, cut = record["joined"], record["cut"]
            _update_sample(record, on_axis)
            if record["joined"] - joined:
                new_gaps.append(len(record["joined"] - joined))
                symbol_axes.append(record["line"].axes)
            if record["cut"] - cut:
                new_cuts.append(len(record["cut"] - cut))
        if added:
            text = (f"{', '.join(added)} added to the axis. The samples drawn before, "
                    "here or in axes that share the x-axis, have no value for them, "
                    "and were redrawn.")
            if new_gaps:
                text += (f" {sum(new_gaps)} new gaps joined with dashed (or dotted) "
                         f"lines, in {len(new_gaps)} of those samples.")
            if new_cuts:
                text += (f" {sum(new_cuts)} gaps are now left open, in {len(new_cuts)} "
                         "of those samples, because they are longer than the 'max_gap' "
                         "of their call.")
            if new_area_gaps:
                text += (f" {new_area_gaps} new gaps in the areas drawn before, joined "
                         "with dashed lines.")
            if new_area_cuts:
                text += (f" {new_area_cuts} gaps in the areas drawn before are now "
                         "left open, because they are longer than the 'max_gap' of "
                         "their call.")
            messages.append(_defer("area_adjustment", text))
        area_of = {}
        if with_area:
            order = _area_order(values, [by_group[name] for name in with_area])
            for name, zorder in zip(with_area, order):
                members = by_group[name]
                label = name
                if groups is None:
                    label = (fmt["fmt_plt"] or {}).get("label", fmt["label"])
                area_of[name] = _draw_area(
                    ax, on_axis, values.iloc[members], calculated.iloc[members],
                    colors[name], label, zorder, opt, mark=modes[name] == "area",
                    grouped=groups is not None)
            areas = list(area_of.values())
            state["areas"].extend(areas)
            symbol_axes.append(ax)
            messages.extend(_area_messages(areas, opt))
        for i, style in styles.items():
            name = lines_of.get(i)
            if modes.get(name) == "area":
                continue
            record = _draw_sample(ax, on_axis, values.iloc[i], calculated.iloc[i],
                                  opt, style, area_of.get(name))
            if groups is not None and modes[name] == "samples" and i == by_group[name][0]:
                _set_group_label(record["line"], name)
            drawn.append(record)
        records.extend(drawn)
        # Show the complete axis, also if the elements at its ends have no value
        ends = [(0, 1), (len(on_axis) - 1, 1)]
        ax.update_datalim(ends, updatey=False)
        ax.autoscale_view()
        joined = [len(record["joined"]) for record in drawn if record["joined"]]
        if joined:
            messages.append(
                _defer(
                    "bridged_gaps",
                    f"{sum(joined)} gaps joined with dashed (or dotted) lines, in "
                    f"{len(joined)} samples. The lines are not data. "
                    f"{_off('bridge_gaps')}",
                )
            )
        cut = [len(record["cut"]) for record in drawn if record["cut"]]
        if cut:
            messages.append(
                _defer(
                    "gap_too_large",
                    f"{sum(cut)} gaps left open, in {len(cut)} "
                    "samples, because they have "
                    f"more than {opt['max_gap']} consecutive "
                    "elements of the axis without a "
                    "value. To join all the gaps: opt={'max_gap': None}.",
                )
            )
        if any(record["calculated"] or record["joined"] for record in drawn):
            symbol_axes.append(ax)
    else:
        messages.append(_defer("no_samples", "Warning: no sample was plotted."))

    if groups is not None and styles:
        entries = ax.get_legend_handles_labels()
        if isinstance(fmt["mode"], dict):
            # In the order of the groups. Otherwise the lines go before the areas
            order = {str(_group_label(name)): k for k, name in enumerate(colors)}
            pairs = sorted(zip(*entries),
                           key=lambda pair: order.get(pair[1], -1))
            entries = [list(column) for column in zip(*pairs)]
        _group_legend(ax, *entries, bbox_to_anchor=(1.02, 1.05), loc="upper left")
    ax.set_yscale("log")
    ax.set_title(fmt["title"])
    _update_notes(ax, fmt["note"], shared=bool(added))

    adjusted = bool(messages)
    hollow = ""
    if any(record["calculated"] for record in drawn):
        hollow = " (hollow markers)"
        if any(modes[name] == "area" for name in with_area):
            # Those of the areas have their own message
            hollow = " (hollow markers in the lines of the samples)"
    originals = messages.copy()
    messages = [message.replace(_HOLLOW, hollow) for message in messages]
    # After the notes, to say only what was really written
    noted = [any(text.get_gid() == _NOTE_GID for text in target.texts)
             for target in dict.fromkeys(symbol_axes) if target is not None]
    if noted:
        remove = "To remove it: fmt={'note': False}."
        if all(noted):
            messages.append(
                _defer(
                    "note_shown",
                    f"The note under the axes explains these symbols. {remove}",
                )
            )
        elif any(noted):
            messages.append(
                _defer(
                    "note_partial",
                    "Some of the axes with these symbols have no note about "
                    "them, because of fmt={'note': False}.",
                )
            )
        else:
            messages.append(
                _defer(
                    "note_hidden",
                    "These axes have no note about the symbols, because of "
                    "fmt={'note': False}.",
                )
            )

    if opt["report"] or _collecting():
        action = "plotted"
        if "area" in modes.values():
            action = "used for the areas"
            if len(set(modes.values())) > 1:
                action = "plotted or used for the areas"
        _notify(
            "spider_summary",
            f"Spider diagram: {len(styles)} of {len(values)} samples {action}.",
            count=len(styles),
            total=len(values),
            level="info",
            emit=opt["report"],
        )
        if ungrouped_count:
            _notify(
                "group_missing",
                f"- {_ungrouped_message(ungrouped_count, len(values), fmt['groupby'])}",
                mask=ungrouped_mask,
                column=fmt["groupby"],
                emit=opt["report"],
            )
        if isinstance(fmt["mode"], dict):
            drawn_as = [f"{name} '{mode}'" for name, mode in modes.items()
                        if name in by_group]
            if drawn_as:
                _notify(
                    "group_modes",
                    f"- Mode of each group: {', '.join(drawn_as)}.",
                    emit=opt["report"],
                )
        for key in ("mode", "colors"):
            named = fmt[key] if isinstance(fmt[key], dict) else {}
            nothing = [str(name) for name in named if name not in by_group]
            if nothing:
                _notify(
                    "unused_groups",
                    f"- Groups of '{key}' without samples to plot, so not drawn: "
                    f"{', '.join(nothing)}.",
                    groups=nothing,
                    emit=opt["report"],
                )
        # An area has no lines, and the samples have no area
        other = {"samples": "area", "area": "line"}
        unused = [f"'{other[modes[name]]}' of {name}"
                  for name, chosen in (fmt["colors"] or {}).items()
                  if name in by_group and isinstance(chosen, dict)
                  and other.get(modes[name]) in chosen]
        if unused:
            _notify(
                "unused_colors",
                "- Colors without effect, because of the mode of the group: "
                f"{', '.join(unused)}.",
                colors=unused,
                emit=opt["report"],
            )
        if areas:
            sizes = ", ".join(f"{area['label'] if groups is None else name} "
                              f"{len(by_group[name])}"
                              for name, area in zip(with_area, areas)
                              if area["label"] is not None)
            _notify(
                "areas",
                f"- {len(areas)} areas, from the minimum to the maximum of each "
                f"element{f' (samples: {sizes})' if sizes else ''}. They are not "
                "statistical intervals: one anomalous sample makes its area wider.",
                count=len(areas),
                emit=opt["report"],
            )
        originals.extend(messages[len(originals):])
        for original, message in zip(originals, messages):
            _notify(
                "spider_adjustment",
                f"- {message}",
                deferred=original,
                emit=opt["report"],
            )
        if not opt["as_reported"]:
            _notify(
                "adjustments" if adjusted else "no_adjustments",
                "- To plot the data without any adjustment: opt={'as_reported': True}."
                if adjusted
                else "- The data needed no adjustments.",
                emit=opt["report"],
            )


def _group_modes(fmt: Dict[str, Any], names: Optional[Iterable[Any]]
                 ) -> Dict[Any, str]:
    """Return the mode of each group, in order, or {None: mode} without groups."""
    mode = fmt["mode"]
    if names is None:
        return {None: mode}
    if isinstance(mode, dict):
        return {name: mode.get(name, "samples") for name in names}
    return {name: mode for name in names}


def _check_groups(data: Union[pd.DataFrame, np.ndarray], fmt: Dict[str, Any],
                  key: str) -> None:
    """
    Check that the dictionary fmt[key] has only groups of fmt['groupby'].

    Raises:
        ValueError: If there are no groups, or if one of them is not in the data.
    """
    groupby = fmt["groupby"]
    if not isinstance(data, pd.DataFrame):
        raise ValueError(f"fmt['{key}'] with a dictionary needs a DataFrame, because "
                         "an array has no groups")
    if not pd.api.types.is_hashable(groupby) or groupby is None or (
        groupby not in data.columns
    ):
        raise ValueError(f"fmt['{key}'] with a dictionary needs fmt['groupby'] with "
                         f"the name of a column of the data, not {groupby!r}")
    if fmt["fmt_plt"] is not None:
        raise ValueError(f"fmt['{key}'] with a dictionary cannot be used with "
                         "fmt['fmt_plt'], which replaces the groups")
    _check_unique(data, [groupby])
    names = list(_group_colors(data[groupby]))
    # With a set, because pd.NA cannot be compared with the items of a list
    unknown = [name for name in fmt[key] if name not in set(names)]
    if unknown:
        raise ValueError(f"Groups of fmt['{key}'] that are not in {groupby!r}: "
                         f"{', '.join(map(repr, unknown))}. The groups are "
                         f"{', '.join(map(repr, names))}")


def _check_mode(data: Union[pd.DataFrame, np.ndarray], fmt: Dict[str, Any]) -> None:
    """
    Check fmt['mode'], a mode or a dictionary with the modes of some groups.

    Raises:
        ValueError: If a mode is not valid, or as in _check_groups.
    """
    mode = fmt["mode"]
    for value in mode.values() if isinstance(mode, dict) else [mode]:
        if not isinstance(value, str) or value not in _MODES:
            raise ValueError("fmt['mode'] must be one of "
                             f"{', '.join(map(repr, _MODES))}, or a dictionary with "
                             f"one of them for each group, not {value!r}")
    if isinstance(mode, dict):
        _check_groups(data, fmt, "mode")


def _check_colors(data: Union[pd.DataFrame, np.ndarray], fmt: Dict[str, Any]) -> None:
    """
    Check fmt['colors'], None or a dictionary with the colors of some groups.

    Raises:
        ValueError: If a color or a key is not valid, or as in _check_groups.
    """
    if fmt["colors"] is None:
        return
    if not isinstance(fmt["colors"], dict):
        raise ValueError("fmt['colors'] must be a dictionary with the colors of some "
                         f"groups, not {fmt['colors']!r}")
    _check_groups(data, fmt, "colors")
    for name, chosen in fmt["colors"].items():
        if isinstance(chosen, dict):
            # With a set, as in _check_groups
            wrong = [key for key in chosen if key not in {"area", "line"}]
            if wrong:
                raise ValueError(f"The colors of {name!r} in fmt['colors'] can have "
                                 "the keys 'area' and 'line', not "
                                 f"{', '.join(map(repr, wrong))}")
        for color in chosen.values() if isinstance(chosen, dict) else [chosen]:
            try:
                to_rgba(color)
            except (TypeError, ValueError):
                raise ValueError(f"The color of {name!r} in fmt['colors'] is not a "
                                 f"color of Matplotlib: {color!r}") from None


def _color_pair(fmt: Dict[str, Any], name: Any, automatic: Any, mode: str
                ) -> Tuple[Any, Any]:
    """
    Return the colors of the area and of the lines of a group.

    A single color is that of the area, and of the lines in the mode 'samples'. In
    'both' the lines have a darker tone, unless 'line' has their color.
    """
    chosen = (fmt["colors"] or {}).get(name, automatic)
    line = None
    if isinstance(chosen, dict):
        line = chosen.get("line")
        area = chosen.get("area", automatic)
        base = automatic
    else:
        area = base = chosen
    if line is None:
        line = _darker(base, 0.75) if mode == "both" else base
    return area, line


def _spider_formats(data: Union[pd.DataFrame, np.ndarray],
                    fmt: Optional[Dict[str, Any]]
                    ) -> Tuple[Dict[str, Any], Optional[pd.Series]]:
    """
    Return the complete formats, and the group of each sample or None.

    Raises:
        ValueError: If 'mode' or 'colors' is not valid, as in _check_mode and
            _check_colors.
    """
    fmt_default = {
        "mode": "samples",
        "title": "",
        "groupby": None,
        "colors": None,
        # None: the default markers of each mode
        "markers": None,
        "markersize": None,
        "fmt_plt": None,
        "label": None,
        "note": True,
        "show": True,
    }
    fmt = _options("fmt", fmt_default, fmt)
    _check_mode(data, fmt)
    _check_colors(data, fmt)
    if fmt["fmt_plt"] is not None:
        # For example, 'ls' is the same as 'linestyle'
        fmt["fmt_plt"] = cbook.normalize_kwargs(fmt["fmt_plt"], Line2D)
    groupby = fmt["groupby"]
    if groupby is None or fmt["fmt_plt"] is not None or (
        not isinstance(data, pd.DataFrame)
    ):
        return fmt, None
    if groupby not in data.columns:
        _notify(
            "group_column_missing",
            f"No column with the name {groupby}. The samples are plotted without "
            "groups.",
            column=groupby,
        )
        return fmt, None
    _check_unique(data, [groupby])
    return fmt, data[groupby]


@_track
def spiderplot(data: Union[pd.DataFrame, np.ndarray],
               elements: Optional[List[str]] = None,
               fmt: Optional[Dict[str, Any]] = None,
               opt: Optional[Dict[str, Any]] = None,
               ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot multi-element patterns on a logarithmic y-axis, without normalizing them.

    By default, some adjustments make the patterns easier to read. The function prints
    each one that it applies, and each one has an option to turn it off. Use
    opt={'as_reported': True} to plot the data without any of them.

    Args:
        data: DataFrame with one row for each sample and the elements in the columns,
            ready to be plotted, or a numpy array (samples x elements). It is not
            modified. The values must be numbers and the names of the columns cannot
            have spaces: prepare the table with preproc() before, which also replaces
            '<x' with x/2. Negative and infinite values are always taken as missing,
            with a warning.
        elements: Names of the elements to plot, in order. Required. In a DataFrame,
            those that are not columns are left out. It is not modified.
        fmt: Overrides for these formats. It is not modified.
            'mode': what to draw ('samples').
                'samples': a line with markers for each sample.
                'area': the area from the minimum to the maximum value of each
                    element, without the samples. There is one area for each group of
                    'groupby', or one for all the samples. It is not a statistical
                    interval: one anomalous sample makes it wider.
                'both': the area, with a thin line of a darker tone for each sample.
                A dictionary gives a mode to some groups of 'groupby', for example
                {'Quizapu': 'area'}. The others use 'samples'.
                Where no sample of the area has a value, 'bridge_gaps' and 'max_gap'
                decide if the area continues, paler and with dashed edges, or is left
                open. An element between two open gaps is a vertical bar.
            'title': title of the axes ('').
            'groupby': column of the DataFrame used to color the samples and to
                separate the areas (None). The samples without a group are in 'Others',
                in gray, which 'mode' and 'colors' can also name.
            'colors': dictionary with the colors of some groups of 'groupby' (None).
                The others keep the automatic color. For example, {'Quizapu': 'gray',
                'Mondaca': {'area': 'gold', 'line': 'darkorange'}}. With one color, the
                samples have exactly that color, the fill of the area is light, and its
                edges and the lines of 'both' have a darker tone. With a dictionary,
                'area' is for the area with its edges and 'line' for the lines of the
                samples. If one is missing, it is automatic.
            'markers', 'markersize': list of markers, and their size. By default, 15
                markers of size 6; in 'both', only small dots.
            'fmt_plt': arguments of ax.plot for all the samples, instead of the
                default colors and of 'groupby' (None). The area takes its color. In
                'area' the other arguments, except the label, have no effect.
            'label': label of the samples drawn with 'fmt_plt', or of the area if
                there are no groups (None).
            'note': write a note under the axes that explains the areas, the dashed
                lines and the hollow markers, if there are any (True). False also
                removes the note of a previous call on the same axes.
            'show': call plt.show() (True).
        opt: Overrides for these options. It is not modified.
            'drop_nonpositive': take zeros as missing, since a logarithmic axis cannot
                show them (True). Negative values are missing in any case.
            'drop_empty': leave out of the axis the elements without any valid value
                (True). The elements at both sides of it become contiguous.
            'bridge_gaps': join with a dashed line the values at both sides of one or
                more missing elements (True). It is dotted if the line in 'fmt_plt' is
                not solid, and is not drawn if 'fmt_plt' has no line.
            'max_gap': maximum number of consecutive missing elements that
                'bridge_gaps' joins: None for all the gaps, or an integer (None).
                Longer gaps are left open; 0 leaves all of them open. Only the
                elements on the axis count, not those that 'drop_empty' leaves out.
                Each sample keeps the value of its call, also if a later call on the
                same axes adds elements that make its gaps longer. It has no effect
                if 'bridge_gaps' is False.
            'calc_from_oxides': estimate K, Ti and P, in ppm, from K2O, TiO2 and P2O5,
                in wt%, only where there is no valid measured value (False). A negative
                value is not valid, nor a zero if 'drop_nonpositive' is on. The markers
                of the estimates are hollow. They can be unrealistic. In this function,
                use it only if the elements are in ppm: normalized values and
                estimates in ppm cannot be in the same diagram. In the mode 'area',
                hollow markers show the limits of the area that are estimates.
            'dropna': plot only the samples with a value for every element that this
                call leaves on the axis (False).
            'as_reported': turn off all the options above, even if they are given
                (False). Missing, negative and infinite values leave a gap, and the
                line of a zero goes down to the edge of the plot. It does not undo
                previous changes of the data, such as those of preproc().
            'report': print what was done (True). Negative and infinite values
                are always reported.
        ax: Axes to draw on. A new figure is created if None. Several calls can share
            it: the elements are merged in order, and the samples drawn before are
            updated. Draw bands or texts of your own after the last call.

    Returns:
        The Axes containing the plot.

    Raises:
        TypeError: If data is neither a DataFrame nor a numpy array.
        ValueError: If elements is missing, if none of them is in the DataFrame, if a
            column used is repeated, if a value is not a number (such as '<3'), if the
            array does not match elements, or if 'mode', 'colors' or 'max_gap' is not
            valid. A dictionary in 'mode' or 'colors' is not valid without 'groupby',
            with an array, with 'fmt_plt', or with a group that is not in the column.
    """
    if elements is None:
        raise ValueError("elements list must be provided")
    opt, messages = _spider_options(opt)
    table = _as_table(data, list(elements))
    fmt, groups = _spider_formats(data, fmt)
    values, calculated, done = _concentrations(
        table, elements, opt, positions=not isinstance(data, pd.DataFrame))
    if values.shape[1] == 0:
        text = ("None of the elements is in the data: "
                f"{', '.join(map(str, elements))}. {_spaced_names(table, elements)}")
        raise ValueError(text.strip())
    if calculated.any(axis=None):
        done.append(
            _defer(
                "estimate_units",
                "The estimates are in ppm: do not mix them with normalized values.",
            )
        )

    if ax is None:
        ax = _new_axes(legend=groups is not None)
    _draw_patterns(values, calculated, groups, fmt, opt, messages + done, ax)

    if fmt["show"]:
        plt.show()
    return ax


@_track
def spider_norm(data: Union[pd.DataFrame, np.ndarray], elements: List[str] = None, values: Dict[str, float] = None) -> Union[pd.DataFrame, np.ndarray, None]:
    """
    spider_norm(data, elements=None, values=None):

    This function returns a new DataFrame or numpy array with the elements in 'data' normalized
    by the values found in 'values'.

    Negative and infinite values are taken as missing (NaN), with a warning.

    The elements must be numbers. A ValueError identifies the first value that is not,
    such as '<3': prepare the DataFrame with preproc() before.
    """
    if elements is None or values is None:
        return None

    if isinstance(data, pd.DataFrame):
        found_values = []
        present_elements = []
        for element in elements:
            if (element in values) and (element in data.columns):
                found_values.append(values[element])
                present_elements.append(element)

        if len(present_elements) > 0:
            df = _discard_impossible(_numeric(data, present_elements))
            df = df / np.array(found_values)
            return df
        else:
            _notify(
                "no_normalization",
                "No normalization values for the elements selected, "
                "or the elements are not in the data.",
            )
            return None
    elif isinstance(data, np.ndarray):
        arr = np.atleast_2d(data)
        if arr.shape[1] != len(elements):
            raise ValueError("Array columns do not match elements length")
        table = pd.DataFrame(arr, columns=list(elements))
        arr = _discard_impossible(_numeric(table, table.columns),
                                  positions=True).to_numpy()
            
        found_values = []
        for element in elements:
            if element in values:
                found_values.append(values[element])
            else:
                found_values.append(np.nan) # Handle missing normalizations safely
        
        return arr / np.array(found_values)
    return None


@_track
def spider(data: Union[pd.DataFrame, np.ndarray],
           elements: Optional[List[str]] = None,
           norm: str = "chondrite",
           fmt: Optional[Dict[str, Any]] = None,
           opt: Optional[Dict[str, Any]] = None,
           ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Normalize the data and plot the spider diagram.

    Negative values are taken as missing. By default, zeros too, the elements without
    data are left out, and a dashed line joins the values at both sides of a gap. The
    function prints what it does. Use opt={'as_reported': True} to plot the data
    without any adjustment except the normalization.

    Args:
        data: DataFrame with one row for each sample and the elements (ppm) in the
            columns, or a numpy array (samples x elements). It is not modified. As in
            spiderplot, prepare the table with preproc() before.
        elements: Names of the elements to plot, in order. Required. Those without a
            normalization value are left out. It is not modified.
        norm: Reference composition of Sun and McDonough (1989): 'chondrite' (C1
            chondrite), 'mantle' (primitive mantle), 'nmorb' (N-type MORB) or 'oib'
            (average ocean island basalt).
        fmt: Overrides for the formats of spiderplot. It is not modified. For example,
            'mode' draws the samples ('samples', the default), the area from the
            minimum to the maximum of each element ('area'), or both ('both'). It can
            be a dictionary with the mode of some groups. 'colors' has the colors of
            some groups.
        opt: Overrides for the options of spiderplot: 'drop_nonpositive' (True),
            'drop_empty' (True), 'bridge_gaps' (True), 'max_gap' (None),
            'calc_from_oxides' (False), 'dropna' (False), 'as_reported' (False) and
            'report' (True). Negative and infinite values are always reported. With
            'calc_from_oxides', K, Ti and P are estimated in ppm
            before normalizing. It is not modified.
        ax: Axes to draw on, as in spiderplot. A new figure is created if None.

    Returns:
        The Axes containing the plot.

    Raises:
        TypeError: If data is neither a DataFrame nor a numpy array.
        ValueError: If elements is missing, if norm is unknown, if no element can be
            normalized, if a column used is repeated, if a value is not a number (such
            as '<3'), if the array does not match elements, or if 'mode', 'colors' or
            'max_gap' is not valid.
    """
    if elements is None:
        raise ValueError("elements must be provided")
    references = getvalues_SM89(norm)
    if not references:
        raise ValueError(f"Unknown normalization {norm!r}")

    opt, messages = _spider_options(opt)
    unknown = [name for name in elements if name not in references]
    if unknown:
        messages.append(
            _defer(
                "normalization_missing",
                "Without a normalization value, so not plotted: "
                f"{', '.join(map(str, unknown))}.",
                columns=unknown,
            )
        )
    table = _as_table(data, list(elements))
    fmt, groups = _spider_formats(data, fmt)
    known = [name for name in elements if name in references]
    values, calculated, done = _concentrations(
        table, known, opt, positions=not isinstance(data, pd.DataFrame))
    if values.shape[1] == 0:
        text = ("Error normalizing the data: no element has both a column in the data "
                f"and a normalization value. {_spaced_names(table, known)}")
        raise ValueError(text.strip())
    values = spider_norm(values, list(values.columns), references)

    if ax is None:
        ax = _new_axes(legend=groups is not None)
    _draw_patterns(values, calculated, groups, fmt, opt, messages + done, ax)
    names = {"mantle": "Primitive Mantle", "nmorb": "N-MORB", "oib": "OIB"}
    ax.set_ylabel(f"Rock/{names.get(norm, norm)}")

    if fmt["show"]:
        plt.show()
    return ax
