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
from typing import Union, List, Optional, Any, Dict, Sequence, Tuple

from ._common import _TI_PPM, _check_unique, _finite, _group_colors
from ..parameters import getvalues_SM89
from ..utils import _to_float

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
    opt = {**_OPT_DEFAULT, **user}
    max_gap = opt["max_gap"]
    if max_gap is not None and (isinstance(max_gap, bool)
                                or not isinstance(max_gap, Integral) or max_gap < 0):
        raise ValueError("opt['max_gap'] must be None or an integer of 0 or more, not "
                         f"{max_gap!r}")
    messages = []
    unknown = [str(name) for name in user if name not in _OPT_DEFAULT]
    if unknown:
        messages.append(f"Warning: unknown options ignored: {', '.join(unknown)}. The "
                        f"options are {', '.join(_OPT_DEFAULT)}.")
    if not opt["as_reported"]:
        if max_gap is not None and not opt["bridge_gaps"]:
            messages.append("Option ignored because of 'bridge_gaps': False: max_gap.")
        return opt, messages
    messages.append("Data plotted as reported, without the adjustments of this "
                    "function: zeros and negative values are kept, nothing is "
                    "calculated or joined across gaps, and no element is left out for "
                    "being empty. Only infinite values are taken as missing. Changes "
                    "made before are part of the data, for example those of "
                    "preproc(), which replaces '<x' with x/2.")
    ignored = [name for name in _ADJUSTMENTS if user.get(name)]
    if max_gap is not None:
        ignored.append("max_gap")
    if ignored:
        messages.append(f"Options ignored because of 'as_reported': "
                        f"{', '.join(ignored)}.")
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
                    opt: Dict[str, Any]
                    ) -> Tuple[pd.DataFrame, pd.DataFrame, List[str]]:
    """
    Read the elements and apply the adjustments that act on single values.

    Args:
        data: DataFrame from _as_table. It is not modified.
        elements: Elements to plot, in order.
        opt: Complete options, from _spider_options.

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
        messages.append(spaced)

    infinite = np.isinf(raw)
    if infinite.any(axis=None):
        messages.append(f"Infinite values taken as missing: {_counts(infinite)}. No "
                        "option turns this off.")
    values = raw.mask(infinite)

    not_positive = values <= 0
    if not_positive.any(axis=None):
        if opt["drop_nonpositive"]:
            values = values.mask(not_positive)
            messages.append(
                "Zero or negative values taken as missing, because a logarithmic axis "
                f"cannot show them: {_counts(not_positive)}. "
                f"{_off('drop_nonpositive')}")
        else:
            messages.append(
                f"Zero or negative values kept: {_counts(not_positive)}. A logarithmic "
                "axis cannot show them, so their lines go down to the edge of the "
                "plot.")

    calculated = pd.DataFrame(False, index=values.index, columns=values.columns)
    if opt["calc_from_oxides"]:
        values, calculated, done = _calculate_from_oxides(data, elements, sources,
                                                          values)
        messages.extend(done)
        # Values that are in the data, but were not valid
        discarded = calculated[present] & raw.notna()
        if discarded.any(axis=None):
            messages.append("Some of these estimates take the place of a zero, "
                            "negative or infinite value in the data: "
                            f"{_counts(discarded)}.")
        absent = [name for name in absent if name not in values.columns]
    if absent:
        text = f"Not in the data, so not plotted: {', '.join(absent)}."
        available = [name for name in absent if name in sources]
        if available and not opt["calc_from_oxides"]:
            text += (f" {', '.join(available)} could be estimated from "
                     f"{', '.join(sources[name] for name in available)} with "
                     "opt={'calc_from_oxides': True}, but the result can be "
                     "unrealistic.")
        messages.append(text)
    return values, calculated, messages


def _calculate_from_oxides(data: pd.DataFrame, elements: Sequence[str],
                           sources: Dict[str, str], values: pd.DataFrame
                           ) -> Tuple[pd.DataFrame, pd.DataFrame, List[str]]:
    """
    Estimate K, Ti and P (ppm) from K2O, TiO2 and P2O5 (wt%) where they are missing.

    Args:
        data: DataFrame from _as_table. It is not modified.
        elements: Elements to plot, in order.
        sources: Oxide available in data for each of the elements K, Ti and P.
        values: Concentrations of the elements that data has.

    Returns:
        The values with the estimates, the table of _concentrations that is True where
        they are, and the messages.
    """
    table = values.reindex(columns=[name for name in elements
                                    if name in values.columns or name in sources])
    calculated = pd.DataFrame(False, index=table.index, columns=table.columns)
    done = []
    if sources:
        _check_unique(data, list(sources.values()))
        oxides = _finite(_numeric(data, list(sources.values())))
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
        text = (f"Warning: calculated, not measured (hollow markers): {'; '.join(done)}"
                ". The oxides must be in wt% and the elements in ppm. The estimates "
                "can be unrealistic. Valid measured values are not replaced. "
                f"{_off('calc_from_oxides')}")
    else:
        text = ("Nothing was calculated from oxides: there are no missing K, Ti or P "
                "values with K2O, TiO2 or P2O5 columns to estimate them.")
    return table, calculated, [text]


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
                  ) -> Tuple[List[str], List[Dict[str, Any]], List[str]]:
    """
    Add elements to the x-axis, in order, together with those of previous calls.

    The state is kept in the units of the axis: Matplotlib discards them in ax.clear()
    and shares them between axes with the same x-axis.

    Args:
        ax: Axes to draw on.
        elements: Elements requested in this call, in order.
        shown: Those that need a position on the axis.

    Returns:
        The elements on the axis, in order; the records of the samples drawn before
        (see _draw_sample); and the elements that this call inserted among them.
    """
    units = ax.xaxis.get_units()
    present = list(getattr(units, "_mapping", []))
    state = getattr(units, "_spider", None)
    if state is None:
        # The names could come from other plots of the user, so they do not move
        state = {"elements": present, "records": [], "notes": {}}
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
    return on_axis, state["records"], added if state["records"] else []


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
    valid = np.flatnonzero(~np.isnan(values))
    gaps = []
    for i, j in zip(valid[:-1], valid[1:]):
        missing = j - i - 1
        if missing == 0:
            continue
        if record["max_gap"] is None or missing <= record["max_gap"]:
            gaps.append((i, j))
            record["joined"].add((on_axis[i], on_axis[j]))
        else:
            record["cut"].add((on_axis[i], on_axis[j]))
    if not gaps and record["gaps"] is not None:
        # New elements made the gaps longer than max_gap
        if record["gaps"].axes is not None:
            record["gaps"].remove()
        record["gaps"] = None
    if gaps:
        # One line for all the gaps of the sample, with a NaN between them
        names = [on_axis[i] for i, j in gaps for i in (i, j, j)]
        heights = [y for i, j in gaps for y in (values[i], values[j], np.nan)]
        if record["gaps"] is None:
            # The dashes have to differ from the line of the user
            linestyle = (0, (4, 3)) if line.get_linestyle() == "-" else (0, (1, 2))
            record["gaps"], = ax.plot(
                names, heights, linestyle=linestyle, marker="",
                linewidth=0.8 * line.get_linewidth(),
                zorder=line.get_zorder() - 0.1, gid="spider_gaps", **style)
        else:
            record["gaps"].set_data(names, heights)


def _draw_sample(ax: plt.Axes, on_axis: List[str], values: pd.Series,
                 calculated: pd.Series, bridge: bool, max_gap: Optional[int],
                 style: Dict[str, Any]) -> Dict[str, Any]:
    """
    Draw one sample.

    Args:
        ax: Axes to draw on.
        on_axis: Elements on the axis, in order.
        values: Values of the sample, with the elements in the index.
        calculated: True for the elements calculated from an oxide.
        bridge: Whether to join the gaps.
        max_gap: Maximum number of consecutive missing elements to join, or None.
        style: Arguments of ax.plot for the measured values.

    Returns:
        Record of the sample, which lets a later call on the same axes insert more
        elements: 'line' (Line2D of the measured values), 'gaps' and 'points' (those
        of the gaps and of the calculated values, or None), 'values', 'calculated',
        'bridge', 'max_gap', and the gaps that are 'joined' and 'cut' (longer than
        'max_gap'), as sets with the elements at both sides of each one.
    """
    line, = ax.plot(on_axis, values.reindex(on_axis).to_numpy(), **style)
    record = {"line": line, "gaps": None, "points": None,
              "values": values.dropna().to_dict(),
              "calculated": set(calculated.index[calculated]),
              # Without a line between contiguous elements, there is none in the gaps
              "bridge": bridge and line.get_linestyle() not in ("None", "", " "),
              "max_gap": max_gap}
    _update_sample(record, on_axis)
    return record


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


def _write_note(ax: plt.Axes, records: List[Dict[str, Any]]) -> None:
    """
    Explain, under the axes, the lines of the gaps and the calculated markers.

    The note replaces that of previous calls on the same axes. It hangs from the label
    of the x-axis, so it moves with it and with the names of the elements.
    """
    records = [record for record in records if record["line"].axes is ax]
    for text in list(ax.texts):
        if text.get_gid() == _NOTE_GID:
            text.remove()

    gaps = {record["line"].get_linestyle() == "-" for record in records
            if record["gaps"] is not None and record["gaps"].axes is ax}
    calculated = set().union(*(record["calculated"] for record in records))
    sentences = []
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
        targets = list(dict.fromkeys(axes for axes in [*drawn, ax] if axes is not None))
    for target in targets:
        _write_note(target, state["records"] if state["notes"].get(target) else [])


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
            print("The axes are too small for the note about the dashed lines and "
                  "hollow markers. Use a larger figure or a layout engine, for example "
                  "plt.subplots(layout='constrained').")
            return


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
        messages.append("Elements without any valid value, left out of the axis: "
                        f"{', '.join(empty)}. The line joins their neighbors directly. "
                        f"{_off('drop_empty')}")
    elif empty:
        messages.append(f"Elements without any valid value, kept on the axis: "
                        f"{', '.join(empty)}.")

    keep = values[shown].notna().any(axis=1)
    if not keep.all():
        messages.append(f"{(~keep).sum()} samples out of {len(values)} have no valid "
                        "value in these elements, so there is nothing to plot.")
    if opt["dropna"] and shown:
        incomplete = keep & values[shown].isna().any(axis=1)
        if incomplete.any():
            keep &= ~incomplete
            messages.append(f"{incomplete.sum()} samples out of {len(values)} removed "
                            "because they lack at least one element of the axis. "
                            f"{_off('dropna')}")
    if groups is not None:
        ungrouped = keep & groups.isna().to_numpy()
        if ungrouped.any():
            keep &= ~ungrouped
            messages.append(f"{ungrouped.sum()} samples out of {len(values)} have no "
                            f"'{fmt['groupby']}' value and are not plotted.")

    # By position: the index can have repeated labels
    keep = np.flatnonzero(keep.to_numpy())
    markers = fmt["markers"]
    styles = {}
    if groups is not None:
        labeled = set()
        by_group = {}
        for i in keep:
            by_group.setdefault(groups.iloc[i], []).append(i)
        for k, (name, color) in enumerate(_group_colors(groups).items()):
            for i in by_group.get(name, []):
                styles[i] = {"marker": markers[k % len(markers)], "color": color,
                             "linestyle": "-", "ms": fmt["markersize"],
                             "label": None if name in labeled else name}
                labeled.add(name)
    elif fmt["fmt_plt"] is not None:
        styles = {i: {"label": fmt["label"], **fmt["fmt_plt"]} for i in keep}
    else:
        cmap = plt.colormaps["tab10" if len(values) <= 10 else "viridis"]
        colors = cmap(np.linspace(0, 1, len(values)))
        styles = {i: {"marker": markers[i % len(markers)], "color": colors[i],
                      "linestyle": "-", "ms": fmt["markersize"]} for i in keep}

    added = []
    symbol_axes = []  # axes that receive dashed lines or hollow markers now
    if styles:
        on_axis, records, added = _set_elements(ax, elements, shown)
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
            messages.append(text)
        drawn = [_draw_sample(ax, on_axis, values.iloc[i], calculated.iloc[i],
                              opt["bridge_gaps"], opt["max_gap"], style)
                 for i, style in styles.items()]
        records.extend(drawn)
        # Show the complete axis, also if the elements at its ends have no value
        ends = [(0, 1), (len(on_axis) - 1, 1)]
        ax.update_datalim(ends, updatey=False)
        ax.autoscale_view()
        joined = [len(record["joined"]) for record in drawn if record["joined"]]
        if joined:
            messages.append(
                f"{sum(joined)} gaps joined with dashed (or dotted) lines, in "
                f"{len(joined)} samples. The lines are not data. "
                f"{_off('bridge_gaps')}")
        cut = [len(record["cut"]) for record in drawn if record["cut"]]
        if cut:
            messages.append(
                f"{sum(cut)} gaps left open, in {len(cut)} samples, because they have "
                f"more than {opt['max_gap']} consecutive elements of the axis without a "
                "value. To join all the gaps: opt={'max_gap': None}.")
        if any(record["calculated"] or record["joined"] for record in drawn):
            symbol_axes.append(ax)
    else:
        messages.append("Warning: no sample was plotted.")

    if groups is not None and styles:
        ax.legend(bbox_to_anchor=(1.02, 1.05), loc="upper left")
    ax.set_yscale("log")
    ax.set_title(fmt["title"])
    _update_notes(ax, fmt["note"], shared=bool(added))

    # After the notes, to say only what was really written
    noted = [any(text.get_gid() == _NOTE_GID for text in target.texts)
             for target in dict.fromkeys(symbol_axes) if target is not None]
    if noted:
        remove = "To remove it: fmt={'note': False}."
        if all(noted):
            messages.append(f"The note under the axes explains these symbols. {remove}")
        elif any(noted):
            messages.append("Some of the axes with these symbols have no note about "
                            "them, because of fmt={'note': False}.")
        else:
            messages.append("These axes have no note about the symbols, because of "
                            "fmt={'note': False}.")

    if opt["report"]:
        print(f"Spider diagram: {len(styles)} of {len(values)} samples plotted.")
        for message in messages:
            print(f"- {message}")
        if not opt["as_reported"]:
            print("- To plot the data without any adjustment: opt={'as_reported': "
                  "True}." if messages else "- The data needed no adjustments.")


def _spider_formats(data: Union[pd.DataFrame, np.ndarray],
                    fmt: Optional[Dict[str, Any]]
                    ) -> Tuple[Dict[str, Any], Optional[pd.Series]]:
    """Return the complete formats, and the group of each sample or None."""
    fmt_default = {
        "title": "",
        "groupby": None,
        "markers": ["o", "s", "^", "v", "<", ">", "p", "x", "H", "+", "*", "D", "|",
                    "_", "d"],
        "markersize": 6,
        "fmt_plt": None,
        "label": None,
        "note": True,
        "show": True,
    }
    fmt = {**fmt_default, **(fmt or {})}
    if fmt["fmt_plt"] is not None:
        # For example, 'ls' is the same as 'linestyle'
        fmt["fmt_plt"] = cbook.normalize_kwargs(fmt["fmt_plt"], Line2D)
    groupby = fmt["groupby"]
    if groupby is None or fmt["fmt_plt"] is not None or (
        not isinstance(data, pd.DataFrame)
    ):
        return fmt, None
    if groupby not in data.columns:
        print(f"No column with the name {groupby}. The samples are plotted without "
              "groups.")
        return fmt, None
    _check_unique(data, [groupby])
    return fmt, data[groupby]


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
            '<x' with x/2. Infinite values are always taken as missing.
        elements: Names of the elements to plot, in order. Required. In a DataFrame,
            those that are not columns are left out. It is not modified.
        fmt: Overrides for these formats. It is not modified.
            'title': title of the axes ('').
            'groupby': column of the DataFrame used to color the samples (None).
            'markers', 'markersize': list of markers, and their size (6).
            'fmt_plt': arguments of ax.plot for all the samples, instead of the
                default colors and of 'groupby' (None).
            'label': label of the samples drawn with 'fmt_plt' (None).
            'note': write a note under the axes that explains the dashed lines and
                the hollow markers, if there are any (True). False also removes the
                note of a previous call on the same axes.
            'show': call plt.show() (True).
        opt: Overrides for these options. It is not modified.
            'drop_nonpositive': take zero and negative values as missing, since a
                logarithmic axis cannot show them (True).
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
                in wt%, only where there is no valid measured value (False). A zero or
                a negative value is not valid if 'drop_nonpositive' is on. The markers
                of the estimates are hollow. They can be unrealistic. In this function,
                use it only if the elements are in ppm: normalized values and
                estimates in ppm cannot be in the same diagram.
            'dropna': plot only the samples with a value for every element that this
                call leaves on the axis (False).
            'as_reported': turn off all the options above, even if they are given
                (False). Missing and infinite values leave a gap, and the line of a
                zero or a negative value goes down to the edge of the plot. It does not
                undo previous changes of the data, such as those of preproc().
            'report': print what was done (True).
        ax: Axes to draw on. A new figure is created if None. Several calls can share
            it: the elements are merged in order, and the samples drawn before are
            updated. Draw bands or texts of your own after the last call.

    Returns:
        The Axes containing the plot.

    Raises:
        TypeError: If data is neither a DataFrame nor a numpy array.
        ValueError: If elements is missing, if none of them is in the DataFrame, if a
            column used is repeated, if a value is not a number (such as '<3'), or if
            the array does not match elements.
    """
    if elements is None:
        raise ValueError("elements list must be provided")
    opt, messages = _spider_options(opt)
    table = _as_table(data, list(elements))
    values, calculated, done = _concentrations(table, elements, opt)
    if values.shape[1] == 0:
        text = ("None of the elements is in the data: "
                f"{', '.join(map(str, elements))}. {_spaced_names(table, elements)}")
        raise ValueError(text.strip())
    if calculated.any(axis=None):
        done.append("The estimates are in ppm: do not mix them with normalized values.")
    fmt, groups = _spider_formats(data, fmt)

    if ax is None:
        ax = _new_axes(legend=groups is not None)
    _draw_patterns(values, calculated, groups, fmt, opt, messages + done, ax)

    if fmt["show"]:
        plt.show()
    return ax


def spider_norm(data: Union[pd.DataFrame, np.ndarray], elements: List[str] = None, values: Dict[str, float] = None) -> Union[pd.DataFrame, np.ndarray, None]:
    """
    spider_norm(data, elements=None, values=None):

    This function returns a new DataFrame or numpy array with the elements in 'data' normalized
    by the values found in 'values'.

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
            df = _numeric(data, present_elements)
            df = df / np.array(found_values)
            return df
        else:
            print('No normalization values for the elements selected, or the elements are not in the data.')
            return None
    elif isinstance(data, np.ndarray):
        arr = np.atleast_2d(data)
        if arr.shape[1] != len(elements):
            raise ValueError("Array columns do not match elements length")
        table = pd.DataFrame(arr, columns=list(elements))
        arr = _numeric(table, table.columns).to_numpy()
            
        found_values = []
        for element in elements:
            if element in values:
                found_values.append(values[element])
            else:
                found_values.append(np.nan) # Handle missing normalizations safely
        
        return arr / np.array(found_values)
    return None


def spider(data: Union[pd.DataFrame, np.ndarray],
           elements: Optional[List[str]] = None,
           norm: str = "chondrite",
           fmt: Optional[Dict[str, Any]] = None,
           opt: Optional[Dict[str, Any]] = None,
           ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Normalize the data and plot the spider diagram.

    By default, zero and negative values are taken as missing, the elements without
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
        fmt: Overrides for the formats of spiderplot. It is not modified.
        opt: Overrides for the options of spiderplot: 'drop_nonpositive' (True),
            'drop_empty' (True), 'bridge_gaps' (True), 'max_gap' (None),
            'calc_from_oxides' (False), 'dropna' (False), 'as_reported' (False) and
            'report' (True). With 'calc_from_oxides', K, Ti and P are estimated in ppm
            before normalizing. It is not modified.
        ax: Axes to draw on, as in spiderplot. A new figure is created if None.

    Returns:
        The Axes containing the plot.

    Raises:
        TypeError: If data is neither a DataFrame nor a numpy array.
        ValueError: If elements is missing, if norm is unknown, if no element can be
            normalized, if a column used is repeated, if a value is not a number (such
            as '<3'), or if the array does not match elements.
    """
    if elements is None:
        raise ValueError("elements must be provided")
    references = getvalues_SM89(norm)
    if not references:
        raise ValueError(f"Unknown normalization {norm!r}")

    opt, messages = _spider_options(opt)
    unknown = [name for name in elements if name not in references]
    if unknown:
        messages.append("Without a normalization value, so not plotted: "
                        f"{', '.join(map(str, unknown))}.")
    table = _as_table(data, list(elements))
    known = [name for name in elements if name in references]
    values, calculated, done = _concentrations(table, known, opt)
    if values.shape[1] == 0:
        text = ("Error normalizing the data: no element has both a column in the data "
                f"and a normalization value. {_spaced_names(table, known)}")
        raise ValueError(text.strip())
    values = spider_norm(values, list(values.columns), references)
    fmt, groups = _spider_formats(data, fmt)

    if ax is None:
        ax = _new_axes(legend=groups is not None)
    _draw_patterns(values, calculated, groups, fmt, opt, messages + done, ax)
    names = {"mantle": "Primitive Mantle", "nmorb": "N-MORB", "oib": "OIB"}
    ax.set_ylabel(f"Rock/{names.get(norm, norm)}")

    if fmt["show"]:
        plt.show()
    return ax
