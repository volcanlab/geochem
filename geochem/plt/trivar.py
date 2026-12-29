"""Ternary diagrams: the triangle, its lines and samples, and the AFM diagram."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib import cbook
from matplotlib.lines import Line2D
from typing import Union, List, Tuple, Optional, Any, Dict, Sequence

from .._messages import _source_columns, _collecting, _notify, _samples, _track
from ._common import (_arrays_to_frame, _check_same_shape, _check_unique,
                      _group_legend, _missing_message, _options, _read_amounts,
                      _report_ungrouped, _set_group_label, _split_groups)
from ..parameters import getvalues_IB71xy
from ..utils import _check_amounts, _discard_impossible, _to_float

def convert_abc_to_xy(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """
    x, y = convert_abc_to_xy(a, b, c)

    Convert the a, b, c coordinates of a triangle to x, y coordinates
    in the triangle plot.

    The triangle is defined by the vertices a, b, c, which are
    respectively the points (0,0), (0.5, sqrt(3)/2), (1,0); 
    a is the component on the bottom-left side, b is the component on 
    the top-middle side, and c is the component on the bottom-right side.

    a, b and c must be 1D numpy arrays
    """
    s = 2*(a+b+c)
    x = (b+(2*c))/s
    y = b*np.sqrt(3)/s
    return x, y

def triangle(fmt: Optional[Dict[str, Any]] = None, ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw an empty triangle with names at the vertices.

    Args:
        fmt: Overrides for these keys. It is not modified.
            'title': title of the diagram (None).
            'verts': names of the left, top and right vertices (('X', 'Y', 'Z')).
                Use None to draw the triangle without names.
            'vertsize': font size of the names of the vertices (12).
            'fmt_plt': properties of the sides. They replace the defaults
                ({'linestyle': 'solid', 'color': 'black'}).
            'show': call plt.show() at the end (False).
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the triangle.

    Raises:
        ValueError: If 'verts' does not have three names.
    """
    fmt_default = {"title": None, "verts": ("X", "Y", "Z"), "vertsize": 12,
                   "fmt_plt": {"linestyle": "solid", "color": "black"}, "show": False}
    fmt = _options("fmt", fmt_default, fmt)
    verts = fmt["verts"]
    if verts is not None and len(verts) != 3:
        raise ValueError("fmt['verts'] must have three names, [left, top, right], or "
                         "be None")

    if ax is None:
        fig = plt.figure()
        ax  = fig.add_subplot(111)

    ax.set_frame_on(False)

    ax.plot((0, 1), (0, 0), **fmt['fmt_plt'])
    ax.plot((1, 0.5), (0, 0.86603), **fmt['fmt_plt'])
    ax.plot((0.5, 0), (0.86603, 0), **fmt['fmt_plt'])

    # Add names in the corners
    if verts is not None:
        h1 = fmt['vertsize']/500 * len(verts[0])
        h2 = (fmt['vertsize']/500 * len(verts[1]))/2
        ax.text(-0.025-h1 , -0.02, verts[0], fontsize=fmt['vertsize'])
        ax.text(0.5-h2   ,  0.89, verts[1], fontsize=fmt['vertsize'])
        ax.text(1.02     , -0.02, verts[2], fontsize=fmt['vertsize'])

    ax.set_xticks([])
    ax.set_yticks([])

    ax.set_aspect("equal")
    
    ax.set_xlim(-0.1, 1.1)
    ax.set_ylim(-0.1, 1.)

    if fmt['title'] is not None:
        ax.set_title(fmt['title'])

    if fmt['show']:
        plt.show()
    return ax

def _align_names(ax: plt.Axes) -> None:
    """
    Align the names of the vertices, just after calling triangle.

    triangle estimates their width from the number of letters. Aligning them is exact,
    also for long names and for mathtext.
    """
    left, top, _ = ax.texts[-3:]
    left.set(x=-0.025, ha="right")
    top.set(x=0.5, ha="center")


def _clean_parts(names: Sequence[str], parts: Sequence[np.ndarray]) -> List[np.ndarray]:
    """
    Take as missing the negative and infinite values of three components, with a warning.

    Args:
        names: Names of the components for the warning.
        parts: Floats: single numbers, or arrays of any dimensions, all with the same.
    """
    shape = np.broadcast_shapes(*[part.shape for part in parts])
    table = pd.DataFrame({name: np.broadcast_to(part, shape).ravel()
                          for name, part in zip(names, parts)})
    clean = _discard_impossible(table, positions=True)
    if clean is table:
        return list(parts)
    return [clean[name].to_numpy().reshape(shape) for name in names]


def tridata(x: np.ndarray = None, y: np.ndarray = None, z: np.ndarray = None, fmt: Optional[Dict[str, Any]] = None, ax: Optional[plt.Axes] = None) -> Optional[plt.Axes]:
    """
    Plot three-component data, as symbols or as a line, on a triangle.

    Only the proportions matter, so the data can have any sum. The samples are not
    filtered as in ternary: a missing value (NaN) leaves a gap. Negative and infinite
    values are taken as missing, with a warning.

    Args:
        x, y, z: Left, top and right components: arrays of the same length. Any of them
            can be a single number, which is the same for all the samples. They are not
            modified.
        fmt: Overrides for these keys. It is not modified.
            'fmt_plt': properties of the symbols or the line. They replace the defaults
                ({'marker': 'o', 'linestyle': '', 'ms': 6}).
            'fmt_str': format string of Matplotlib, such as 'r^', used instead of
                'fmt_plt' (None).
            'label': name in the legend (None).
            'show': call plt.show() at the end (True).
        ax: Axes with the triangle. If None, a new figure is created, without triangle.

    Returns:
        The Axes containing the data. If x, y or z is None, nothing is plotted and ax
        is returned.

    Raises:
        ValueError: If the arrays have different lengths, or have text that is not a
            number, booleans, dates or complex numbers.
    """
    fmt_default = {"fmt_str": None,
                   "fmt_plt": {"marker": "o", "linestyle": "", "ms": 6},
                   "label": None, "show": True}
    fmt = _options("fmt", fmt_default, fmt)

    if x is None or y is None or z is None:
        _notify("no_data", "No data provided to plot")
        return ax

    for name, values in zip("xyz", (x, y, z)):
        _check_amounts(name, values)
    parts = [_to_float(values) for values in (x, y, z)]
    # An array of one value would be repeated to the length of the others
    arrays = [part for part in parts if part.ndim > 0]
    _check_same_shape(["x", "y", "z"], arrays or parts)

    parts = _clean_parts("xyz", parts)
    no_position = sum(parts) == 0
    if no_position.any():
        parts = [np.where(no_position, np.nan, part) for part in parts]
        _notify(
            "zero_total",
            f"{no_position.sum()} samples out of {no_position.size} have only zeros, "
            "and are not plotted.",
            mask=no_position,
        )

    if ax is None:
        fig = plt.figure()
        ax  = fig.add_subplot(111)

        ax.set_frame_on(False)
        ax.set_xticks([])
        ax.set_yticks([])

        ax.set_aspect("equal")
        
        ax.set_xlim(-0.1, 1.1)
        ax.set_ylim(-0.1, 1.)

    xt, yt = convert_abc_to_xy(*parts)

    if fmt['fmt_str'] is None:
        ax.plot(xt,yt, label=fmt['label'], **fmt['fmt_plt'])
    else:
        ax.plot(xt,yt, fmt['fmt_str'], label=fmt['label'])

    if fmt['show']:
        plt.show()
    return ax


def _afm_style(fmt: Dict[str, Any], given: Sequence[str],
               grouped: bool) -> Tuple[List[str], Dict[str, Any]]:
    """
    Return the format string, in a list, and the properties of the samples of AFM.

    Args:
        fmt: Complete options of AFM.
        given: Keys given by the user.
        grouped: Whether each group has its own color.
    """
    symbols = {key: fmt[key] for key in ("marker", "linestyle", "ms")}
    if fmt["fmt_str"] is not None:
        return [fmt["fmt_str"]], {"ms": fmt["ms"]} if "ms" in given else {}
    style = fmt["fmt_plt"]
    if style is None:
        style = symbols
    elif any(key in given for key in symbols):
        # normalize_kwargs gives one name to the aliases, such as ms and markersize
        style = {**cbook.normalize_kwargs(symbols, Line2D),
                 **cbook.normalize_kwargs(style, Line2D)}
    # Otherwise fmt_plt replaces the three defaults, as it always did
    if grouped:
        style = cbook.normalize_kwargs(style, Line2D)
        if style.pop("color", None) is not None:
            _notify(
                "unused_color",
                "The color of fmt['fmt_plt'] is not used with 'groupby': each group "
                "has its own color.",
            )
    return [], style


@_track
def AFM(data: Union[pd.DataFrame, Sequence[np.ndarray]] = None, fmt: Optional[Dict[str, Any]] = None, opt: Optional[Dict[str, Any]] = None, ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot samples on the AFM diagram, with the boundary of Irvine and Baragar (1971).

    A = Na2O + K2O, F = FeOT and M = MgO, in wt%. The other major oxides are not used:
    normalizing the analysis to 100 wt% multiplies A, F and M by the same factor, so it
    does not change their position.

    Args:
        data: DataFrame with the columns 'Na2O', 'K2O', 'FeOT' and 'MgO' (wt%), or a
            sequence of three arrays [A, F, M] of the same length. If None, only the
            diagram is drawn. It is not modified. Negative and infinite values are
            taken as missing, with a warning. Samples with only zeros are never
            plotted.
        fmt: Overrides for these keys. It is not modified.
            'title': title of the diagram ("").
            'verts': names of the three vertices (('A', 'F', 'M')), or None.
            'vertsize': font size of the names of the vertices (12).
            'groupby': column used to color the samples by group (None). Those without a
                group are in 'Others', in gray.
            'marker', 'linestyle', 'ms': symbols of the samples ("o", "", 6).
            'fmt_plt': more properties of the samples for ax.plot (None). Without any
                of the three keys above, it replaces their defaults, so give 'marker'
                and 'linestyle' in it. With any of them, it is added to them. Its color
                is not used with 'groupby'.
            'fmt_str': format string of Matplotlib, such as 'r^', used instead of
                'marker', 'linestyle' and 'fmt_plt' (None). With 'groupby', its color
                is not used.
            'legend': add a legend when using groupby (True).
            'show': call plt.show() at the end (True).
        opt: Overrides for these keys. It is not modified.
            'dropna': drop samples with missing values (True).
            'I&B71': draw the boundary of Irvine and Baragar (True).
            'closure': kept for compatibility, it has no effect (True).
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the plot.

    Raises:
        TypeError: If data is neither a DataFrame nor a three-item sequence.
        ValueError: If a column used is missing or repeated, if the arrays have
            different shapes, or if there are booleans, dates or complex numbers.
    """
    fmt_default = {"title": "", "verts": ("A", "F", "M"), "vertsize": 12,
                   "groupby": None, "marker": "o", "linestyle": "", "ms": 6,
                   "fmt_plt": None, "fmt_str": None, "legend": True, "show": True}
    opt_default = {"closure": True, "dropna": True, "I&B71": True}
    given = list(fmt or {})
    fmt = _options("fmt", fmt_default, fmt)
    opt = _options("opt", opt_default, opt)
    groupby = fmt["groupby"]

    if isinstance(data, pd.DataFrame):
        used = ['Na2O', 'K2O', 'FeOT', 'MgO']
        missing_cols = [col for col in used if col not in data.columns]
        if missing_cols:
            raise ValueError(f"Required columns not found: {', '.join(missing_cols)}")
        _check_unique(data, used + [groupby])
        _source_columns(used)
        # Without closure: it does not change the proportions of A, F and M
        parts = list(_read_amounts(data[used]).to_numpy().T)
        A, F, M = parts[0] + parts[1], parts[2], parts[3]
    elif isinstance(data, (list, tuple)) and len(data) == 3:
        _check_same_shape(['A', 'F', 'M'], data)
        for name, values in zip("AFM", data):
            _check_amounts(name, values)
        parts = [_to_float(values) for values in data]
        A, F, M = parts = _clean_parts("AFM", parts)
    elif data is not None:
        raise TypeError("Input data must be a pandas DataFrame or a sequence of three "
                        "1D numpy arrays: [A, F, M]")

    if groupby is not None and data is not None and not (
        isinstance(data, pd.DataFrame) and groupby in data.columns
    ):
        _notify(
            "group_column_missing", f"No column with the name {groupby}", column=groupby
        )
        groupby = None

    ax = triangle(fmt={key: fmt[key] for key in ("title", "verts", "vertsize")}, ax=ax)

    # Draw the Irvine and Baragar's line 
    if opt['I&B71']:
        x,y = getvalues_IB71xy()
        ax.plot(x,y, label='Irvine & Baragar (1971)', 
                color='black', linestyle='-', linewidth=1)

    if data is not None:
        total = A.size
        missing = np.any([np.isnan(part) for part in parts], axis=0)
        # They have no position in the triangle
        invalid = ~missing & (A + F + M <= 0)
        _samples(~(invalid | missing))
        if missing.any() and opt['dropna']:
            _notify(
                "missing_value",
                f"{missing.sum()} samples of a total of {total} have been removed for "
                "having missing values.",
                mask=missing,
                columns=used if isinstance(data, pd.DataFrame) else ["A", "F", "M"],
                dropped=opt["dropna"],
            )
        elif missing.any():
            _notify(
                "missing_value",
                f"{missing.sum()} samples with missing values have been kept for "
                "plotting.",
                mask=missing,
                columns=used if isinstance(data, pd.DataFrame) else ["A", "F", "M"],
                dropped=opt["dropna"],
            )
        if invalid.any():
            _notify(
                "zero_total",
                f"{invalid.sum()} samples out of {total} have only zeros, and are not "
                "plotted.",
                mask=invalid,
                reason=True,
            )
        if opt['dropna']:
            keep = ~(missing | invalid)
            A, F, M = A[keep], F[keep], M[keep]
        else:
            A, F, M = (np.where(invalid, np.nan, part) for part in (A, F, M))

        args, style = _afm_style(fmt, given, groupby is not None)
        if groupby is None:
            ax.plot(*convert_abc_to_xy(A, F, M), *args, label='All data', **style)
        else:
            groups = data[groupby].reset_index(drop=True)
            _report_ungrouped(groups, ~(missing | invalid))
            # Every group has a color, also those without valid samples
            groups, colors = _split_groups(groups)
            if opt['dropna']:
                groups = groups[keep]
            points = pd.DataFrame({"A": A, "F": F, "M": M}, index=groups.index)
            for name, group in points.groupby(groups, observed=True):
                xy = convert_abc_to_xy(*group.to_numpy().T)
                if args:
                    # Matplotlib warns if the format string and color are together
                    line, = ax.plot(*xy, *args, **style)
                    line.set_color(colors[name])
                else:
                    line, = ax.plot(*xy, color=colors[name], **style)
                _set_group_label(line, name)
            if fmt['legend'] and ax.get_legend_handles_labels()[0]:
                _group_legend(ax, bbox_to_anchor=(1.02, 1.05), loc='upper left')

    if fmt['show']:
        plt.show()
    return ax


def triangle_lineplot(icomp: int = 0, perc: Union[float, List[float], np.ndarray] = 0.5, dl: float = 0.01, fmt: Optional[Dict[str, Any]] = None, returnline: bool = False, ax: Optional[plt.Axes] = None) -> Optional[np.ndarray]:
    """
    Draw lines parallel to a side of the triangle, where one component is constant.

    Args:
        icomp: Index of the constant component: 0 (left), 1 (top) or 2 (right).
        perc: Value of the component in each line, as a fraction (0-1): a number, or a
            sequence of numbers.
        dl: Distance between the points of a line, as a fraction less than 0.5.
        fmt: Overrides for these keys. It is not modified.
            'fmt_plt': properties of the lines. They replace the defaults
                ({'marker': '', 'linestyle': 'solid', 'ms': 6}). Without 'color', each
                line has a different one.
            'fmt_str': format string of Matplotlib, used instead of 'fmt_plt' (None).
            'label': name in the legend (None).
            'show': call plt.show() at the end (False).
        returnline: Return the points of the lines instead of drawing them.
        ax: Axes with the triangle. If None, a new figure is created, without triangle.

    Returns:
        None, or with returnline an array with the points in the rows, (left, top,
        right). With several values in perc, it has all the lines, in the same order,
        with a row of NaN between them: tridata(*points.T) does not join them.

    Raises:
        ValueError: If icomp is not 0, 1 or 2, if perc has values that are not
            fractions, or if dl is not greater than 0 and less than 0.5.
    """
    fmt_default = {"fmt_str": None,
                   "fmt_plt": {"marker": "", "linestyle": "solid", "ms": 6},
                   "label": None, "show": False}
    fmt = _options("fmt", fmt_default, fmt)
    if icomp not in (0, 1, 2):
        raise ValueError(f"icomp must be 0 (left), 1 (top) or 2 (right), not {icomp!r}")
    fractions = np.atleast_1d(_to_float(perc))
    if fractions.ndim != 1 or not ((fractions >= 0) & (fractions <= 1)).all():
        raise ValueError(f"perc must have fractions between 0 and 1, not {perc!r}")
    if not 0 < dl < 0.5:
        # A larger step gives only one point, which is not a line
        raise ValueError("dl must be greater than 0 and less than 0.5, so that each "
                         f"line has two or more points, not {dl!r}")

    steps = np.arange(0.+dl, 1., dl)
    lines = []
    for p in fractions:
        # The two other components, in the order of the vertices
        others = [(1.-p)*steps, (1.-p)*(1.-steps)]
        others.insert(icomp, np.full(len(steps), p))
        lines.append(np.column_stack(others))

    if returnline:
        gap = np.full((1, 3), np.nan)
        rows = [part for line in lines for part in (gap, line)][1:]
        return np.vstack(rows) if rows else np.empty((0, 3))

    for line in lines:
        ax = tridata(*line.T, fmt={**fmt, "show": False}, ax=ax)
    if fmt["show"]:
        plt.show()


def triangle_boundary(points: Sequence[Sequence[float]],
                      fmt: Optional[Dict[str, Any]] = None,
                      ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw a line, such as the boundary of a field, through ternary points.

    Args:
        points: Two or more points (left, top, right), joined in this order by
            straight segments. Each one can be in %, fractions or any other unit,
            because only the proportions matter. If the diagram multiplies the
            components by factors, as in ternary, the points are the values after
            multiplying. Repeat the first point at the end to close a field.
        fmt: Overrides for 'fmt_plt' (properties of the line, added to the
            defaults: solid, black, linewidth 1), 'label' (None) and 'show'
            (False by default). It is not modified.
        ax: Axes with the triangle. If None, a new figure is created with a
            triangle without names.

    Returns:
        The Axes containing the line.

    Raises:
        ValueError: If points is not a sequence of two or more points with three
            values, or if a point has missing, infinite or negative values, or
            only zeros.
    """
    fmt_default = {"fmt_plt": {}, "label": None, "show": False}
    fmt = _options("fmt", fmt_default, fmt)
    # normalize_kwargs gives one name to the aliases, such as lw and linewidth
    fmt_plt = {"linestyle": "solid", "color": "black", "linewidth": 1,
               **cbook.normalize_kwargs(fmt["fmt_plt"], Line2D)}

    values = np.array(points, dtype=float)
    if values.ndim != 2 or values.shape[0] < 2 or values.shape[1] != 3:
        raise ValueError("points must have two or more points (left, top, right)")
    if not np.isfinite(values).all() or (values < 0).any() or (
        values.sum(axis=1) <= 0
    ).any():
        raise ValueError("points must have finite values, not negative, and at least "
                         "one of the three must be greater than zero")

    if ax is None:
        ax = triangle(fmt={"verts": ("", "", ""), "show": False})
    ax.plot(*convert_abc_to_xy(*values.T), label=fmt["label"], **fmt_plt)

    if fmt["show"]:
        plt.show()
    return ax


def _vertex_name(column: Any, factor: float) -> str:
    """Return the name of a vertex with its factor, such as 'Ti/100' or 'Y*3'."""
    if factor == 1:
        return str(column)
    divisor = 1 / factor
    if divisor > 1 and np.isclose(divisor, round(divisor), rtol=1e-9, atol=0):
        return f"{column}/{round(divisor)}"
    return f"{column}*{factor:g}"


@_track
def ternary(data: Union[pd.DataFrame, Sequence[np.ndarray]],
            columns: Sequence[str],
            fmt: Optional[Dict[str, Any]] = None,
            opt: Optional[Dict[str, Any]] = None,
            ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot any three components on a ternary diagram.

    Each component is multiplied by its factor, and the three results are
    normalized to their sum. For this reason, normalizing the analyses to 100 wt%
    before does not change the diagram. The three components must have the same
    units, unless the factors convert them.

    Args:
        data: DataFrame with the three numeric columns, or a sequence of three 1D
            arrays in the order of the vertices: [left, top, right]. It is not
            modified. Negative and infinite values are taken as missing, with a
            warning, whatever the names of the columns: they have no position in the
            triangle.
        columns: Names of the left, top and right components, in this order. They
            are columns of the DataFrame, or only names if data is a sequence.
        fmt: Overrides for these keys. It is not modified.
            'title': title of the diagram ("").
            'verts': names of the three vertices. By default (None), the names of
                the components with their factors, such as 'Ti/100' or 'Y*3'.
            'vertsize': font size of the names of the vertices (12).
            'triangle': draw the triangle, its title and its names (True). Use
                False to add samples to an ax that already has a triangle.
            'groupby': column used to color the samples by group (None). Those without a
                group are in 'Others', in gray.
            'marker', 'linestyle', 'ms': symbols of the samples ("o", "", 6).
            'legend': add a legend when using groupby (True).
            'show': call plt.show() at the end (True).
        opt: Overrides for these keys. It is not modified.
            'factors': three positive numbers that multiply the left, top and
                right components ((1, 1, 1)).
            'dropna': drop samples with missing values (True). Samples with the
                three components equal to zero are never plotted.
            'report': print sample counts for missing or all-zero values (True).
                Negative and infinite values are always reported.
        ax: Axes to draw on. If None, a new figure is created, always with the
            triangle.

    Returns:
        The Axes containing the plot. Use triangle_boundary to add boundaries.

    Raises:
        TypeError: If data is neither a DataFrame nor a three-item sequence.
        ValueError: If columns, 'verts' or 'factors' do not have three valid
            items, if a column (also that of 'groupby') is repeated, if one of
            the three is missing, if the arrays are not 1D or have different lengths,
            or if there are booleans, dates or complex numbers.
    """
    fmt_default = {"title": "", "verts": None, "vertsize": 12, "triangle": True,
                   "groupby": None, "marker": "o", "linestyle": "", "ms": 6,
                   "legend": True, "show": True}
    opt_default = {"factors": (1, 1, 1), "dropna": True, "report": True}
    fmt = _options("fmt", fmt_default, fmt)
    opt = _options("opt", opt_default, opt)

    if not pd.api.types.is_list_like(columns, allow_sets=False) or (
        len(columns) != 3 or len(set(columns)) != 3
    ):
        raise ValueError("columns must have three different names: [left, top, right]")
    columns = list(columns)
    factors = np.array(opt["factors"], dtype=float)
    if factors.shape != (3,) or not (np.isfinite(factors) & (factors > 0)).all():
        raise ValueError("opt['factors'] must have three positive numbers")
    verts = fmt["verts"]
    if verts is None:
        verts = [_vertex_name(*item) for item in zip(columns, factors)]
    elif isinstance(verts, str) or len(verts) != 3:
        raise ValueError("fmt['verts'] must have three names: [left, top, right]")

    if isinstance(data, pd.DataFrame):
        missing_cols = [str(col) for col in columns if col not in data.columns]
        if missing_cols:
            raise ValueError(f"Required columns not found: {', '.join(missing_cols)}")
        _check_unique(data, columns + [fmt["groupby"]])
        _source_columns(columns)
        values = _read_amounts(data[columns]).reset_index(drop=True)
    elif isinstance(data, (list, tuple)) and len(data) == 3:
        values = _arrays_to_frame(columns, data)
    else:
        raise TypeError("data must be a DataFrame or a sequence [left, top, right]")

    total = len(values)
    missing = values.isnull().any(axis=1)
    # Otherwise they would be divided by zero
    invalid = ~missing & (values.sum(axis=1) <= 0)
    _samples(~(invalid | missing))
    if missing.any() and (opt["report"] or _collecting("ternary")):
        _notify(
            "missing_value",
            _missing_message(missing.sum(), total, columns, opt["dropna"]),
            mask=missing,
            columns=columns,
            emit=opt["report"],
            dropped=opt["dropna"],
        )
    if invalid.any() and (opt["report"] or _collecting("ternary")):
        _notify(
            "zero_total",
            f"{invalid.sum()} samples out of {total} have only zeros, and are not "
            "plotted.",
            mask=invalid,
            reason=True,
            emit=opt["report"],
        )
    values = values[~(invalid | missing) if opt["dropna"] else ~invalid] * factors

    groupby = fmt["groupby"]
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

    if ax is None or fmt["triangle"]:
        ax = triangle(fmt={"title": fmt["title"], "verts": verts,
                           "vertsize": fmt["vertsize"], "show": False}, ax=ax)
        _align_names(ax)

    fmt_plt = {key: fmt[key] for key in ("marker", "linestyle", "ms")}
    if groupby is None:
        tridata(*values.to_numpy().T, fmt={"fmt_plt": fmt_plt, "show": False}, ax=ax)
    else:
        groups = data[groupby].reset_index(drop=True)
        _report_ungrouped(groups, ~(missing | invalid))
        # Every group has a color, also those without valid samples
        groups, colors = _split_groups(groups)
        groups = groups[values.index]
        for name, group in values.groupby(groups, observed=True):
            tridata(*group.to_numpy().T, fmt={"show": False,
                    "fmt_plt": {**fmt_plt, "color": colors[name]}}, ax=ax)
            _set_group_label(ax.lines[-1], name)
        if fmt["legend"] and ax.get_legend_handles_labels()[0]:
            # In the empty corner to the right of the top vertex
            _group_legend(ax, bbox_to_anchor=(0.8, 1.0), loc="upper left",
                          borderaxespad=0.)

    if fmt["show"]:
        plt.show()
    return ax
