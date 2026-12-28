"""Private helpers shared by the plotting modules."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Any, Dict, List, Optional, Sequence, Tuple

from ..parameters import getnames_all, getnames_major, getvalues_ions
from ..preproc import (_NOT_AMOUNTS, _NUMBER, _WITH_COMMA, _amount_columns,
                       _is_absent)
from ..utils import _check_amounts, _close, _discard_impossible, _has_text, _to_float

# The correct normalization to 100 wt% uses the ten major oxides. A sample can be
# normalized without the last three, as a first approximation: if they add up to
# s wt%, the other oxides are overestimated by s / (100 - s).
_CLOSURE_REQUIRED = ("SiO2", "Al2O3", "FeOT", "MgO", "CaO", "Na2O", "K2O")
_CLOSURE_OPTIONAL = ("TiO2", "MnO", "P2O5")

# Ti (ppm) in 1 wt% of TiO2: 10000 * 47.90 / 79.90
_TI_PPM = 5995

# Columns with labels, in lower case: a text such as '12' is a name there, not a number
_LABEL_COLUMNS = ("sample", "source", "type", "description")

# Components of waters that are not in getnames_all
_WATER_NAMES = ("B", *getvalues_ions())


def _is_number_text(text: str) -> bool:
    """Tell if a text is a number, also with commas or a limit: '1', '<5', '3,2'."""
    text = text.strip()
    return bool(_NUMBER.fullmatch(text.lstrip("<> ")) or _WITH_COMMA.fullmatch(text))


def _group_colors(groups: pd.Series) -> Dict[Any, np.ndarray]:
    """
    Assign one color to each group of a column.

    Pass the complete column, before dropping samples, so that a group keeps
    its color in every panel even when it has no data in some of them.

    Args:
        groups: Column with the group of each sample. Missing values are
            ignored, as in DataFrame.groupby.

    Returns:
        Dictionary {group: RGBA color} in groupby order. The colors come from
        'tab10' for up to 10 groups and from 'viridis' for more.
    """
    names = [name for name, _ in groups.groupby(groups)]
    cmap = plt.colormaps["tab10" if len(names) <= 10 else "viridis"]
    return dict(zip(names, cmap(np.linspace(0, 1, len(names)))))


def _options(name: str, defaults: Dict[str, Any], user: Optional[Dict[str, Any]],
             others: Sequence[str] = ()) -> Dict[str, Any]:
    """
    Return a new dictionary with the defaults and the options of the user.

    Keys that the function does not know are left out, after a warning, so that the
    functions called with the result do not repeat it.

    Args:
        name: Name of the argument in the message, 'fmt' or 'opt'.
        defaults: Default values.
        user: Dictionary given by the user, or None. It is not modified.
        others: Keys that are valid too, but do not have a default here.
    """
    user = {**(user or {})}
    known = [*defaults, *others]
    unknown = [repr(key) for key in user if key not in known]
    if unknown:
        print(f"Warning: unknown {name} keys ignored: {', '.join(unknown)}. The keys "
              f"are {', '.join(known)}.")
    return {**defaults, **{key: user[key] for key in user if key in known}}


def _warn_text(data: pd.DataFrame, columns: Sequence[Any]) -> None:
    """
    Print a warning for each column to plot that has numbers written as text.

    Matplotlib draws text as categories, in the order of the samples. In a geochemical
    component any text is reported; in other columns, only if all of it are numbers,
    such as '1' or '<5', since text can be a valid label.
    """
    # The text of the others can be a label. 'Y' is yttrium
    components = set(getnames_all()) - set(_NOT_AMOUNTS)
    for name in dict.fromkeys(columns):
        # scatter raises the error of the missing and the repeated columns
        if name not in data.columns or isinstance(data[name], pd.DataFrame):
            continue
        column = data[name]
        if pd.api.types.is_numeric_dtype(column.dtype):
            continue
        texts = [value for value in column.dropna() if isinstance(value, str)]
        if str(name).strip() in components:
            advice = "Use preproc() before"
        else:
            texts = [text for text in texts if not _is_absent(text)]
            if str(name).strip().lower() in _LABEL_COLUMNS or not all(
                    _is_number_text(text) for text in texts):
                continue
            advice = ("If they are not labels, convert them to numbers before: "
                      "preproc() does it only for the names in getnames_all()")
        if texts:
            print(f"Warning: {str(name)!r} has text, such as {texts[0]!r}, which is "
                  f"plotted as categories and not as numbers. {advice}.")


def _read_amounts(data: pd.DataFrame, report: bool = True) -> pd.DataFrame:
    """
    Return a float copy of data, with negative and infinite values as missing (NaN).

    A warning says in which columns and samples they are. Read each column only once, or
    use report=False afterwards, so that it is not repeated.

    Raises:
        ValueError: If a column has booleans, dates or complex numbers.
    """
    for i, name in enumerate(data.columns):
        _check_amounts(str(name), data.iloc[:, i])
    return _discard_impossible(_to_float(data), report=report)


def _read_major(data: pd.DataFrame, columns: Sequence[str],
                closure: bool) -> Tuple[pd.DataFrame, bool]:
    """
    Read the columns of a diagram, and the major oxides if it has to normalize them.

    Args:
        data: DataFrame with the columns. It is not modified.
        columns: Components that the diagram uses. They must exist in data.
        closure: Whether the user wants to normalize the major oxides to 100 wt%.

    Returns:
        The values, as _read_amounts, and whether they can be normalized: if a column of
        _CLOSURE_REQUIRED does not exist, a message says it.

    Raises:
        ValueError: If a major oxide is repeated in data and has to be normalized.
    """
    missing = [col for col in _CLOSURE_REQUIRED if col not in data.columns]
    used = list(columns)
    if closure and not missing:
        _check_unique(data, getnames_major())
        used += [col for col in getnames_major() if col in data.columns]
    values = _read_amounts(data[list(dict.fromkeys(used))])
    if closure and missing:
        print("Plotting without normalizing to 100 wt%. "
              f"Columns not found: {', '.join(missing)}.")
    return values, closure and not missing


def _has_numbers(values: Any, *, allow_text: bool = False) -> bool:
    """Rule out non-amount types and, unless allowed, text."""
    try:
        _check_amounts("", values)
    except ValueError:
        return False
    return allow_text or not _has_text(values)


def _component_names(names: Sequence[Any]) -> List[Any]:
    """
    Return which of the names to plot are amounts, without negative values.

    They are those of _amount_columns and the components of waters. Any other variable,
    such as LOI, Eh, an isotopic ratio, a balance or R1, can be really negative.
    """
    stripped = [str(name).strip() for name in names]
    amounts = {*_amount_columns(stripped), *_WATER_NAMES}
    return [name for name, text in zip(names, stripped) if text in amounts]


def _clean_components(data: pd.DataFrame, columns: Sequence[Any],
                      report: bool) -> pd.DataFrame:
    """
    Take as missing the negative and infinite values of the components to plot.

    It is for the plots of any variable: see _component_names. The columns with text are
    not changed: _warn_text reports them.

    Returns:
        data, or a copy of it if there are any of these values.
    """
    amounts = set(_component_names(data.columns))
    # scatter raises the error of the missing and the repeated columns
    used = [name for name in dict.fromkeys(columns)
            if name in amounts and not isinstance(data[name], pd.DataFrame)
            and _has_numbers(data[name])]
    values = _to_float(data[used])
    clean = _discard_impossible(values, report=report)
    if clean is values:
        return data
    data = data.copy()
    for name in used:
        if not clean[name].equals(values[name]):
            data[name] = clean[name].to_numpy()
    return data


def _clean_arrays(arrays: Sequence[Any], names: Sequence[Any],
                  report: bool) -> List[Any]:
    """Do the same as _clean_components with a list of arrays, one for each name."""
    arrays = list(arrays)
    amounts = _component_names(names)
    tables = {}
    for i, (name, array) in enumerate(zip(names, arrays)):
        # Unlike DataFrame columns, arrays are always plotted as numbers.
        if name in amounts and np.size(array) > 0 and _has_numbers(array, allow_text=True):
            values = np.atleast_1d(_to_float(array))
            # An array of two dimensions has several series
            table = pd.DataFrame(values.reshape(len(values), -1))
            tables[i] = table.set_axis([name] * table.shape[1], axis=1)
    if len({len(table) for table in tables.values()}) != 1:
        return arrays  # scatter raises the error of the different lengths
    values = pd.concat(tables.values(), axis=1)
    clean = _discard_impossible(values, positions=True, report=report)
    if clean is values:
        return arrays
    start = 0
    for i, table in tables.items():
        part = clean.iloc[:, start:start + table.shape[1]].to_numpy()
        arrays[i] = part.reshape(np.shape(arrays[i]))
        start += table.shape[1]
    return arrays


def _titanium_ppm(values: pd.DataFrame) -> pd.Series:
    """
    Return Ti in ppm from the columns 'Ti' (ppm), 'TiO2' (wt%) or both.

    With both, TiO2 is used only in the samples without a positive Ti. The values must
    be floats without infinite values, as _read_amounts returns them.
    """
    if "TiO2" not in values.columns:
        return values["Ti"]
    converted = values["TiO2"] * _TI_PPM
    if "Ti" in values.columns:
        # The original Ti remains only if neither column has a valid value
        converted = values["Ti"].where(values["Ti"] > 0,
                                       converted.fillna(values["Ti"]))
    return converted


def _arrays_to_frame(names: Sequence[str], arrays: Sequence[Any],
                     signed: Sequence[str] = (), rounding: float = 0,
                     report: bool = True) -> pd.DataFrame:
    """
    Return a float DataFrame, with a column for each array, as _read_amounts does.

    Args:
        names: Names of the columns.
        arrays: One 1D array for each name. They are not modified.
        signed: Names of the variables that can be negative, such as R1.
        rounding: Values below this fraction of their sample are only errors of rounding,
            also the negative ones, and become zero.
        report: Print the warning about negative and infinite values.

    Raises:
        ValueError: If any item is not 1D, if they have different lengths, or if they
            have booleans, dates or complex numbers. pandas would repeat a scalar to
            the length of the other items.
    """
    for name, array in zip(names, arrays):
        _check_amounts(str(name), array)
    columns = [_to_float(array) if isinstance(array, np.ma.MaskedArray)
               else np.asarray(array) for array in arrays]
    if any(column.ndim != 1 for column in columns) or (
        len({len(column) for column in columns}) != 1
    ):
        raise ValueError(f"[{', '.join(map(str, names))}] must be 1D arrays of the "
                         "same length")
    values = _to_float(pd.DataFrame(dict(zip(names, columns))))
    if rounding > 0:
        sizes = values.abs().where(np.isfinite(values))
        limits = rounding * sizes.sum(axis=1)
        values = values.mask(sizes.le(limits, axis=0), 0.0)
    return _discard_impossible(values, signed, positions=True, report=report)


def _check_same_shape(names: Sequence[str], arrays: Sequence[Any],
                      rows_only: bool = False) -> None:
    """
    Raise ValueError if the arrays have different shapes, for example a scalar and
    a 1D array. Scalars and 2D arrays are valid if all have the same shape.

    Use rows_only=True to compare only the number of rows, as ax.plot does.
    """
    shapes = {np.shape(array)[:1] if rows_only else np.shape(array)
              for array in arrays}
    if len(shapes) != 1:
        raise ValueError(f"[{', '.join(names)}] must have the same length")


def _check_unique(data: pd.DataFrame, columns: Sequence[Any]) -> None:
    """
    Raise ValueError if data has more than one column with any of these names.

    None means that no column was chosen, for example no groupby.
    """
    # Index.duplicated also works with column names such as pd.NA
    duplicated = set(data.columns[data.columns.duplicated()])
    repeated = [str(col) for col in dict.fromkeys(columns)
                if col is not None and col in duplicated]
    if repeated:
        raise ValueError("data has more than one column with the same name: "
                         f"{', '.join(repeated)}")


def _normalize_major(values: pd.DataFrame, columns: Sequence[str]) -> pd.DataFrame:
    """
    Close the major oxides to 100 wt% and return some of them.

    Args:
        values: DataFrame of _read_major, if it can be normalized. It is not modified.
        columns: Major oxides to return.

    Returns:
        New DataFrame with the requested columns and every row of values. Samples that
        lack any of _CLOSURE_REQUIRED are returned as NaN; report them with
        _report_missing. Those of _CLOSURE_OPTIONAL are used where present; call
        _warn_incomplete_closure to report the samples without them.
    """
    major = values[[col for col in getnames_major() if col in values.columns]]
    incomplete = major[list(_CLOSURE_REQUIRED)].isnull().any(axis=1)
    # The rows are kept, as NaN, so that scatter still knows every group.
    closed = pd.DataFrame(_close(major.to_numpy(), 100), index=major.index,
                          columns=major.columns)
    return closed[list(columns)].mask(incomplete)


def _warn_incomplete_closure(values: pd.DataFrame, plot_data: pd.DataFrame) -> None:
    """
    Print a warning if plotted samples were normalized without the ten major oxides.

    Call it only if the samples were normalized, and before drawing the figure.

    Args:
        values: DataFrame given to _normalize_major.
        plot_data: The same rows, with the plotted variables and, when grouping, the
            group. Samples with any missing value here are not plotted or counted.
    """
    plotted = plot_data.notna().all(axis=1).to_numpy()
    minor = values.reindex(columns=_CLOSURE_OPTIONAL)[plotted]
    missing = minor.isnull()
    incomplete = missing.any(axis=1).sum()
    if incomplete > 0:
        names = ", ".join(f"{col} (missing in {count})"
                          for col, count in missing.sum().items() if count > 0)
        print(f"Warning: {incomplete} of the {plotted.sum()} plotted samples were "
              f"normalized to 100 wt% without {names}. The correct normalization "
              "uses the 10 major oxides: these positions are a first approximation.")


def _missing_message(count: int, total: int, columns: Sequence[str],
                     dropna: bool) -> str:
    """Return the message about the samples without one of the plotted values."""
    quoted = [f"'{col}'" for col in columns]
    names = f"{', '.join(quoted[:-1])} or {quoted[-1]}"
    if dropna:
        return (f"{count} samples out of {total} removed due to missing values in "
                f"{names}.")
    return (f"Warning: {count} samples with missing values in {names} "
            "are being plotted (may cause errors or be ignored by plotting function).")


def _report_not_normalized(count: int, total: int) -> None:
    """Print how many samples are not plotted because they cannot be normalized."""
    if count > 0:
        print(f"{count} samples out of {total} cannot be normalized to 100 wt% and are "
              "not plotted: they lack one or more of "
              f"{', '.join(_CLOSURE_REQUIRED)}, or have only zeros.")


def _report_missing(values: pd.DataFrame, plot_data: pd.DataFrame, dropna: bool,
                    note: str = "") -> None:
    """
    Print why some samples are not plotted, counting each one only once.

    Call scatter with opt={'report': False} afterwards, since it cannot know the
    reason.

    Args:
        values: The two plotted variables before normalizing, NaN where missing.
        plot_data: The same variables as they will be plotted.
        dropna: Whether scatter will drop the samples with missing values.
        note: Explanation to add to the message about missing values.
    """
    x_col, y_col = values.columns
    missing = values.isnull().any(axis=1)
    not_normalized = plot_data[[x_col, y_col]].isnull().any(axis=1) & ~missing
    if missing.any():
        message = _missing_message(missing.sum(), len(values), [x_col, y_col], dropna)
        print(f"{message} {note}".strip())
    _report_not_normalized(not_normalized.sum(), len(values))


def _widen(limits: Sequence[float], values: np.ndarray) -> Tuple[float, float]:
    """Return the axis limits, extended only where values fall outside them."""
    low, high = limits
    margin = 0.03 * (high - low)
    if values.min() < low:
        low = values.min() - margin
    if values.max() > high:
        high = values.max() + margin
    return low, high


def _widen_log(limits: Sequence[float], values: np.ndarray) -> Tuple[float, float]:
    """Do the same as _widen, with the margin measured on a logarithmic axis."""
    if limits[0] <= values.min() and values.max() <= limits[1]:
        return limits[0], limits[1]
    low, high = _widen(np.log10(limits), np.log10(values))
    return 10 ** low, 10 ** high
