"""Private helpers shared by the plotting modules."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Any, Dict, Optional, Sequence, Tuple

from ..parameters import getnames_all, getnames_major
from ..preproc import _NUMBER, _WITH_COMMA, _is_absent
from ..utils import _check_amounts, _close, _to_float

# The correct normalization to 100 wt% uses the ten major oxides. A sample can be
# normalized without the last three, as a first approximation: if they add up to
# s wt%, the other oxides are overestimated by s / (100 - s).
_CLOSURE_REQUIRED = ("SiO2", "Al2O3", "FeOT", "MgO", "CaO", "Na2O", "K2O")
_CLOSURE_OPTIONAL = ("TiO2", "MnO", "P2O5")

# Ti (ppm) in 1 wt% of TiO2: 10000 * 47.90 / 79.90
_TI_PPM = 5995

# Columns with labels, in lower case: a text such as '12' is a name there, not a number
_LABEL_COLUMNS = ("sample", "source", "type", "description")

# Names of getnames_all that are not chemical components: their text can be a label. 'Y'
# is not here because it is yttrium
_NOT_CHEMICAL = ("X", "Z")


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
    components = set(getnames_all()) - set(_NOT_CHEMICAL)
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


def _finite(data: pd.DataFrame) -> pd.DataFrame:
    """
    Return a float copy of data, with infinite values as missing (NaN).

    Raises:
        ValueError: If a column has booleans, dates or complex numbers.
    """
    for i, name in enumerate(data.columns):
        _check_amounts(str(name), data.iloc[:, i])
    return _to_float(data).replace([np.inf, -np.inf], np.nan)


def _titanium_ppm(values: pd.DataFrame) -> pd.Series:
    """
    Return Ti in ppm from the columns 'Ti' (ppm), 'TiO2' (wt%) or both.

    With both, TiO2 is used only in the samples without a positive Ti. The values must
    be floats without infinite values, as _finite returns them.
    """
    if "TiO2" not in values.columns:
        return values["Ti"]
    converted = values["TiO2"] * _TI_PPM
    if "Ti" in values.columns:
        # The original Ti remains only if neither column has a valid value
        converted = values["Ti"].where(values["Ti"] > 0,
                                       converted.fillna(values["Ti"]))
    return converted


def _arrays_to_frame(names: Sequence[str], arrays: Sequence[Any]) -> pd.DataFrame:
    """
    Return a float DataFrame, with a column for each array, as _finite does.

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
    return _finite(pd.DataFrame(dict(zip(names, columns))))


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


def _normalize_major(data: pd.DataFrame, columns: Sequence[str]) -> pd.DataFrame:
    """
    Close the major oxides to 100 wt% and return some of them.

    Args:
        data: DataFrame with the major oxides (wt%). It is not modified.
            Infinite values are treated as missing.
        columns: Major oxides to return. They must exist in data.

    Returns:
        New DataFrame with the requested columns and every row of data. Samples
        that lack any of _CLOSURE_REQUIRED, or with a negative oxide, are returned as
        NaN; report them with _report_missing. Those of _CLOSURE_OPTIONAL are used
        where present; call _warn_incomplete_closure to report the samples without
        them. If a column of _CLOSURE_REQUIRED does not exist, the values are returned
        without normalizing, also the negative ones, and a message is printed: exclude
        the samples of _find_negative.

    Raises:
        ValueError: If a major oxide is repeated in data and has to be normalized.
    """
    columns = list(columns)
    missing = [col for col in _CLOSURE_REQUIRED if col not in data.columns]
    if missing:
        print("Plotting without normalizing to 100 wt%. "
              f"Columns not found: {', '.join(missing)}.")
        return _finite(data[columns])

    _check_unique(data, getnames_major())
    major = _finite(data[[col for col in getnames_major() if col in data.columns]])
    incomplete = major[list(_CLOSURE_REQUIRED)].isnull().any(axis=1)
    # A negative oxide, also one that is not plotted, would give a wrong sum
    invalid = incomplete | (major < 0).any(axis=1)
    # The rows are kept, as NaN, so that scatter still knows every group.
    closed = pd.DataFrame(_close(major.to_numpy(), 100), index=major.index,
                          columns=major.columns)
    return closed[columns].mask(invalid)


def _warn_incomplete_closure(data: pd.DataFrame, plot_data: pd.DataFrame) -> None:
    """
    Print a warning if plotted samples were normalized without the ten major oxides.

    Call it only if the samples were normalized, and before drawing the figure.

    Args:
        data: DataFrame given to _normalize_major.
        plot_data: The same rows, with the plotted variables and, when grouping, the
            group. Samples with any missing value here are not plotted or counted.
    """
    if any(col not in data.columns for col in _CLOSURE_REQUIRED):
        return  # _normalize_major did not normalize
    plotted = plot_data.notna().all(axis=1).to_numpy()
    present = [col for col in _CLOSURE_OPTIONAL if col in data.columns]
    minor = _finite(data[present])[plotted].reindex(columns=_CLOSURE_OPTIONAL)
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
              f"{', '.join(_CLOSURE_REQUIRED)}, or have a negative major oxide, or "
              "only zeros.")


def _find_negative(values: pd.DataFrame) -> pd.Series:
    """
    Tell which samples have negative values, and print how many.

    Use it before adding or dividing the columns: the result can look valid, such as
    Na2O + K2O with a negative K2O. Samples that also lack a value are not included,
    since they are reported as missing.

    Args:
        values: The measured values that the diagram uses, as _finite returns them.
    """
    negative = (values < 0).any(axis=1) & values.notnull().all(axis=1)
    if negative.any():
        names = ", ".join(map(str, values.columns[(values[negative] < 0).any()]))
        print(f"{negative.sum()} samples out of {len(values)} have negative values "
              f"({names}) and are not plotted.")
    return negative


def _report_missing(values: pd.DataFrame, plot_data: pd.DataFrame, dropna: bool,
                    note: str = "", excluded: Optional[pd.Series] = None) -> None:
    """
    Print why some samples are not plotted, counting each one only once.

    Call scatter with opt={'report': False} afterwards, since it cannot know the
    reason.

    Args:
        values: The two plotted variables before normalizing, NaN where missing.
        plot_data: The same variables as they will be plotted.
        dropna: Whether scatter will drop the samples with missing values.
        note: Explanation to add to the message about missing values.
        excluded: Samples already reported by _find_negative, which are not counted.
    """
    x_col, y_col = values.columns
    missing = values.isnull().any(axis=1)
    not_normalized = plot_data[[x_col, y_col]].isnull().any(axis=1) & ~missing
    if excluded is not None:
        missing &= ~excluded
        not_normalized &= ~excluded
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
