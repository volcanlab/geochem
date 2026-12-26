"""Private helpers shared by the plotting modules."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Any, Dict, Sequence, Tuple

from ..parameters import getnames_major
from ..utils import _to_float, closure

# The correct normalization to 100 wt% uses the ten major oxides. A sample can be
# normalized without the last three, as a first approximation: if they add up to
# s wt%, the other oxides are overestimated by s / (100 - s).
_CLOSURE_REQUIRED = ("SiO2", "Al2O3", "FeOT", "MgO", "CaO", "Na2O", "K2O")
_CLOSURE_OPTIONAL = ("TiO2", "MnO", "P2O5")

# Ti (ppm) in 1 wt% of TiO2: 10000 * 47.90 / 79.90
_TI_PPM = 5995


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


def _finite(data: pd.DataFrame) -> pd.DataFrame:
    """Return a float copy of data, with infinite values as missing (NaN)."""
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
        ValueError: If any item is not 1D or if they have different lengths. pandas
            would repeat a scalar to the length of the other items.
    """
    columns = [np.asarray(array) for array in arrays]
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
        that lack any of _CLOSURE_REQUIRED are returned as NaN; report them with
        _report_missing. Those of _CLOSURE_OPTIONAL are used where present; call
        _warn_incomplete_closure to report the samples without them. If a column
        of _CLOSURE_REQUIRED does not exist, the values are returned without
        normalizing, and a message is printed.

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
    # The rows are kept, as NaN, so that scatter still knows every group.
    return closure(major, 100)[columns].mask(incomplete)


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
              f"{', '.join(_CLOSURE_REQUIRED)}.")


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
