"""Private helpers shared by the plotting modules."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Any, Dict, Sequence, Tuple

from ..parameters import getnames_major
from ..utils import closure

# TiO2, MnO and P2O5 are minor: a sample can be normalized without them.
_CLOSURE_REQUIRED = ("SiO2", "Al2O3", "FeOT", "MgO", "CaO", "Na2O", "K2O")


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
    return data.astype(float).replace([np.inf, -np.inf], np.nan)


def _normalize_major(data: pd.DataFrame, columns: Sequence[str]) -> pd.DataFrame:
    """
    Close the major oxides to 100 wt% and return some of them.

    Args:
        data: DataFrame with the major oxides (wt%). It is not modified.
            Infinite values are treated as missing.
        columns: Major oxides to return. They must exist in data.

    Returns:
        New DataFrame with the requested columns and every row of data. Samples
        that lack any of _CLOSURE_REQUIRED are returned as NaN. If one of those
        columns does not exist, the values are returned without normalizing.
        Both cases are reported.
    """
    columns = list(columns)
    missing = [col for col in _CLOSURE_REQUIRED if col not in data.columns]
    if missing:
        print("Plotting without normalizing to 100 wt%. "
              f"Columns not found: {', '.join(missing)}.")
        return _finite(data[columns])

    major = _finite(data[[col for col in getnames_major() if col in data.columns]])
    incomplete = major[list(_CLOSURE_REQUIRED)].isnull().any(axis=1)
    if incomplete.any():
        print(f"{incomplete.sum()} samples out of {len(major)} cannot be normalized "
              "to 100 wt% and are not plotted: they lack one or more of "
              f"{', '.join(_CLOSURE_REQUIRED)}.")
    # The rows are kept, as NaN, so that scatter still knows every group.
    return closure(major, 100)[columns].mask(incomplete)


def _widen(limits: Sequence[float], values: np.ndarray) -> Tuple[float, float]:
    """Return the axis limits, extended only where values fall outside them."""
    low, high = limits
    margin = 0.03 * (high - low)
    if values.min() < low:
        low = values.min() - margin
    if values.max() > high:
        high = values.max() + margin
    return low, high
