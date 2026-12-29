"""TiO2-K2O-P2O5 diagram of Pearce et al. (1975) for basalts."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Any, Dict, Optional, Sequence, Union

from .._messages import _source_columns, _notify, _track
from ._common import _arrays_to_frame, _check_unique, _read_amounts, _options
from .trivar import ternary, triangle, triangle_boundary

# Closed percentages (K2O, TiO2, P2O5), left/top/right. Pearce et al. (1975),
# as listed by Rollinson (1993, fig. 5.21, p. 198) and Rickwood (1989, fig. 6,
# section 3.1, pp. 255-256). The TiO2 vertex is on the oceanic side.
TKP_BOUNDARY = ((45.5, 54.5, 0), (0, 79.6, 20.4))
_OXIDES = ("K2O", "TiO2", "P2O5")
_LABELS = ((0.50, 0.70, "Oceanic"), (0.51, 0.40, "Continental"))


def tkp_diagram(fmt: Optional[Dict[str, Any]] = None,
                ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the oceanic and continental (non-oceanic) basalt fields without data.

    The vertices are K2O (left), TiO2 (top) and P2O5 (right), from wt%.
    This diagram is not recommended for altered, fractionated or alkaline
    basalts (Rollinson, 1993, pp. 197-198; Rickwood, 1989, pp. 255-256).

    Args:
        fmt: Overrides for 'title', 'vertsize' (12) and 'show' (False).
            It is not modified.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the diagram.
    """
    fmt_default = {"title": "TiO2-K2O-P2O5 diagram (Pearce et al., 1975)",
                   "vertsize": 12, "show": False}
    fmt = _options("fmt", fmt_default, fmt)
    if ax is None:
        _, ax = plt.subplots(figsize=(7, 6))
    triangle(fmt={"title": fmt["title"], "verts": _OXIDES,
                  "vertsize": fmt["vertsize"], "show": False}, ax=ax)
    triangle_boundary(TKP_BOUNDARY, ax=ax)
    for x, y, name in _LABELS:
        ax.text(x, y, name, fontsize=9, ha="center", va="center")
    if fmt["show"]:
        plt.show()
    return ax


@_track
def tkp(data: Union[pd.DataFrame, Sequence[np.ndarray]],
        fmt: Optional[Dict[str, Any]] = None,
        opt: Optional[Dict[str, Any]] = None,
        ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot basalts on the TiO2-K2O-P2O5 diagram of Pearce et al. (1975).

    Use fresh, non-fractionated, non-alkaline basalts. Alteration can change K2O
    and shift samples across the boundary. The original study screened analyses
    on a weight-percent AFM plot (A < 20% of A + F + M); this function does not
    check that criterion or infer whether samples are altered.

    Args:
        data: DataFrame with numeric columns 'K2O', 'TiO2', 'P2O5' in wt%, or a
            sequence of three 1D arrays in that order. Each triplet is normalized
            to its sum without additional scaling. Negative and infinite values
            are taken as missing, with a warning. Triplets with a missing value, or
            all zeros, are not drawn. Individual zeros are valid ternary
            coordinates. The input is not modified.
        fmt: Overrides for 'title', 'vertsize', 'groupby', 'marker', 'linestyle', 'ms',
            'legend' and 'show' (True). It is not modified. Samples without a 'groupby'
            value are in the group 'Others'.
        opt: Overrides for 'dropna' (True). If False, unplottable samples are
            kept as NaN gaps. It is not modified.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the plot.

    Raises:
        TypeError: If data is neither a DataFrame nor a three-item sequence.
        ValueError: If required columns are missing, a column used is repeated,
            an axis is used to group samples, or arrays are not 1D with equal lengths.
    """
    fmt_default = {"groupby": None, "marker": "o", "linestyle": "", "ms": 6,
                   "legend": True, "show": True}
    opt_default = {"dropna": True}
    fmt = _options("fmt", fmt_default, fmt, ("title", "vertsize"))
    opt = _options("opt", opt_default, opt)
    oxides = list(_OXIDES)
    groupby = fmt["groupby"]
    if groupby in oxides:
        raise ValueError(f"fmt['groupby'] cannot be '{groupby}': it is an axis of "
                         "the diagram. Use another column to group the samples.")
    if isinstance(data, pd.DataFrame):
        missing = [col for col in oxides if col not in data.columns]
        if missing:
            raise ValueError(f"Required columns not found: {', '.join(missing)}")
        _check_unique(data, oxides + [groupby])
        _source_columns(oxides)
        values = _read_amounts(data[oxides]).reset_index(drop=True)
    elif isinstance(data, (tuple, list)) and len(data) == 3:
        values = _arrays_to_frame(oxides, data)
    else:
        raise TypeError(f"data must be a DataFrame or a sequence [{', '.join(oxides)}]")

    incomplete = values.isna().any(axis=1)
    all_zero = values.eq(0).all(axis=1)
    unusable = incomplete | all_zero
    # Keep rows until ternary assigns colors over all groups.
    plot_data = values.mask(unusable)
    if unusable.any():
        action = "removed" if opt["dropna"] else "kept as NaN gaps"
        reasons = [(incomplete.sum(), "missing values"), (all_zero.sum(), "only zeros")]
        counts = ", ".join(f"{count} with {reason}" for count, reason in reasons if count)
        _notify(
            "invalid_composition",
            f"{unusable.sum()} samples out of {len(values)} {action}: {counts}.",
            mask=unusable,
            columns=oxides,
        )
    if isinstance(data, pd.DataFrame) and groupby is not None and (
        groupby in data.columns
    ):
        plot_data[groupby] = data[groupby].reset_index(drop=True)

    fmt_diagram = {key: fmt[key] for key in ("title", "vertsize") if key in fmt}
    ax = tkp_diagram(fmt=fmt_diagram, ax=ax)
    ternary(plot_data, oxides, fmt={**fmt, "triangle": False, "show": False},
            opt={"dropna": opt["dropna"], "report": False}, ax=ax)
    if fmt["show"]:
        plt.show()
    return ax
