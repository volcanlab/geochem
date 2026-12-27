"""Shand diagram (A/CNK-A/NK): alumina saturation of igneous rocks."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Union, Optional, Any, Dict, Sequence, Tuple

from ._common import (_arrays_to_frame, _check_unique, _find_negative, _options,
                      _report_missing, _widen)
from .scatter import scatter
from ..utils import molar_proportions

# All points are (A/CNK, A/NK), molar. The boundaries are not digitized: they are
# the values that define the fields in Shand's index, plotted together as in Maniar
# and Piccoli (1989):
#   peralkaline   A/NK < 1: alkalis in excess of alumina (Shand, 1927, p. 106)
#   metaluminous  A/CNK < 1 and A/NK > 1: alumina is enough for the alkalis but not
#                 for all the CaO (Shand, 1927, p. 127)
#   peraluminous  A/CNK > 1: "alumina in molecular excess of the sum of potash,
#                 soda, and lime" (Shand, 1927, p. 155)
# Frost et al. (2001) define the fields in the same way. Shand also has a subaluminous
# group, but defined by the minerals of the rock and not by a ratio.

# The boundaries have no end: infinite values are drawn beyond the axes.
SHAND_LINES = (
    ((-np.inf, 1), (1, 1)),
    ((1, 1), (1, np.inf)),
)

# A/CNK = A/NK, that is, rocks without CaO. It is not a field boundary: no rock can
# plot below it, because CaO only makes A/CNK lower than A/NK.
SHAND_NO_CAO_LINE = ((-np.inf, -np.inf), (np.inf, np.inf))

# A/CNK = 1.1 separates the I-type (lower) and S-type (higher) granites of Chappell
# and White (1974). It starts at the line without CaO.
SHAND_IS_LINE = ((1.1, 1.1), (1.1, np.inf))

# Smallest coordinate at which the lines without end are cut
_FAR = 1000

# Center of the names (A/CNK, A/NK, rotation in degrees, name)
_FIELD_LABELS = (
    (0.67, 1.9, 0, "Metaluminous"),
    (1.55, 2.8, 0, "Peraluminous"),
    (0.645, 0.9, 0, "Peralkaline"),
)
_IS_LABELS = (
    (1.05, 2.4, 90, "I-type"),
    (1.15, 2.4, 90, "S-type"),
)

_X, _Y = "A/CNK", "A/NK"
_OXIDES = ["Al2O3", "CaO", "Na2O", "K2O"]

# Moles of CaO in apatite, Ca5(PO4)3(OH,F,Cl), per mole of P2O5
_APATITE_CAO = 10 / 3


def _set_axis_labels(ax: plt.Axes, cao: str = "CaO") -> None:
    """Write the axis labels of the diagram."""
    ax.set_xlabel(f"A/CNK = Al$_2$O$_3$/({cao} + Na$_2$O + K$_2$O) (molar)")
    ax.set_ylabel("A/NK = Al$_2$O$_3$/(Na$_2$O + K$_2$O) (molar)")


def _shand_ratios(data: pd.DataFrame,
                  apatite: bool) -> Tuple[pd.DataFrame, Dict[str, pd.Series]]:
    """
    Calculate A/CNK and A/NK, as NaN in the samples where they are not defined.

    Returns:
        The ratios, and a dictionary {cause: mask} with the samples that have all
        the oxides but not both ratios. Each sample has only one cause.
    """
    moles = molar_proportions(data, _OXIDES + (["P2O5"] if apatite else []))
    negative = (moles < 0).any(axis=1) & moles.notnull().all(axis=1)
    # Negative concentrations would give ratios that look valid
    moles = moles.mask(moles < 0)
    alkalis = moles["Na2O"] + moles["K2O"]
    no_alkalis = (alkalis == 0) & moles.notnull().all(axis=1)
    causes = {"have negative oxides": negative, "have no alkalis": no_alkalis}

    cao = moles["CaO"]
    if apatite:
        in_apatite = _APATITE_CAO * moles["P2O5"]
        # Rounding must not exclude a sample with all its CaO in apatite
        all_in_apatite = np.isclose(cao, in_apatite, rtol=1e-9, atol=0)
        excess = (in_apatite > cao) & ~all_in_apatite
        cao = (cao - in_apatite).mask(all_in_apatite, 0).mask(excess)
        causes["have less CaO than apatite needs for their P2O5"] = (
            excess & ~no_alkalis & moles.notnull().all(axis=1))

    bases = alkalis + cao
    ratios = pd.DataFrame({_X: moles["Al2O3"] / bases.mask(bases <= 0),
                           _Y: moles["Al2O3"] / alkalis.mask(alkalis <= 0)})
    return ratios, causes


def _draw_diagram(fmt: Dict[str, Any], ax: Optional[plt.Axes],
                  far: float = _FAR) -> plt.Axes:
    """Draw the diagram of shand_diagram, with the lines without end up to far."""
    fmt_default = {"title": "Shand diagram (Maniar and Piccoli, 1989)",
                   "is_line": False}
    fmt = {**fmt_default, **fmt}

    if ax is None:
        _, ax = plt.subplots()

    def plot_line(line: Sequence[Sequence[float]], **style: Any) -> None:
        ax.plot(*np.clip(line, -far, far).T, **style)

    for line in SHAND_LINES:
        plot_line(line, linestyle="-", color="k")
    plot_line(SHAND_NO_CAO_LINE, linestyle="--", color="0.6", linewidth=1)
    labels = _FIELD_LABELS
    if fmt["is_line"]:
        plot_line(SHAND_IS_LINE, linestyle="--", color="k", linewidth=1)
        labels = labels + _IS_LABELS
    for x, y, rotation, name in labels:
        ax.text(x, y, name, rotation=rotation, fontsize=8, ha="center", va="center",
                clip_on=True)

    ax.set_xlim(0.5, 2)
    ax.set_ylim(0.4, 3)
    _set_axis_labels(ax)
    ax.set_title(fmt["title"])
    return ax


def shand_diagram(fmt: Optional[Dict[str, Any]] = None,
                  ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the fields of the Shand diagram (A/CNK-A/NK), without data.

    A/CNK = Al2O3/(CaO + Na2O + K2O) and A/NK = Al2O3/(Na2O + K2O), in molar
    proportions. The fields are those of Shand (1927), as plotted by Maniar and
    Piccoli (1989): peralkaline (A/NK < 1), metaluminous (A/CNK < 1 and A/NK > 1)
    and peraluminous (A/CNK > 1). The dashed gray line is A/CNK = A/NK (rocks
    without CaO): no rock can plot below it.

    Args:
        fmt: Overrides for 'title', 'is_line' and 'show' (False by default). It is
            not modified. 'is_line' (False) draws A/CNK = 1.1, the limit between
            the I-type and S-type granites of Chappell and White (1974).
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the diagram.
    """
    fmt = _options("fmt", {"show": False}, fmt, ("title", "is_line"))
    ax = _draw_diagram(fmt, ax)
    if fmt["show"]:
        plt.show()
    return ax


def shand(data: Union[pd.DataFrame, Sequence[np.ndarray]],
          fmt: Optional[Dict[str, Any]] = None,
          opt: Optional[Dict[str, Any]] = None,
          ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot samples on the Shand diagram (A/CNK-A/NK).

    Args:
        data: DataFrame with numeric 'Al2O3', 'CaO', 'Na2O' and 'K2O' columns
            (wt%), or a sequence of two 1D arrays [A/CNK, A/NK] with the molar
            ratios. It is not modified. Infinite values are treated as missing.
            Samples with a missing or negative oxide, or without alkalis, have no
            ratios and are not plotted. The normalization to 100 wt% is not
            necessary, because it does not change the ratios.
        fmt: Overrides for 'title', 'is_line', 'groupby', 'marker', 'linestyle',
            'ms', 'legend' and 'show' (True by default). It is not modified. See
            'is_line' in shand_diagram.
        opt: Overrides for the data processing. It is not modified.
            'apatite' (False): subtract from CaO the part contained in apatite,
                10/3 of the moles of P2O5, only in A/CNK. In atoms, the result is
                Al/[2 (Ca - 5/3 P) + Na + K]. This is the correction of the
                aluminum saturation index of Frost et al. (2001), who write it
                as Al/(Ca - 1.67 P + Na + K), without the factor 2 that Ca needs
                when atoms are counted. It needs a 'P2O5' column. Samples without
                a P2O5 value, or with less CaO than apatite needs for their P2O5,
                are not plotted.
            'dropna' (True): drop samples without A/CNK or A/NK.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the plot. The axes cover A/CNK = 0.5-2 and A/NK =
        0.4-3, and are extended if any sample falls outside.

    Raises:
        TypeError: If data is neither a DataFrame nor a two-item sequence.
        ValueError: If a required column is missing, if fmt['groupby'] is one of
            the axes ('A/CNK' or 'A/NK'), if opt['apatite'] is used with arrays,
            if a column used is repeated, or if the arrays are not 1D or have
            different lengths.
    """
    fmt_default = {"groupby": None, "marker": "o", "linestyle": "", "ms": 6,
                   "legend": True, "show": True}
    opt_default = {"apatite": False, "dropna": True}
    fmt = _options("fmt", fmt_default, fmt, ("title", "is_line", "grid"))
    opt = _options("opt", opt_default, opt)

    groupby = fmt["groupby"]
    if groupby in (_X, _Y):
        raise ValueError(f"fmt['groupby'] cannot be '{groupby}': it is an axis of "
                         "the diagram. Use another column to group the samples.")

    if isinstance(data, pd.DataFrame):
        required = _OXIDES + (["P2O5"] if opt["apatite"] else [])
        missing = [col for col in required if col not in data.columns]
        if missing:
            raise ValueError(f"Required columns not found: {', '.join(missing)}")
        _check_unique(data, required + [groupby])
        plot_data, causes = _shand_ratios(data, opt["apatite"])
        counts = [f"{mask.sum()} {cause}" for cause, mask in causes.items()
                  if mask.any()]
        note = f"Of these, {'; '.join(counts)}." if counts else ""
        _report_missing(plot_data, plot_data, opt["dropna"], note)
        if groupby is not None and groupby in data.columns:
            plot_data[groupby] = data[groupby]
            ungrouped = data[groupby].isnull().sum()
            if ungrouped > 0:
                print(f"{ungrouped} samples out of {len(data)} have no '{groupby}' "
                      "value and are not plotted.")
    elif isinstance(data, (list, tuple)) and len(data) == 2:
        if opt["apatite"]:
            raise ValueError("opt['apatite'] needs a DataFrame with the oxides: the "
                             "ratios [A/CNK, A/NK] cannot be corrected")
        # A ratio calculated by the user without alkalis is infinite
        values = _arrays_to_frame([_X, _Y], data)
        negative = _find_negative(values)
        _report_missing(values, values, opt["dropna"], excluded=negative)
        plot_data = values.mask(negative)
    else:
        raise TypeError("data must be a DataFrame or a sequence [A/CNK, A/NK]")

    # Only the samples drawn: with both values and, when grouping, with a group
    points = plot_data.dropna()[[_X, _Y]].to_numpy(dtype=float)
    # The lines must also reach the axes extended for these samples
    far = max(_FAR, 2 * np.abs(points).max()) if len(points) > 0 else _FAR
    fmt_diagram = {key: fmt[key] for key in ("title", "is_line") if key in fmt}
    ax = _draw_diagram(fmt_diagram, ax, far)

    # scatter writes its own title and axis labels
    fmt_samples = {key: fmt[key] for key in fmt if key != "is_line"}
    scatter(plot_data, _X, _Y,
            fmt={**fmt_samples, "title": ax.get_title(), "show": False},
            opt={"dropna": opt["dropna"], "report": False}, ax=ax)
    _set_axis_labels(ax, "CaO*" if opt["apatite"] else "CaO")

    if len(points) > 0:
        ax.set_xlim(_widen(ax.get_xlim(), points[:, 0]))
        ax.set_ylim(_widen(ax.get_ylim(), points[:, 1]))

    if fmt["show"]:
        plt.show()
    return ax
