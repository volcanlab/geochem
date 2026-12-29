"""Normative An-Ab-Or diagram of Barker (1979) for granitoids."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Union, Optional, Any, Dict, Sequence

from .._messages import _notify, _track
from ._common import _arrays_to_frame, _check_unique, _read_amounts, _options
from .trivar import ternary, triangle, triangle_boundary
from ..norms import cipw

# Points (Ab, An, Or), in molar %, of fig. 2B of Barker (1979, p. 6), redrawn by
# Rollinson (1993, fig. 3.8, p. 59). Neither lists coordinates, but the marks on the
# sides of the triangle show how the lines were constructed:
#   - (70, 30, 0) towards (40, 0, 60): marks 70 and 60;
#   - (70, 0, 30) towards An: mark 30, and p. 5 of Barker, which prints the digits in
#     the wrong order ("Ab30Or70-An100");
#   - Or = 20 and Or = 35: marks 20, 35 and 80, 65;
#   - from the intersection of the first two, (57.65, 17.65, 24.71), towards Or.
# The points measured on both scanned figures agree within 1.2 %. The upper ends of the
# lines Or = 20 and Or = 35 are not limits: they are those of Rollinson, at An = 50
# and 40. In Barker they are shorter (about 31 and 25).
BARKER_LINES = (
    # Trondhjemite - tonalite and trondhjemite - granodiorite
    ((70, 30, 0), (60, 20, 20), (57.65, 17.65, 24.71)),
    # Trondhjemite - granite
    ((70, 0, 30), (57.65, 17.65, 24.71)),
    # Granite - granodiorite
    ((57.65, 17.65, 24.71), (49.77, 15.23, 35), (25, 40, 35)),
    # Tonalite - granodiorite
    ((60, 20, 20), (30, 50, 20)),
)

# Center of the field names (x, y, rotation in degrees, name), in the coordinates of
# convert_abc_to_xy. They are away from the lower part of the fields, where most
# granitoids plot
_FIELD_LABELS = (
    (0.340, 0.416, 60, "Tonalite"),
    (0.460, 0.320, 60, "Granodiorite"),
    (0.170, 0.055, 0, "Trondhjemite"),
    (0.680, 0.080, 0, "Granite"),
)

# Normative quartz that the classification needs (O'Connor, 1965), in cation %
_MIN_QUARTZ = 10

_VERTICES = ("Ab", "An", "Or")


def _normative_feldspars(data: pd.DataFrame, opt: Dict[str, Any]) -> pd.DataFrame:
    """
    Return Ab, An and Or of the cation norm, NaN in the samples not to be plotted.

    Prints how many samples have no norm, no feldspars or not enough quartz.
    """
    iron = opt["iron"]
    if iron is None and not {"FeO", "Fe2O3"} <= set(data.columns):
        raise ValueError("The norm needs 'FeO' and 'Fe2O3'. If there is only total "
                         "iron, choose how to divide it, for example with "
                         "opt={'iron': 'lemaitre_plutonic'} (see cipw)")
    norm = cipw(data, iron=iron, units="cation", minor_as_zero=opt["minor_as_zero"])
    norm = norm.reset_index(drop=True)
    total = len(norm)
    if iron is None:
        # cipw has already reported the negative and infinite values
        measured = _read_amounts(data[["FeO", "Fe2O3"]], warn=False)
        missing_iron = measured.isna()
        no_iron = missing_iron.any(axis=1).sum()
        if no_iron > 0:
            _notify(
                "missing_iron",
                f"{no_iron} samples out of {total} lack FeO or Fe2O3. To use their "
                "total iron ('FeOT'), choose how to divide it with opt['iron'].",
                mask=missing_iron,
            )

    values = norm[["ab", "an", "or"]].set_axis(list(_VERTICES), axis=1)
    no_feldspar = values.sum(axis=1, skipna=False) <= 0
    if no_feldspar.any():
        _notify(
            "no_feldspar",
            f"{no_feldspar.sum()} samples out of {total} have no normative feldspars "
            "and are not plotted.",
            mask=no_feldspar,
            reason=True,
        )
    values = values.mask(no_feldspar)

    # Rounding must not include a sample with exactly the minimum
    low_quartz = values["Ab"].notna() & (norm["Q"] <= _MIN_QUARTZ + 1e-9)
    if low_quartz.any():
        message = (f"{low_quartz.sum()} samples out of {total} do not have more than "
                   f"{_MIN_QUARTZ} % of normative quartz, which this classification "
                   "needs")
        if opt["quartz_rich"]:
            _notify(
                "low_quartz",
                f"{message}, and are not plotted.",
                mask=low_quartz,
                reason=opt["quartz_rich"],
            )
            values = values.mask(low_quartz)
        else:
            _notify(
                "low_quartz",
                f"Warning: {message}. Use opt={{'quartz_rich': True}} to leave them "
                "out.",
                mask=low_quartz,
                reason=opt["quartz_rich"],
            )
    return values


def barker_diagram(fmt: Optional[Dict[str, Any]] = None,
                   ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the fields of the An-Ab-Or diagram of Barker (1979), without data.

    The vertices are the normative Ab (left), An (top) and Or (right), in molar %.
    The fields are tonalite, trondhjemite, granodiorite and granite. They are those of
    O'Connor (1965), with a larger trondhjemite field and without the separate field
    of quartz monzonite. The fields of tonalite, granodiorite and granite are open
    towards An: the lines end where Rollinson (1993) draws them.

    Args:
        fmt: Overrides for 'title', 'vertsize' (font size of the vertices, 12) and
            'show' (False by default). It is not modified.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the diagram.
    """
    fmt_default = {"title": "Normative An-Ab-Or diagram (Barker, 1979)",
                   "vertsize": 12, "show": False}
    fmt = _options("fmt", fmt_default, fmt)

    if ax is None:
        # The names of the fields need more space than the default size
        _, ax = plt.subplots(figsize=(7, 6))

    triangle(fmt={"title": fmt["title"], "verts": _VERTICES,
                  "vertsize": fmt["vertsize"], "show": False}, ax=ax)
    for line in BARKER_LINES:
        triangle_boundary(line, ax=ax)
    for x, y, rotation, name in _FIELD_LABELS:
        ax.text(x, y, name, rotation=rotation, rotation_mode="anchor", fontsize=7,
                ha="center", va="center")

    if fmt["show"]:
        plt.show()
    return ax


@_track
def barker(data: Union[pd.DataFrame, Sequence[np.ndarray]],
           fmt: Optional[Dict[str, Any]] = None,
           opt: Optional[Dict[str, Any]] = None,
           ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot granitoids on the normative An-Ab-Or diagram of Barker (1979).

    The diagram uses the molecular (Barth-Niggli) norm, as O'Connor (1965) defined
    it. It is calculated with cipw(units='cation'): the three feldspars have the same
    number of cations, so their cation and molar proportions are the same. With
    a norm in wt%, the points move up to about 2 %.

    The classification is only for rocks with more than 10 % of normative quartz
    (O'Connor, 1965). Here it is the quartz of the complete cation norm.

    Args:
        data: DataFrame with the oxides that cipw needs, in numeric columns (wt%):
            SiO2, TiO2, Al2O3, MnO, MgO, CaO, Na2O, K2O, P2O5 and iron. Or a sequence
            of three 1D arrays [Ab, An, Or] with normative feldspars in molar or
            cation units, for which the quartz cannot be checked. It is not modified.
            The analyses are not normalized to 100 wt%. CO2 is not used, so the An of
            rocks with calcite is too high. Negative and infinite values are taken as
            missing, with a warning. Samples with missing values, or without
            feldspars, are not plotted.
        fmt: Overrides for 'title', 'vertsize', 'groupby', 'marker', 'linestyle', 'ms',
            'legend' and 'show' (True by default). It is not modified. Samples without a
            'groupby' value are in the group 'Others'.
        opt: Overrides for the data processing. It is not modified. All except
            'dropna' are only for a DataFrame.
            'iron' (None): oxidation state of iron, as in cipw. None uses the measured
                'FeO' and 'Fe2O3'. With total iron, use a Fe2O3/FeO ratio, a sequence
                of ratios, 'lemaitre_volcanic' or 'lemaitre_plutonic'. It changes the
                normative quartz, but not the proportions of Ab, An and Or in rocks
                with normative quartz.
            'minor_as_zero' (False): take TiO2, MnO and P2O5 as zero where missing.
            'quartz_rich' (False): plot only the samples with more than 10 % of
                normative quartz. If False, a message says how many have less.
            'dropna' (True): drop samples with missing values.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the plot.

    Raises:
        TypeError: If data is neither a DataFrame nor a three-item sequence.
        ValueError: If a required column is missing or repeated, if the oxidation
            state of iron is necessary or not valid, if 'quartz_rich' is used with
            arrays, or if the arrays are not 1D or have different lengths.
    """
    fmt_default = {"groupby": None, "marker": "o", "linestyle": "", "ms": 6,
                   "legend": True, "show": True}
    opt_default = {"iron": None, "minor_as_zero": False, "quartz_rich": False,
                   "dropna": True}
    fmt = _options("fmt", fmt_default, fmt, ("title", "vertsize"))
    opt = _options("opt", opt_default, opt)

    groupby = fmt["groupby"]
    is_frame = isinstance(data, pd.DataFrame)
    if is_frame:
        _check_unique(data, [groupby])
        values = _normative_feldspars(data, opt)
    elif isinstance(data, (list, tuple)) and len(data) == 3:
        if opt["quartz_rich"]:
            raise ValueError("opt['quartz_rich'] needs a DataFrame with the oxides")
        values = _arrays_to_frame(_VERTICES, data)
    else:
        raise TypeError("data must be a DataFrame or a sequence [Ab, An, Or]")

    # Longer than the name of the group column, so they can never be the same
    prefix = groupby if is_frame else "normative"
    columns = [f"{prefix} {name}" for name in _VERTICES]
    plot_data = values.set_axis(columns, axis=1)
    if is_frame and groupby is not None and groupby in data.columns:
        plot_data[groupby] = data[groupby].reset_index(drop=True)

    fmt_diagram = {key: fmt[key] for key in ("title", "vertsize") if key in fmt}
    ax = barker_diagram(fmt=fmt_diagram, ax=ax)
    # The samples of a DataFrame that are not plotted were already reported
    ternary(plot_data, columns, fmt={**fmt, "triangle": False, "show": False},
            opt={"dropna": opt["dropna"], "report": not is_frame}, ax=ax)

    if fmt["show"]:
        plt.show()
    return ax
