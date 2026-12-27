"""R1-R2 diagram of De la Roche et al. (1980) for volcanic and plutonic rocks."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Union, Optional, Any, Dict, Sequence

from ._common import (_arrays_to_frame, _check_unique, _finite, _normalize_major,
                      _options, _report_missing, _warn_incomplete_closure, _widen)
from .scatter import scatter
from ..parameters import getnames_major
from ..utils import _TWO_CATIONS, molar_proportions

# All points are (R1, R2). The boundaries are APPROXIMATE: no table of coordinates is
# available to us. They were digitized on the page of Rollinson (1993, fig. 3.10, p. 62,
# after De la Roche et al., 1980), using its axis ticks, and rounded to 5 units. The
# dashes of the figure are within 5 units of these lines, but its ticks are not regular,
# so the error of R1 can be up to 15 units. The volcanic names are those of the version
# for volcanic rocks, which has the same lines except the one between monzogranite and
# syenogranite: De la Roche et al. proposed a single grid for both kinds of rocks. As a
# check, the independent digitization of GCDkit 6.3.0 differs by up to about 40 units in
# the lines in common; it has neither R1R2_GRANITE_LINE nor the line between olivine
# basalt and the field without a name. The figures start at R1 = 0, so the fields of
# strongly undersaturated rocks (R1 < 0) are not included.
R1R2_LINES = (
    # Lower limit of the classified area
    ((165, 170), (915, 165), (1445, 160), (3000, 105)),
    # Trachyte | quartz trachyte
    ((915, 165), (990, 390), (1165, 850)),
    # Quartz trachyte, quartz latite and dacite | alkali rhyolite to rhyodacite
    ((1445, 160), (1465, 235), (1495, 310), (1560, 415), (1590, 450), (1705, 565),
     (1840, 660), (1985, 735), (2135, 790), (2375, 855), (2535, 885), (2700, 905)),
    # Trachyphonolite | trachyte
    ((130, 195), (285, 440), (425, 645), (575, 835), (670, 925)),
    # Phonolite to basanite | trachyphonolite to alkali basalt
    ((0, 760), (255, 965), (325, 1020), (715, 1370), (990, 1635), (1440, 2080)),
    # Phonolite to dacite | phonotephrite to andesite
    ((140, 1080), (325, 1020), (670, 925), (805, 895), (1010, 860), (1165, 850),
     (1415, 845), (1545, 865), (1700, 885), (1855, 930), (2235, 1065), (2530, 1210)),
    # Phonotephrite to andesite | tephrite to basaltic andesite
    ((485, 1490), (715, 1370), (995, 1260), (1160, 1215), (1415, 1185), (1635, 1200),
     (1730, 1225), (1870, 1260), (2130, 1350), (2425, 1495)),
    # Tephrite to basaltic andesite | basanite to olivine tholeiite
    ((750, 1800), (990, 1635), (1130, 1565), (1270, 1520), (1495, 1490), (1690, 1495),
     (1760, 1510), (1890, 1535), (2085, 1600), (2415, 1755)),
    # Upper limit of the classified area
    ((1365, 2135), (1440, 2080), (1505, 2050), (1580, 2015), (1665, 1990),
     (1820, 1975), (1980, 1975), (2100, 1990)),
    # Alkali basalt to quartz trachyte | olivine basalt to rhyolite
    ((1730, 2055), (1665, 1990), (1530, 1860), (1370, 1675), (1270, 1520),
     (1180, 1320), (1160, 1215), (1140, 1115), (1140, 955), (1155, 875), (1165, 850),
     (1180, 800), (1265, 665), (1355, 580), (1450, 510), (1590, 450), (1680, 430),
     (1880, 390), (2320, 340), (2725, 315), (3000, 305)),
    # Lati-basalt to rhyolite | basaltic andesite to rhyodacite
    ((1495, 1490), (1455, 1425), (1415, 1235), (1415, 1185), (1420, 1115),
     (1440, 1030), (1515, 890), (1545, 865), (1600, 805), (1665, 755), (1770, 695),
     (1840, 660), (1990, 610), (2110, 580), (2555, 515), (3000, 475)),
    # Lati-andesite | andesite
    ((1730, 1225), (1740, 1140), (1770, 1065), (1785, 1020), (1855, 930)),
    # Olivine basalt | field without a name
    ((1760, 1510), (1830, 1650), (1890, 1755), (1985, 1875), (2100, 1990)),
    # Field without a name | olivine tholeiite
    ((1985, 1875), (1965, 1795), (1975, 1715), (1990, 1670), (2020, 1640),
     (2085, 1600)),
)

# Monzogranite | syenogranite, only in the plutonic version. In the volcanic one,
# both are the field of rhyolite.
R1R2_GRANITE_LINE = ((1705, 565), (1810, 515), (2045, 465), (2410, 425), (3000, 385))

# Line of the feldspars, with the extent of the figures. It is exact and not
# digitized: K-feldspar, albite and anorthite have R1 = R2. It is not a field
# boundary.
R1R2_FELDSPAR_LINE = ((0, 0), (2050, 2050))

# Center of the field names (R1, R2, slope of the text in data units, name)
_VOLCANIC_LABELS = (
    (125, 1000, 0, "Phonolite"),
    (380, 1250, 0, "Phono-\ntephrite"),
    (680, 1560, 0, "Tephrite"),
    (1000, 1850, 0, "Basanite"),
    (270, 740, 0, "Trachy-\nphonolite"),
    (780, 1110, 0, "Mugearite"),
    (965, 1415, 0, "Hawaiite"),
    (1310, 1770, 0, "Alkali\nbasalt"),
    (780, 480, 0, "Trachyte"),
    (1270, 370, 0, "Quartz\ntrachyte"),
    (1430, 685, 0, "Quartz\nlatite"),
    (1270, 1000, 0, "Latite"),
    (1310, 1350, 1, "Lati-basalt"),
    (1610, 1770, 0, "Olivine\nbasalt"),
    (1580, 1050, 0, "Lati-\nandesite"),
    (1800, 1365, 0, "Basaltic\nandesite"),
    (2060, 1130, 0, "Andesite"),
    (2210, 1790, 0, "Olivine\ntholeiite"),
    (2000, 855, 0, "Dacite"),
    (2450, 690, 0, "Rhyodacite"),
    (2300, 440, 0, "Rhyolite"),
    (2200, 235, 0, "Alkali rhyolite"),
)
_PLUTONIC_LABELS = (
    (380, 1250, 0, "Essexite"),
    (270, 740, 0, "Nepheline\nsyenite"),
    (780, 1110, 0, "Syenodiorite"),
    (965, 1415, 0, "Syeno-\ngabbro"),
    (1310, 1770, 0, "Alkali\ngabbro"),
    (780, 480, 0, "Syenite"),
    (1270, 370, 0, "Quartz\nsyenite"),
    (1440, 685, 0, "Quartz\nmonzonite"),
    (1270, 1000, 0, "Monzo-\nnite"),
    (1310, 1350, 1, "Monzogabbro"),
    (1610, 1770, 0, "Olivine\ngabbro"),
    (1580, 1050, 0, "Monzo-\ndiorite"),
    (1800, 1365, 0, "Gabbro"),
    (2060, 1130, 0, "Diorite"),
    (2230, 1790, 0, "Gabbronorite"),
    (2000, 855, 0, "Tonalite"),
    (2450, 690, 0, "Granodiorite"),
    (2300, 485, -0.12, "Monzogranite"),
    (2300, 380, -0.1, "Syenogranite"),
    (2200, 235, 0, "Alkali granite"),
)

_SCHEMES = {
    "volcanic": {
        "title": "R$_1$-R$_2$ diagram for volcanic rocks (De la Roche et al., 1980)",
        "lines": R1R2_LINES, "labels": _VOLCANIC_LABELS,
    },
    "plutonic": {
        "title": "R$_1$-R$_2$ diagram for plutonic rocks (De la Roche et al., 1980)",
        "lines": R1R2_LINES + (R1R2_GRANITE_LINE,), "labels": _PLUTONIC_LABELS,
    },
}

_X, _Y = "R1", "R2"

# Factors of the millications of each element, written as its oxide
_R1_FACTORS = {"SiO2": 4, "Na2O": -11, "K2O": -11, "FeOT": -2, "TiO2": -2}
_R2_FACTORS = {"CaO": 6, "MgO": 2, "Al2O3": 1}
_OXIDES = list(_R1_FACTORS) + list(_R2_FACTORS)


def _check_scheme(scheme: str) -> None:
    """Raise ValueError if scheme is unknown."""
    if scheme not in list(_SCHEMES):
        raise ValueError(
            f"Unknown scheme '{scheme}'. Expected one of: {', '.join(_SCHEMES)}"
        )


def _set_axis_labels(ax: plt.Axes) -> None:
    """Write the axis labels of the diagram."""
    ax.set_xlabel("R$_1$ = 4Si - 11(Na + K) - 2(Fe + Ti)")
    ax.set_ylabel("R$_2$ = 6Ca + 2Mg + Al")


def _r1r2(oxides: pd.DataFrame) -> pd.DataFrame:
    """Return R1 and R2 from the oxides (wt%), as NaN if any of them is missing."""
    millications = 1000 * molar_proportions(oxides, _OXIDES)
    for name in _OXIDES:
        if name in _TWO_CATIONS:
            millications[name] *= 2
    values = pd.DataFrame({
        column: sum(factor * millications[name] for name, factor in factors.items())
        for column, factors in ((_X, _R1_FACTORS), (_Y, _R2_FACTORS))
    })
    return values.mask(millications.isnull().any(axis=1))


def _prepare_oxides(data: pd.DataFrame, closure: bool,
                    dropna: bool) -> pd.DataFrame:
    """Return R1 and R2 of every row of data, and print why some have no values."""
    missing = [col for col in _OXIDES if col not in data.columns]
    if missing:
        hint = ""
        if "FeOT" in missing:
            hint = ". Calculate FeOT from FeO and Fe2O3 with calculate_FeOT"
        raise ValueError(f"Required columns not found: {', '.join(missing)}{hint}")

    # MnO and P2O5 are used only by the normalization
    used = [col for col in getnames_major() if col in data.columns] if closure \
        else _OXIDES
    oxides = _finite(data[used])
    # They would give values that look valid
    invalid = (oxides < 0).any(axis=1) | (oxides[_OXIDES] == 0).all(axis=1)
    oxides = oxides.mask(invalid)
    if closure:
        oxides = _normalize_major(oxides, _OXIDES)
    values = _r1r2(oxides)

    note = f"All of these are needed: {', '.join(_OXIDES)}."
    if invalid.any():
        note += (f" {invalid.sum()} samples have negative oxides, or only zeros, and "
                 "are treated as missing.")
    _report_missing(values, values, dropna, note)
    return values


def R1R2_diagram(scheme: str = "volcanic",
                 fmt: Optional[Dict[str, Any]] = None,
                 ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the fields of the R1-R2 diagram of De la Roche et al. (1980), without data.

    R1 = 4Si - 11(Na + K) - 2(Fe + Ti) and R2 = 6Ca + 2Mg + Al, in millications per
    100 g of rock, where Fe is total iron. The gray line, R1 = R2, is the position of
    the feldspars; it is not a field boundary.

    The boundaries are approximate: they were digitized from the version of the
    diagram in Rollinson (1993, fig. 3.10), which starts at R1 = 0.

    Args:
        scheme: Names of the fields, 'volcanic' or 'plutonic'. The boundaries are
            the same, except the one between monzogranite and syenogranite, which
            is only in the plutonic version. The fields without a name are left
            blank, as in the source.
        fmt: Overrides for 'title' and 'show' (False by default). It is not
            modified.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the diagram.

    Raises:
        ValueError: If scheme is unknown.
    """
    _check_scheme(scheme)
    parts = _SCHEMES[scheme]
    fmt = _options("fmt", {"title": parts["title"], "show": False}, fmt)

    if ax is None:
        # The names of the smallest fields need more space than the default size
        _, ax = plt.subplots(figsize=(8, 6))

    ax.plot(*zip(*R1R2_FELDSPAR_LINE), "-", color="0.7", linewidth=1)
    for line in parts["lines"]:
        ax.plot(*zip(*line), "-k", linewidth=1)
    for x, y, slope, name in parts["labels"]:
        # The text follows the slope of its field for any size of the figure
        ax.text(x, y, name, fontsize=6, ha="center", va="center", clip_on=True,
                rotation=np.degrees(np.arctan(slope)), rotation_mode="anchor",
                transform_rotates_text=True)

    ax.set_xlim(0, 3000)
    ax.set_ylim(0, 2300)
    _set_axis_labels(ax)
    ax.set_title(fmt["title"])

    if fmt["show"]:
        plt.show()
    return ax


def R1R2(data: Union[pd.DataFrame, Sequence[np.ndarray]],
         scheme: str = "volcanic",
         fmt: Optional[Dict[str, Any]] = None,
         opt: Optional[Dict[str, Any]] = None,
         ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot samples on the R1-R2 diagram of De la Roche et al. (1980).

    R1 = 4Si - 11(Na + K) - 2(Fe + Ti) and R2 = 6Ca + 2Mg + Al, in millications:
    1000 x wt% x (cations in the formula of the oxide) / (molecular weight).

    Args:
        data: DataFrame with numeric 'SiO2', 'TiO2', 'Al2O3', 'FeOT', 'MgO', 'CaO',
            'Na2O' and 'K2O' columns (wt%), or a sequence of two 1D arrays [R1, R2]
            in millications. It is not modified. FeOT is the total iron as FeO:
            calculate it before with preproc or calculate_FeOT if the table has FeO
            and Fe2O3. Infinite values are treated as missing. Samples with a
            missing or negative oxide, or a negative R2 in the arrays, are not
            plotted. R1 can be negative.
        scheme: Names of the fields, 'volcanic' or 'plutonic' (see R1R2_diagram).
        fmt: Overrides for 'title', 'groupby', 'marker', 'linestyle', 'ms',
            'legend', 'grid' and 'show' (True by default). It is not modified.
        opt: Overrides for the data processing. It is not modified.
            'closure' (False): normalize the major oxides of a DataFrame to 100 wt%
                before calculating R1 and R2, which are proportional to the total of
                the analysis. The correct way is to use the ten of
                getnames_major(). Samples without MnO or P2O5 are normalized with
                the others, as a first approximation, and a warning is printed;
                TiO2 is always needed, because it is part of R1. It is off because
                the published examples of the calculation use the analyses as
                reported; use it to compare samples with different volatile
                contents. Arrays are never normalized.
            'dropna' (True): drop samples without R1 or R2.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the plot. The axes cover R1 = 0-3000 and R2 = 0-2300,
        and are extended if any sample falls outside, but there are no fields there.

    Raises:
        TypeError: If data is neither a DataFrame nor a two-item sequence.
        ValueError: If scheme is unknown, if a required column is missing, if
            fmt['groupby'] is one of the axes ('R1' or 'R2'), if a column used is
            repeated, or if the arrays are not 1D or have different lengths.
    """
    _check_scheme(scheme)
    fmt_default = {"groupby": None, "marker": "o", "linestyle": "", "ms": 6,
                   "legend": True, "show": True}
    opt_default = {"closure": False, "dropna": True}
    fmt = _options("fmt", fmt_default, fmt, ("title", "grid"))
    opt = _options("opt", opt_default, opt)

    groupby = fmt["groupby"]
    if groupby in (_X, _Y):
        raise ValueError(f"fmt['groupby'] cannot be '{groupby}': it is an axis of "
                         "the diagram. Use another column to group the samples.")

    if isinstance(data, pd.DataFrame):
        _check_unique(data, [groupby])
        plot_data = _prepare_oxides(data, opt["closure"], opt["dropna"])
        if groupby is not None and groupby in data.columns:
            plot_data[groupby] = data[groupby]
            ungrouped = data[groupby].isnull().sum()
            if ungrouped > 0:
                print(f"{ungrouped} samples out of {len(data)} have no '{groupby}' "
                      "value and are not plotted.")
        if opt["closure"]:
            _warn_incomplete_closure(data, plot_data)
    elif isinstance(data, (list, tuple)) and len(data) == 2:
        plot_data = _arrays_to_frame([_X, _Y], data)
        # A sum of concentrations cannot be negative
        negative = plot_data[_Y] < 0
        plot_data = plot_data.mask(negative)
        note = (f"Of these, {negative.sum()} have a negative R2, which is not "
                "possible." if negative.any() else "")
        _report_missing(plot_data, plot_data, opt["dropna"], note)
    else:
        raise TypeError("data must be a DataFrame or a sequence [R1, R2]")

    ax = R1R2_diagram(scheme, {"title": fmt["title"]} if "title" in fmt else {}, ax)

    # scatter writes its own title and axis labels. Its legend is not used because it
    # changes the size of the axes.
    scatter(plot_data, _X, _Y,
            fmt={**fmt, "title": ax.get_title(), "legend": False, "show": False},
            opt={"dropna": opt["dropna"], "report": False}, ax=ax)
    _set_axis_labels(ax)
    if fmt["legend"] and len(plot_data.columns) > 2 \
            and ax.get_legend_handles_labels()[0]:
        ax.legend(bbox_to_anchor=(1.02, 1.0), loc="upper left", borderaxespad=0.)

    # Only the samples drawn: with both values and, when grouping, with a group
    points = plot_data.dropna()
    if len(points) > 0:
        ax.set_xlim(_widen(ax.get_xlim(), points[_X].to_numpy()))
        ax.set_ylim(_widen(ax.get_ylim(), points[_Y].to_numpy()))

    if fmt["show"]:
        plt.show()
    return ax
