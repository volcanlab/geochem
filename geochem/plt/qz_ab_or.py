"""Normative diagrams of granitoids: Q-Ab-Or, and Q'(F')-ANOR of Streckeisen and
Le Maitre (1979)."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Union, Optional, Any, Dict, Sequence

from .._messages import _notify, _track
from ._common import (_add_groups, _arrays_to_frame, _check_unique, _options,
                      _read_amounts, _widen)
from .scatter import scatter
from .trivar import convert_abc_to_xy, ternary, triangle, triangle_boundary
from ..norms import cipw

# Published experimental points (name, Ab, Q, Or) in wt%, from table 3.6
# of Rollinson (1993, p. 87), which gives them as Ab, Or, Q. The names of "H2O" and
# "dry" are pressures in kb, rounded as in his fig. 3.23. His sources are Tuttle and
# Bowen (1958) for 0.5-3 kb; Steiner et al. (1975), 4 kb; Luth et al. (1964), 5 and
# 10 kb; Huang and Wyllie (1975), 20 and 30 kb, and 10 kb dry; James and Hamilton
# (1969), planes with 3, 5 and 7.5 % An; and Manning (1981), 1, 2 and 4 % F.
# The table has no composition for the eutectic of Tuttle and Bowen at 3.923 kb. The
# minimum at 1 atm (Schairer and Bowen, 1935) is in the system with H2O of the table,
# but with 0 % H2O, so here it is with the dry ones.
GRANITE_MINIMA = {
    "H2O": (("0.5", 30, 40, 30), ("1", 33, 38, 29), ("2", 39, 35, 26),
            ("3", 42, 33, 25), ("4", 47, 30, 23), ("5", 50, 28, 22),
            ("10", 56, 23, 21), ("20", 63, 18, 19), ("30", 67, 15, 18)),
    "dry": (("1 atm", 33, 34, 33), ("4", 32, 34, 34), ("10", 26, 29, 45)),
    "An": (("An3", 32, 39, 29), ("An5", 22, 42, 36), ("An7.5", 11, 47, 42)),
    "F": (("1% F", 45, 29, 26), ("2% F", 50, 25, 25), ("4% F", 58, 15, 27)),
}

# Color, line, position of the names (points) and description of each system
_MINIMA_STYLE = {
    "H2O": ("tab:red", "-", (-4, 2, "right"), "with H$_2$O (kb)"),
    "dry": ("tab:blue", "", (4, -7, "left"), "dry (kb)"),
    "An": ("tab:green", "", (4, 2, "left"), "An piercing points, with H$_2$O (1 kb)"),
    "F": ("tab:purple", "", (4, -7, "left"), "with H$_2$O and F (1 kb)"),
}

# These two dry points are almost together
_NAME_POSITIONS = {("dry", "1 atm"): (-3, -9, "right"), ("dry", "4"): (4, 1, "left")}

# Normative Ab + Or + Q (wt%) of the rocks that Tuttle and Bowen (1958) compared with
# the minima (Rollinson, 1993, p. 86)
_MIN_GRANITIC = 80

# Points (ANOR, y) of the boundaries of Streckeisen and Le Maitre (1979), redrawn by
# Rollinson (1993, fig. 3.9, p. 60). y is Q' above zero and -F' below. The figure does
# not list coordinates. The points measured on it agree within 1.2 with these lines,
# which have round values at the ends. As a check, the lines of Q' were compared with
# fig. 1b of Whalen and Frost (2013) and with GCDkit, and are the same. For F', all the
# lines measured have the same slope, 2.5 of ANOR for 10 of F'.
STRECKEISEN_LEMAITRE_LINES = (
    ((0, 20), (100, 20)),
    ((0, 5), (100, 5)),
    ((0, 0), (100, 0)),
    ((0, -10), (100, -10)),
    ((5, 50), (17.5, 0), (7.5, -40)),
    ((8, 50), (32, 0), (29.5, -10)),
    ((25, 50), (50, 0), (47.5, -10)),
    ((40, -10), (32.5, -40)),
    ((50, 50), (70, 0), (60, -40)),
    ((72.5, 50), (88, 0), (78, -40)),
)

# Number of each field: (ANOR, y) of its center, and name. The numbers are those of the
# modal QAPF diagram. Rollinson does not write 4, 11 and 10b, where he has the names
# "Granodiorite", "Nepheline syenite" and "Gabbro", nor 10b'. The names are those of
# plutonic rocks in fig. 1A of Enrique and Esteve (2019)
STRECKEISEN_LEMAITRE_FIELDS = {
    "2": (6, 23, "Alkali feldspar granite"),
    "3a": (16.5, 23, "Syenogranite"),
    "3b": (30, 23, "Monzogranite"),
    "4": (50, 23, "Granodiorite"),
    "5a": (71, 23, "Tonalite"),
    "5b": (90.5, 23, "Calcic tonalite"),
    "6*": (7, 12.5, "Quartz alkali feldspar syenite"),
    "7*": (20, 12.5, "Quartz syenite"),
    "8*": (35, 12.5, "Quartz monzonite"),
    "9*": (54.5, 12.5, "Quartz monzodiorite, quartz monzogabbro"),
    "10a*": (74.5, 12.5, "Quartz diorite, quartz gabbro"),
    "10b*": (92, 12.5, "Quartz diorite, quartz gabbro"),
    "6": (8, 2.5, "Alkali feldspar syenite"),
    "7": (23.5, 2.5, "Syenite"),
    "8": (40, 2.5, "Monzonite"),
    "9": (59, 2.5, "Monzodiorite, monzogabbro"),
    "10a": (78, 2.5, "Diorite, gabbro"),
    "10b": (93.5, 2.5, "Diorite, gabbro"),
    "6'": (8, -5, "Foid-bearing alkali feldspar syenite"),
    "7'": (23.5, -5, "Foid-bearing syenite"),
    "8'": (40, -5, "Foid-bearing monzonite"),
    "9'": (59, -5, "Foid-bearing monzodiorite, foid-bearing monzogabbro"),
    "10a'": (78, -5, "Foid-bearing diorite, foid-bearing gabbro"),
    "10b'": (93.5, -5, "Foid-bearing diorite, foid-bearing gabbro"),
    "11": (6, -25, "Foid syenite"),
    "12": (24, -25, "Foid monzosyenite"),
    "13": (50, -25, "Foid monzodiorite, foid monzogabbro"),
    "14a": (73, -25, "Foid diorite, foid gabbro"),
    "14b": (91, -25, "Foid diorite, foid gabbro"),
}

_VERTICES = ("Ab", "Q", "Or")
_AXES = ("ANOR", "Q' (F')")

# Differences in % that are only rounding errors
_ROUNDING = 1e-9


def _norm(data: pd.DataFrame, opt: Dict[str, Any], units: str) -> pd.DataFrame:
    """Return the norm with index 0, 1, 2..., and explain what is missing for it."""
    iron = opt["iron"]
    if iron is None and not {"FeO", "Fe2O3"} <= set(data.columns):
        raise ValueError("The norm needs 'FeO' and 'Fe2O3'. If there is only total "
                         "iron, choose how to divide it, for example with "
                         "opt={'iron': 'lemaitre_plutonic'} (see cipw)")
    norm = cipw(data, iron=iron, units=units, minor_as_zero=opt["minor_as_zero"])
    if iron is None:
        # cipw has already reported the negative and infinite values
        measured = _read_amounts(data[["FeO", "Fe2O3"]], warn=False)
        missing_iron = measured.isna()
        no_iron = missing_iron.any(axis=1).sum()
        if no_iron > 0:
            _notify(
                "missing_iron",
                f"{no_iron} samples out of {len(norm)} lack FeO or Fe2O3. To use "
                "their total iron ('FeOT'), choose how to divide it with "
                "opt['iron'].",
                mask=missing_iron,
            )
    return norm.reset_index(drop=True)


def _granite_components(data: pd.DataFrame, opt: Dict[str, Any]) -> pd.DataFrame:
    """
    Return Ab, Q and Or of the CIPW norm (wt%), NaN in the samples not to be plotted.

    Prints how many samples are outside of the granite system.
    """
    norm = _norm(data, opt, "wt")
    count = len(norm)
    values = norm[["ab", "Q", "or"]].set_axis(list(_VERTICES), axis=1)

    foids = norm[["ne", "lc", "kp"]].sum(axis=1) > 0
    if foids.any():
        _notify(
            "feldspathoids",
            f"{foids.sum()} samples out of {count} have normative feldspathoids (ne, "
            "lc or kp), which are outside of this diagram, and are not plotted.",
            mask=foids,
            reason=True,
        )
    values = values.mask(foids)
    total = values.sum(axis=1, skipna=False)
    empty = total <= 0
    if empty.any():
        _notify(
            "empty_norm",
            f"{empty.sum()} samples out of {count} have no normative ab, or and Q, "
            "and are not plotted.",
            mask=empty,
            reason=True,
        )
    values = values.mask(empty)

    percentage = 100 * total / norm.sum(axis=1).mask(empty)
    # Rounding must not include a sample with exactly the minimum
    other = values["Ab"].notna() & (percentage <= _MIN_GRANITIC + _ROUNDING)
    if other.any():
        message = (f"{other.sum()} samples out of {count} do not have more than "
                   f"{_MIN_GRANITIC} wt% of normative ab + or + Q")
        if opt["granitic"]:
            _notify(
                "low_granitic",
                f"{message}, and are not plotted.",
                mask=other,
                reason=opt["granitic"],
            )
            values = values.mask(other)
        else:
            _notify(
                "low_granitic",
                f"Warning: {message}, so the minima of the granite system may not "
                "apply to them. Use opt={'granitic': True} to leave them out.",
                mask=other,
                reason=opt["granitic"],
            )
    return values


def _minima_systems(minima: Union[None, str, Sequence[str]]) -> Sequence[str]:
    """Return the systems of fmt['minima'] as a list, or raise ValueError."""
    if minima is None:
        return []
    systems = [minima] if isinstance(minima, str) else list(minima)
    unknown = [str(name) for name in systems if name not in GRANITE_MINIMA]
    if unknown:
        raise ValueError(f"Unknown system in fmt['minima']: {', '.join(unknown)}. "
                         f"Expected any of: {', '.join(GRANITE_MINIMA)}")
    return systems


def qz_ab_or_diagram(fmt: Optional[Dict[str, Any]] = None,
                     ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the Q-Ab-Or diagram (granite system) with experimental points, without data.

    The vertices are the normative Ab (left), Q (top) and Or (right), in wt%. It has no
    fields. Rollinson (1993, table 3.6, p. 87) compiled these points, projected from
    H2O, from Tuttle and Bowen (1958) and others. The points with An are piercing
    points, not minima or eutectics. Pressure labels are in kb unless noted.

    Args:
        fmt: Overrides for these keys. It is not modified.
            'title': title of the diagram.
            'vertsize': font size of the vertices (12).
            'minima': systems to draw, ("H2O", "dry") by default. "H2O" is saturated
                with water, from 0.5 to 30 kb, with the points joined by a line; "dry",
                without water, at 1 atm, 4 and 10 kb; "An", saturated with water at
                1 kb, in planes with 3, 5 and 7.5 % of An; "F", at 1 kb with about 4 %
                of H2O and 1, 2 and 4 % of F. Use None to draw only the triangle.
            'show': call plt.show() at the end (False).
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the diagram.

    Raises:
        ValueError: If 'minima' has an unknown system.
    """
    fmt_default = {"title": "Normative Q-Ab-Or diagram", "vertsize": 12,
                   "minima": ("H2O", "dry"), "show": False}
    fmt = _options("fmt", fmt_default, fmt)
    systems = _minima_systems(fmt["minima"])

    if ax is None:
        # The names of the minima need more space than the default size
        _, ax = plt.subplots(figsize=(7, 6))

    triangle(fmt={"title": fmt["title"], "verts": _VERTICES,
                  "vertsize": fmt["vertsize"], "show": False}, ax=ax)
    if systems:
        ax.text(-0.09, 0.95, "Experimental points" if "An" in systems
                else "Minima and eutectics", fontsize=8)
    for row, system in enumerate(systems, start=1):
        color, linestyle, position, description = _MINIMA_STYLE[system]
        names, *components = zip(*GRANITE_MINIMA[system])
        points = np.array(components, dtype=float).T
        triangle_boundary(points, ax=ax, fmt={"fmt_plt": {
            "color": color, "linestyle": linestyle, "marker": "o", "ms": 4,
            "markerfacecolor": "white" if system == "dry" else color}})
        for name, x, y in zip(names, *convert_abc_to_xy(*points.T)):
            dx, dy, align = _NAME_POSITIONS.get((system, name), position)
            ax.annotate(name, (x, y), xytext=(dx, dy), textcoords="offset points",
                        fontsize=7, color=color, ha=align)
        ax.text(-0.09, 0.95 - 0.045 * row, description, fontsize=8, color=color)

    if fmt["show"]:
        plt.show()
    return ax


@_track
def qz_ab_or(data: Union[pd.DataFrame, Sequence[np.ndarray]],
             fmt: Optional[Dict[str, Any]] = None,
             opt: Optional[Dict[str, Any]] = None,
             ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot granitic rocks on the normative Q-Ab-Or diagram.

    Normative ab, or and Q of the CIPW norm (wt%) are normalized to their sum, as in
    Rollinson (1993, p. 86). The diagram allows a comparison with the minima of the
    experimental granite system. It is qualitative: natural rocks also have An, mafic
    minerals and excess alumina, their melts are not always saturated with water, and
    some of them are cumulates (Rollinson, 1993, p. 88).

    Args:
        data: DataFrame with the oxides that cipw needs, in numeric columns (wt%):
            SiO2, TiO2, Al2O3, MnO, MgO, CaO, Na2O, K2O, P2O5 and iron. Or a sequence
            of three 1D arrays [Ab, Q, Or] with normative minerals in wt%, in the order
            of the vertices. It is not modified. Negative and infinite values are
            taken as missing, with a warning. Samples with missing values, with
            normative feldspathoids, or without the three minerals, are not plotted.
        fmt: Overrides for 'title', 'vertsize', 'minima' (see qz_ab_or_diagram),
            'groupby', 'marker', 'linestyle', 'ms', 'legend' and 'show' (True by
            default). It is not modified. Samples without a 'groupby' value are in the
            group 'Others'.
        opt: Overrides for the data processing. It is not modified. All except
            'dropna' are only for a DataFrame.
            'iron' (None): oxidation state of iron, as in cipw. None uses the measured
                'FeO' and 'Fe2O3'. With total iron, use a Fe2O3/FeO ratio, a sequence
                of ratios, 'lemaitre_volcanic' or 'lemaitre_plutonic'. It changes
                the normative quartz.
            'minor_as_zero' (False): take TiO2, MnO and P2O5 as zero where missing.
            'granitic' (False): plot only the samples with more than 80 % of ab + or +
                Q in their norm (wt%), those that Tuttle and Bowen (1958) compared
                with the minima. If False, a message says how many have less.
            'dropna' (True): drop samples with missing values.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the plot.

    Raises:
        TypeError: If data is neither a DataFrame nor a three-item sequence.
        ValueError: If a required column is missing or repeated, if the oxidation
            state of iron is necessary or not valid, if 'minima' has an unknown
            system, if 'granitic' is used with arrays, or if the arrays are not 1D or
            have different lengths.
    """
    fmt_default = {"groupby": None, "marker": "o", "linestyle": "", "ms": 6,
                   "legend": True, "show": True}
    opt_default = {"iron": None, "minor_as_zero": False, "granitic": False,
                   "dropna": True}
    fmt = _options("fmt", fmt_default, fmt, ("title", "vertsize", "minima"))
    opt = _options("opt", opt_default, opt)

    groupby = fmt["groupby"]
    is_frame = isinstance(data, pd.DataFrame)
    if is_frame:
        _check_unique(data, [groupby])
        values = _granite_components(data, opt)
    elif isinstance(data, (list, tuple)) and len(data) == 3:
        if opt["granitic"]:
            raise ValueError("opt['granitic'] needs a DataFrame with the oxides")
        values = _arrays_to_frame(_VERTICES, data)
    else:
        raise TypeError("data must be a DataFrame or a sequence [Ab, Q, Or]")

    # Longer than the name of the group column, so they can never be the same
    prefix = groupby if is_frame else "normative"
    columns = [f"{prefix} {name}" for name in _VERTICES]
    plot_data = values.set_axis(columns, axis=1)
    if is_frame and groupby is not None and groupby in data.columns:
        plot_data[groupby] = data[groupby].reset_index(drop=True)

    fmt_diagram = {key: fmt[key] for key in ("title", "vertsize", "minima")
                   if key in fmt}
    ax = qz_ab_or_diagram(fmt=fmt_diagram, ax=ax)
    # The samples of a DataFrame that are not plotted were already reported
    fmt_samples = {key: value for key, value in fmt.items() if key != "minima"}
    ternary(plot_data, columns, fmt={**fmt_samples, "triangle": False, "show": False},
            opt={"dropna": opt["dropna"], "report": not is_frame}, ax=ax)

    if fmt["show"]:
        plt.show()
    return ax


def _set_axis_labels(ax: plt.Axes) -> None:
    """Write the axis labels, with F' as positive numbers below zero."""
    ax.set_xlabel("ANOR = 100 An/(Or + An)")
    ax.set_ylabel("F'  $\\leftarrow$  0  $\\rightarrow$  Q'")
    ax.yaxis.set_major_locator(plt.MultipleLocator(10))
    ax.yaxis.set_major_formatter(lambda value, _: f"{abs(value):g}")


def streckeisen_lemaitre_diagram(fmt: Optional[Dict[str, Any]] = None,
                                 ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the Q'(F')-ANOR fields of Streckeisen and Le Maitre (1979), without data.

    The numbers of the fields are those of the modal QAPF diagram. Their names are in
    STRECKEISEN_LEMAITRE_FIELDS, in this module:

        2 alkali feldspar granite, 3a syenogranite, 3b monzogranite, 4 granodiorite,
        5a tonalite, 5b calcic tonalite;
        6 alkali feldspar syenite, 7 syenite, 8 monzonite, 9 monzodiorite and
        monzogabbro, 10a and 10b diorite and gabbro: with * (Q' = 5-20) they have the
        prefix "quartz", and with ' (F' = 0-10), "foid-bearing";
        11 foid syenite, 12 foid monzosyenite, 13 foid monzodiorite and monzogabbro,
        14a and 14b foid diorite and foid gabbro.

    Args:
        fmt: Overrides for 'title' and 'show' (False by default). It is not modified.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the diagram. The y axis has Q' above zero and F' below, up
        to Q' = 50 and F' = 40, where the lines end. In the coordinates of the Axes, F'
        is negative.
    """
    fmt_default = {"title": "Q'(F')-ANOR (Streckeisen and Le Maitre, 1979)",
                   "show": False}
    fmt = _options("fmt", fmt_default, fmt)

    if ax is None:
        _, ax = plt.subplots(figsize=(7, 6))

    for line in STRECKEISEN_LEMAITRE_LINES:
        ax.plot(*np.array(line, dtype=float).T, color="black", linewidth=1)
    for number, (x, y, _) in STRECKEISEN_LEMAITRE_FIELDS.items():
        ax.text(x, y, number, fontsize=8, color="dimgray", ha="center", va="center")
    ax.set_xlim(0, 100)
    ax.set_ylim(-40, 50)
    ax.set_title(fmt["title"])
    _set_axis_labels(ax)

    if fmt["show"]:
        plt.show()
    return ax


def _anor_components(data: pd.DataFrame, opt: Dict[str, Any]) -> pd.DataFrame:
    """Return ANOR, and Q' or -F', NaN in the samples where they are not defined."""
    norm = _norm(data, opt, "cation")
    orthoclase, anorthite = norm["or"], norm["an"]
    foids = norm["ne"] + norm["lc"] + norm["kp"]
    undefined = orthoclase + anorthite <= 0
    if undefined.any():
        _notify(
            "undefined_anor",
            f"{undefined.sum()} samples out of {len(norm)} have no normative or and "
            "an, so ANOR is not defined, and are not plotted.",
            mask=undefined,
            reason=True,
        )
    x = 100 * anorthite / (orthoclase + anorthite).mask(undefined)
    # A norm never has Q and feldspathoids, so this is Q' or -F'
    y = 100 * (norm["Q"] - foids) / (norm["Q"] + foids + orthoclase + norm["ab"]
                                     + anorthite)
    return pd.DataFrame(dict(zip(_AXES, (x, y)))).mask(undefined)


@_track
def streckeisen_lemaitre(data: Union[pd.DataFrame, Sequence[np.ndarray]],
                         fmt: Optional[Dict[str, Any]] = None,
                         opt: Optional[Dict[str, Any]] = None,
                         ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot rocks on the Q'(F')-ANOR diagram of Streckeisen and Le Maitre (1979).

    The diagram is a normative approximation to the modal QAPF classification:

        ANOR = 100 An/(Or + An)
        Q' = 100 Q/(Q + Or + Ab + An)
        F' = 100 (Ne + Lc + Kp)/(Ne + Lc + Kp + Or + Ab + An)

    They are calculated with the molecular (Barth-Niggli) norm, cipw(units='cation').
    A norm has quartz or feldspathoids, never both, so each sample has one position.
    The rocks of one type are not always in their field, notably tonalites (Rollinson,
    1993, p. 61).

    Args:
        data: DataFrame with the oxides that cipw needs, in numeric columns (wt%):
            SiO2, TiO2, Al2O3, MnO, MgO, CaO, Na2O, K2O, P2O5 and iron. Or a sequence
            of two 1D arrays [ANOR, y] in %, where y is Q', or F' with negative sign.
            It is not modified. Negative and infinite oxides are taken as missing,
            with a warning. Samples with missing oxides, without or and an, or with
            values that are not possible in the arrays, are not plotted.
        fmt: Overrides for 'title', 'groupby', 'marker', 'linestyle', 'ms', 'legend',
            'grid' (False) and 'show' (True by default). It is not modified. Samples
            without a 'groupby' value are in the group 'Others'.
        opt: Overrides for the data processing. It is not modified. 'iron' and
            'minor_as_zero' are only for a DataFrame.
            'iron' (None): oxidation state of iron, as in cipw. None uses the measured
                'FeO' and 'Fe2O3'. With total iron, use a Fe2O3/FeO ratio, a sequence
                of ratios, 'lemaitre_volcanic' or 'lemaitre_plutonic'. It changes
                Q' and F', but ANOR only in rocks with normative leucite.
            'minor_as_zero' (False): take TiO2, MnO and P2O5 as zero where missing.
            'dropna' (True): drop samples with missing values.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the plot. The y axis is extended if any sample has Q' > 50
        or F' > 40, where the fields are not defined.

    Raises:
        TypeError: If data is neither a DataFrame nor a two-item sequence.
        ValueError: If a required column is missing or repeated, if the oxidation
            state of iron is necessary or not valid, or if the arrays are not 1D or
            have different lengths.
    """
    fmt_default = {"groupby": None, "marker": "o", "linestyle": "", "ms": 6,
                   "legend": True, "grid": False, "show": True}
    opt_default = {"iron": None, "minor_as_zero": False, "dropna": True}
    fmt = _options("fmt", fmt_default, fmt, ("title",))
    opt = _options("opt", opt_default, opt)

    groupby = fmt["groupby"]
    is_frame = isinstance(data, pd.DataFrame)
    if is_frame:
        _check_unique(data, [groupby])
        values = _anor_components(data, opt)
    elif isinstance(data, (list, tuple)) and len(data) == 2:
        values = _arrays_to_frame(_AXES, data, signed=_AXES)
        x, y = (values[name] for name in _AXES)
        impossible = ((x < -_ROUNDING) | (x > 100 + _ROUNDING)
                      | (y.abs() > 100 + _ROUNDING))
        if impossible.any():
            _notify(
                "invalid_norm",
                f"{impossible.sum()} samples out of {len(values)} are not plotted: "
                "ANOR must be between 0 and 100, and Q' (F') between -100 and 100.",
                mask=impossible,
                reason=True,
            )
        values = values[~impossible]
    else:
        raise TypeError("data must be a DataFrame or a sequence [ANOR, Q' or -F']")

    # Longer than the name of the group column, so they can never be the same
    prefix = groupby if is_frame else "normative"
    columns = [f"{prefix} {name}" for name in _AXES]
    plot_data = values.set_axis(columns, axis=1)
    _add_groups(plot_data, data, groupby)

    fmt_diagram = {"title": fmt["title"]} if "title" in fmt else None
    ax = streckeisen_lemaitre_diagram(fmt=fmt_diagram, ax=ax)
    # scatter writes its own title and axis labels
    scatter(plot_data, *columns, fmt={**fmt, "title": ax.get_title(), "show": False},
            opt={"dropna": opt["dropna"], "report": not is_frame}, ax=ax)
    _set_axis_labels(ax)

    # Only the samples drawn: with both values
    drawn = plot_data[columns].dropna()[columns[1]].to_numpy(dtype=float)
    if len(drawn) > 0:
        ax.set_ylim(_widen(ax.get_ylim(), drawn))

    if fmt["show"]:
        plt.show()
    return ax
