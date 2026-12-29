"""Ternary diagrams of thermal waters: Cl-SO4-HCO3, Cl-Li-B and Na-K-Mg."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import re
from typing import Any, Dict, Optional, Sequence, Tuple, Union

from .._messages import _collecting, _notify, _track
from ._common import _check_unique, _options
from .trivar import (_align_names, convert_abc_to_xy, ternary, triangle,
                     triangle_boundary)
from ..parameters import getvalues_ions
from ..preproc import _parse_geochem_value
from ..water import (_MATURITY, _check_choice, _positive_na_k_mg, _read_water,
                     na_k_mg_equilibrium)

# Names of the vertices, always left, top and right
_ANION_VERTS = ("SO$_4$", "Cl", "HCO$_3$")
_CONSERVATIVE_VERTS = ("Li", "Cl/100", "B/4")
_CATION_VERTS = ("K/100", "Na/1000", "Mg$^{1/2}$")

# Qualitative names of Cl-SO4-HCO3, with the center of each text (left, top, right) and
# its rotation. The sources that were read (Powell and Cumming, 2010, fig. 1;
# UNU-GTP report 1999-07, fig. 5) do not give coordinates of the fields: these places
# only say to which vertex or side each name belongs
_ANION_LABELS = (
    ((10, 72, 18), "Mature\nwaters", 0),
    ((49, 42, 9), "Volcanic waters", 60),
    ((73, 11, 16), "Steam-heated\nwaters", 0),
    ((12, 11, 77), "Peripheral\nwaters", 0),
)

# Over this pH, CO3 is more than about 5 % of HCO3 in moles (dilute water at 25 deg C,
# pK2 = 10.33), and an alkalinity has more HCO3 than the carbon of the water
_PH_CARBONATE = 9
# Names such as 'pH', 'pH_lab' and 'pH (field)', and not 'Phase'
_PH_NAME = re.compile(r"ph([\s_(.-].*)?", re.IGNORECASE)

# The range of temperatures is only a graphical choice
_EQUILIBRIUM_RANGE = (60, 340)
_TEMPERATURES = tuple(range(80, 341, 20))
_MI_LIMIT = 2.0
_CATION_LABELS = (
    ((44, 12, 44), "Immature waters", 0),
    ((31, 32, 37), "Partial equilibrium", 0),
    ((15, 69, 16), "Full\nequilibrium (°C)", 0),
)

_MI_LABEL = ((15.5, 24, 60.5), f"MI = {_MI_LIMIT}", 0)

_TRACE_UNITS = {"mg/L": 1, "ug/L": 0.001}

_FMT_DEFAULT = {"groupby": None, "marker": "o", "linestyle": "", "ms": 6,
                "legend": True, "show": True}
_OPT_DEFAULT = {"censored": "half", "dropna": True, "report": True}

WaterData = Union[pd.DataFrame, Sequence[np.ndarray]]


def _draw_triangle(fmt: Dict[str, Any], ax: Optional[plt.Axes]) -> plt.Axes:
    """Draw the triangle, its title and the names of the vertices."""
    if ax is None:
        _, ax = plt.subplots(figsize=(7, 6))
    triangle(fmt={key: fmt[key] for key in ("title", "verts", "vertsize")}, ax=ax)
    if fmt["verts"] is not None:
        _align_names(ax)
    return ax


def _write_labels(ax: plt.Axes, labels: Sequence[Tuple], size: float) -> None:
    """Write the names of the zones, under the samples."""
    for place, name, rotation in labels:
        x, y = convert_abc_to_xy(*place)
        ax.text(x, y, name, fontsize=size, color="0.45", style="italic", ha="center",
                va="center", rotation=rotation, zorder=1.5)


def _check_groupby(data: WaterData, groupby: Any, used: Sequence[str]) -> None:
    """Raise a ValueError if the column of the groups is repeated, or is plotted."""
    if groupby in used:
        raise ValueError(f"fmt['groupby'] cannot be '{groupby}': it is an axis of "
                         "the diagram. Use another column to group the samples.")
    if isinstance(data, pd.DataFrame):
        _check_unique(data, [groupby])


def _plot_samples(data: WaterData, vertices: pd.DataFrame, factors: Sequence[float],
                  fmt: Dict[str, Any], opt: Dict[str, Any], ax: plt.Axes) -> plt.Axes:
    """
    Plot the samples on a template, and show the figure if it was requested.

    Args:
        data: As given by the user, for the groups.
        vertices: Left, top and right components, with a row for each sample of data,
            and NaN in the samples that are not plotted. They were already reported.
        factors: Numbers that multiply the three components.
        fmt, opt: Complete options of the diagram.
        ax: Axes with the template.
    """
    columns = list(vertices.columns)
    groupby = fmt["groupby"]
    if isinstance(data, pd.DataFrame) and groupby is not None and (
        groupby in data.columns
    ):
        vertices = vertices.copy()
        vertices[groupby] = data[groupby].reset_index(drop=True)
    keys = ("groupby", "marker", "linestyle", "ms", "legend")
    ternary(vertices, columns,
            fmt={**{key: fmt[key] for key in keys}, "triangle": False, "show": False},
            opt={"factors": factors, "dropna": opt["dropna"], "report": False}, ax=ax)
    if fmt["show"]:
        plt.show()
    return ax


def _mask_only_zeros(vertices: pd.DataFrame, report: bool) -> pd.DataFrame:
    """Return the samples in which everything is zero as NaN, and report them."""
    empty = (vertices == 0).all(axis=1)
    if empty.any() and (report or _collecting()):
        _notify(
            "zero_total",
            f"{empty.sum()} samples out of {len(vertices)} have only zeros and are "
            "not plotted.",
            mask=empty,
            reason=True,
            emit=report,
        )
    return vertices.mask(empty)


# --- Cl-SO4-HCO3

def cl_so4_hco3_diagram(fmt: Optional[Dict[str, Any]] = None,
                        ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the triangle Cl-SO4-HCO3 for thermal waters, without samples.

    The vertices are SO4 (left), Cl (top) and HCO3 (right), in % of the mass. The
    diagram is usually attributed to Giggenbach (1991).

    The names of the types of water are qualitative: they only say to which vertex or
    side each type is close. No limits are drawn, because the sources that were read do
    not give their coordinates.

    Args:
        fmt: Overrides for these keys. It is not modified.
            'title': title of the diagram ("Cl-SO4-HCO3 diagram").
            'verts': names of the left, top and right vertices.
            'vertsize': font size of the names of the vertices (12). The names of the
                types of water are smaller.
            'labels': write the names of the types of water (True).
            'show': call plt.show() at the end (False).
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the diagram.
    """
    fmt_default = {"title": "Cl-SO$_4$-HCO$_3$ diagram", "verts": _ANION_VERTS,
                   "vertsize": 12, "labels": True, "show": False}
    fmt = _options("fmt", fmt_default, fmt)
    ax = _draw_triangle(fmt, ax)
    if fmt["labels"]:
        _write_labels(ax, _ANION_LABELS, 0.75 * fmt["vertsize"])
    if fmt["show"]:
        plt.show()
    return ax


def _warn_alkalinity(data: WaterData, values: pd.DataFrame, emit: bool = True) -> None:
    """
    Print a warning if HCO3 can be an alkalinity with much CO3 in it, by the pH.

    Args:
        data: As given by the user. Only a DataFrame can have columns of pH.
        values: 'HCO3', and 'CO3' if it exists, as _read_water returns them.
    """
    if not isinstance(data, pd.DataFrame):
        return
    high = np.zeros(len(data), dtype=bool)
    for i, name in enumerate(data.columns):
        if isinstance(name, str) and _PH_NAME.fullmatch(name.strip()):
            pH = np.array([_parse_geochem_value(item) for item in data.iloc[:, i]],
                          dtype=float)
            high |= (pH > _PH_CARBONATE) & (pH <= 14)
    suspicious = high & (values["HCO3"] > 0).to_numpy()
    if "CO3" in values.columns:
        suspicious &= values["CO3"].isna().to_numpy()
    if suspicious.any():
        _notify(
            "alkalinity",
            f"Warning: {suspicious.sum()} samples have a pH over {_PH_CARBONATE} and "
            "no CO3. If their HCO3 is the total alkalinity, it is larger than the "
            "carbon as HCO3 (up to twice), and they plot too close to HCO3. Use "
            "HCO3 and CO3 measured or calculated by speciation.",
            mask=suspicious,
            emit=emit,
        )


@_track
def cl_so4_hco3(data: WaterData, fmt: Optional[Dict[str, Any]] = None,
                opt: Optional[Dict[str, Any]] = None,
                ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot thermal waters on the triangle Cl-SO4-HCO3.

    Args:
        data: DataFrame with the columns 'Cl', 'SO4' and 'HCO3', and 'CO3' if it was
            measured, or a sequence of 1D arrays in this order, which is not that of the
            vertices. It is not modified. The values are concentrations in mass, mg/L or
            mg/kg, and not meq/L. The density does not change the proportions.
            CO3 is converted to the HCO3 with the same carbon, CO3 * 61.016 / 60.008,
            and added to HCO3. It is a choice of this function, since the treatment in
            the original diagram was not checked.
            With 'CO3', 'HCO3' must be bicarbonate, measured or calculated by
            speciation, and not the alkalinity, which already includes CO3.
            Without 'CO3', 'HCO3' can be the total alkalinity as HCO3 only as an
            approximation, if CO3 and the other species of ion_balance are negligible:
            the alkalinity counts each CO3 twice (two equivalents), and here it has to
            be counted once (one carbon). A warning counts the samples without CO3 with
            a pH over 9, if data has a column such as 'pH' or 'pH_lab'. With arrays, or
            without pH, it cannot be checked.
            Negative and infinite values are taken as missing, with a warning. Samples
            without one of the three anions, or with an unreadable text, are never
            plotted: a missing anion is not zero. A zero is plotted as it is.
        fmt: Overrides for these keys. It is not modified.
            'title', 'verts', 'vertsize', 'labels': as in cl_so4_hco3_diagram.
            'groupby': column used to color the samples by group (None). Those without a
                group are in 'Others', in gray.
            'marker', 'linestyle', 'ms': symbols of the samples ("o", "", 6).
            'legend': add a legend when using groupby (True).
            'show': call plt.show() at the end (True).
        opt: Overrides for these keys. It is not modified.
            'censored': 'half' (default) takes the text '<x' as x/2, as preproc;
                'missing' takes it as missing.
            'dropna': leave out the samples that cannot be plotted (True). With False
                they are gaps in a line that joins the samples.
            'report': print the messages about the samples (True). Negative and
                infinite concentrations are always reported.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the plot.

    Raises:
        TypeError: If data is neither a DataFrame nor a sequence of three or four
            arrays.
        ValueError: If a column used is missing or repeated, if fmt['groupby'] is one of
            the components, if the arrays are not 1D or have different lengths, if there
            are booleans, dates or complex numbers, or if an option is not valid.
    """
    template = ("title", "verts", "vertsize", "labels")
    fmt = _options("fmt", _FMT_DEFAULT, fmt, template)
    opt = _options("opt", _OPT_DEFAULT, opt)
    _check_groupby(data, fmt["groupby"], ("Cl", "SO4", "HCO3", "CO3"))

    values = _read_water(data, ("Cl", "SO4", "HCO3"), ("CO3",), opt["censored"],
                         "plotted", opt["report"])
    fmt_diagram = {key: fmt[key] for key in template if key in fmt}
    if "CO3" in values.columns:
        ions = getvalues_ions()
        same_carbon = ions["HCO3"][0] / ions["CO3"][0]
        # _read_water has already reported the samples without CO3
        values["HCO3"] += values["CO3"].fillna(0) * same_carbon
        fmt_diagram.setdefault("verts", (*_ANION_VERTS[:2], "HCO$_3$ + CO$_3$"))
    if (opt["report"] or _collecting()):
        _warn_alkalinity(data, values, emit=opt["report"])
    vertices = _mask_only_zeros(values[["SO4", "Cl", "HCO3"]], opt["report"])
    ax = cl_so4_hco3_diagram(fmt=fmt_diagram, ax=ax)
    return _plot_samples(data, vertices, (1, 1, 1), fmt, opt, ax)


# --- Cl-Li-B

def cl_li_b_diagram(fmt: Optional[Dict[str, Any]] = None,
                    ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the triangle Cl-Li-B for thermal waters, without samples.

    The vertices are Li (left), Cl/100 (top) and B/4 (right), in % of the mass after
    dividing. The diagram is usually attributed to Giggenbach (1991). It has no fields,
    nor points of rocks: the sources that were read do not give their coordinates.

    Args:
        fmt: Overrides for these keys. It is not modified.
            'title': title of the diagram ("Cl-Li-B diagram").
            'verts': names of the left, top and right vertices.
            'vertsize': font size of the names of the vertices (12).
            'show': call plt.show() at the end (False).
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the diagram.
    """
    fmt_default = {"title": "Cl-Li-B diagram", "verts": _CONSERVATIVE_VERTS,
                   "vertsize": 12, "show": False}
    fmt = _options("fmt", fmt_default, fmt)
    ax = _draw_triangle(fmt, ax)
    if fmt["show"]:
        plt.show()
    return ax


@_track
def cl_li_b(data: WaterData, fmt: Optional[Dict[str, Any]] = None,
            opt: Optional[Dict[str, Any]] = None,
            ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot thermal waters on the triangle Cl/100 - Li - B/4.

    Args:
        data: DataFrame with the columns 'Cl', 'Li' and 'B', or a sequence of three 1D
            arrays in this order, which is not that of the vertices. It is not modified.
            The factors of the vertices are applied here. The values are in mg/L (or
            mg/kg: the density does not change the proportions). Many tables have Li and
            B in ug/L (ppb): use opt['trace_units'].
            Negative and infinite values are taken as missing, with a warning. Samples
            without one of the three, or with an unreadable text, are never plotted: a
            missing component is not zero. A zero is plotted as it is.
        fmt: Overrides for these keys. It is not modified.
            'title', 'verts', 'vertsize': as in cl_li_b_diagram.
            'groupby': column used to color the samples by group (None). Those without a
                group are in 'Others', in gray.
            'marker', 'linestyle', 'ms': symbols of the samples ("o", "", 6).
            'legend': add a legend when using groupby (True).
            'show': call plt.show() at the end (True).
        opt: Overrides for these keys. It is not modified.
            'trace_units': units of Li and B, 'mg/L' (default) or 'ug/L'. Cl is always
                in mg/L. A warning counts the samples with more Li or B than Cl. It
                can come from wrong units, but some waters poor in Cl are so.
            'censored': 'half' (default) takes the text '<x' as x/2, as preproc;
                'missing' takes it as missing.
            'dropna': leave out the samples that cannot be plotted (True). With False
                they are gaps in a line that joins the samples.
            'report': print the messages about the samples (True). Negative and
                infinite concentrations are always reported.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the plot.

    Raises:
        TypeError: If data is neither a DataFrame nor a sequence of three arrays.
        ValueError: As in cl_so4_hco3.
    """
    template = ("title", "verts", "vertsize")
    fmt = _options("fmt", _FMT_DEFAULT, fmt, template)
    opt = _options("opt", {"trace_units": "mg/L", **_OPT_DEFAULT}, opt)
    _check_choice("trace_units", opt["trace_units"], tuple(_TRACE_UNITS))
    _check_groupby(data, fmt["groupby"], ("Cl", "Li", "B"))

    values = _read_water(data, ("Cl", "Li", "B"), (), opt["censored"], "plotted",
                         opt["report"])
    values[["Li", "B"]] *= _TRACE_UNITS[opt["trace_units"]]
    strange = (values[["Li", "B"]].max(axis=1) > values["Cl"]).sum()
    if strange and (opt["report"] or _collecting()):
        _notify(
            "trace_units",
            f"Warning: Li or B is larger than Cl in {strange} samples. It can be "
            "real in waters poor in Cl, or come from wrong units: check them in the "
            f"source. Li and B were read in {opt['trace_units']} "
            "(opt['trace_units']), and Cl in mg/L.",
            mask=values[["Li", "B"]].max(axis=1) > values["Cl"],
            emit=opt["report"],
        )
    vertices = _mask_only_zeros(values[["Li", "Cl", "B"]], opt["report"])
    ax = cl_li_b_diagram(fmt={key: fmt[key] for key in template if key in fmt}, ax=ax)
    return _plot_samples(data, vertices, (1, 1 / 100, 1 / 4), fmt, opt, ax)


# --- Na-K-Mg

def _maturity_curve(index: float) -> np.ndarray:
    """Return the points (K/100, Na/1000, sqrt(Mg)) of the waters with this MI."""
    # With K = 1 and y = K/sqrt(Mg): log(Na) = MI - 0.315 * log(y**2)
    y = np.logspace(-6, 7, 400)
    sodium = 10 ** index * y ** (-2 * _MATURITY)
    return np.column_stack([np.full(len(y), 1 / 100), sodium / 1000, 1 / y])


def _draw_isotherms(ax: plt.Axes, equilibrium: np.ndarray) -> None:
    """Draw the two constant-ratio lines through each full equilibrium point."""
    for k, na, mg in equilibrium:
        # K/Na is fixed along lines from Mg; K/sqrt(Mg) along lines from Na.
        triangle_boundary([(0, 0, 1), (k, na, 0)], ax=ax,
                          fmt={"fmt_plt": {"color": "tab:blue", "linestyle": ":",
                                           "linewidth": 0.8, "alpha": 0.65,
                                           "zorder": 1}})
        triangle_boundary([(0, 1, 0), (k, 0, mg)], ax=ax,
                          fmt={"fmt_plt": {"color": "tab:orange", "linestyle": "-.",
                                           "linewidth": 0.8, "alpha": 0.8,
                                           "zorder": 1}})


def na_k_mg_diagram(fmt: Optional[Dict[str, Any]] = None,
                    ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the triangle Na-K-Mg of Giggenbach (1988), without samples.

    The vertices are K/100 (left), Na/1000 (top) and the square root of Mg (right), with
    mg/kg. The curves and optional isotherms are calculated from Giggenbach (1988):

    - solid: full equilibrium, where the K-Na and K-Mg temperatures are the same
      (eqs. 24 and 25, p. 2761), from 60 to 340 deg C;
    - dashed: maturity index of 2.0 (eq. 28, p. 2761), a rough guideline between
      immature and partially equilibrated waters (p. 2763);
    - optional: blue dotted K-Na and orange dash-dot K-Mg isotherms, as in Fig. 9
      (p. 2758), crossing at their common temperature on the full equilibrium curve.

    Args:
        fmt: Overrides for these keys. It is not modified.
            'title': title of the diagram ("Na-K-Mg diagram (Giggenbach, 1988)").
            'verts': names of the left, top and right vertices.
            'vertsize': font size of the names of the vertices (12). The other texts are
                smaller.
            'temperatures': deg C of the marks on the curve of full equilibrium, from 60
                to 340 (80, 100, ..., 340). None draws no marks or isotherms.
            'isotherms': draw both families at each of 'temperatures' (False).
            'labels': write the names of the zones and of the curves (True).
            'show': call plt.show() at the end (False).
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the diagram.

    Raises:
        ValueError: If a temperature is not between 60 and 340.
    """
    fmt_default = {"title": "Na-K-Mg diagram (Giggenbach, 1988)",
                   "verts": _CATION_VERTS, "vertsize": 12,
                   "temperatures": _TEMPERATURES, "isotherms": False,
                   "labels": True, "show": False}
    fmt = _options("fmt", fmt_default, fmt)
    size = fmt["vertsize"]
    low, high = _EQUILIBRIUM_RANGE
    marks = np.atleast_1d([] if fmt["temperatures"] is None else fmt["temperatures"])
    if not all(low <= mark <= high for mark in marks):
        raise ValueError(f"fmt['temperatures'] must be between {low} and {high} deg C, "
                         f"the ends of the curve, not {fmt['temperatures']!r}")

    ax = _draw_triangle(fmt, ax)
    curve = na_k_mg_equilibrium(np.linspace(low, high, 141)).to_numpy()
    triangle_boundary(curve, ax=ax)
    triangle_boundary(_maturity_curve(_MI_LIMIT), ax=ax,
                      fmt={"fmt_plt": {"linestyle": "--"}})
    if len(marks):
        equilibrium = na_k_mg_equilibrium(marks).to_numpy()
        if fmt["isotherms"]:
            _draw_isotherms(ax, equilibrium)
        x, y = convert_abc_to_xy(*equilibrium.T)
        ax.plot(x, y, marker="o", linestyle="", ms=3, color="black", zorder=1.8)
        for mark, x_mark, y_mark in zip(marks, x, y):
            # Under the curve, toward the middle of the base: over it, the numbers of
            # the high temperatures would be on the side of the triangle
            direction = np.array([0.5 - x_mark, 0.1 - y_mark])
            ax.annotate(f"{mark:g}", (x_mark, y_mark), textcoords="offset points",
                        xytext=size * np.array([1, 0.8]) * direction
                        / np.hypot(*direction),
                        fontsize=0.6 * size, ha="center", va="center", zorder=1.8)
    if fmt["labels"]:
        _write_labels(ax, (*_CATION_LABELS, _MI_LABEL), 0.75 * size)
    if fmt["show"]:
        plt.show()
    return ax


@_track
def na_k_mg(data: WaterData, fmt: Optional[Dict[str, Any]] = None,
            opt: Optional[Dict[str, Any]] = None,
            ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot thermal waters on the triangle Na-K-Mg of Giggenbach (1988).

    It is for waters with a pH near neutral. In acid, very dilute or mixed waters, the
    position and the temperatures can have no meaning. Nothing of this is checked here.
    Use geothermometers and maturity_index to have the numbers.

    Args:
        data: DataFrame with the columns 'Na', 'K' and 'Mg', or a sequence of three 1D
            arrays in this order, which is not that of the vertices. It is not modified.
            The factors and the square root are applied here. The values are in mg/L,
            which is practically mg/kg in dilute waters. In brines, divide mg/L by the
            density (kg/L): the square root changes the proportions.
            Negative and infinite values are taken as missing, with a warning. Samples
            without one of the three, or with an unreadable text, are never plotted.
            Those with a zero are not plotted either: it is
            usually a value below the detection limit, and Mg = 0 would put the sample
            on the side of the waters in equilibrium. Write '<limit' if you know it.
        fmt: Overrides for these keys. It is not modified.
            'title', 'verts', 'vertsize', 'temperatures', 'labels', 'isotherms': as in
                na_k_mg_diagram. Isotherms are off by default.
            'groupby': column used to color the samples by group (None). Those without a
                group are in 'Others', in gray.
            'marker', 'linestyle', 'ms': symbols of the samples ("o", "", 6).
            'legend': add a legend when using groupby (True).
            'show': call plt.show() at the end (True).
        opt: Overrides for these keys. It is not modified.
            'censored': 'half' (default) takes the text '<x' as x/2, as preproc;
                'missing' takes it as missing.
            'dropna': leave out the samples that cannot be plotted (True). With False
                they are gaps in a line that joins the samples.
            'report': print the messages about the samples (True). Negative and
                infinite concentrations are always reported.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the plot.

    Raises:
        TypeError: If data is neither a DataFrame nor a sequence of three arrays.
        ValueError: As in cl_so4_hco3, or if a temperature is not valid.
    """
    template = ("title", "verts", "vertsize", "temperatures", "labels", "isotherms")
    fmt = _options("fmt", _FMT_DEFAULT, fmt, template)
    opt = _options("opt", _OPT_DEFAULT, opt)
    _check_groupby(data, fmt["groupby"], ("Na", "K", "Mg", "sqrt(Mg)"))

    values = _read_water(data, ("Na", "K", "Mg"), (), opt["censored"], "plotted",
                         opt["report"])
    values = _positive_na_k_mg(values, "are not plotted" if opt["report"] else "")
    vertices = values[["K", "Na"]].assign(**{"sqrt(Mg)": np.sqrt(values["Mg"])})
    ax = na_k_mg_diagram(fmt={key: fmt[key] for key in template if key in fmt}, ax=ax)
    return _plot_samples(data, vertices, (1 / 100, 1 / 1000, 1), fmt, opt, ax)
