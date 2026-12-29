"""CMAS projections of basalts and ultramafic rocks from olivine (O'Hara, 1968)."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Union, Optional, Any, Dict, Sequence

from .._messages import _source_columns, _notify, _track
from ._common import _arrays_to_frame, _check_unique, _options
from .trivar import convert_abc_to_xy, ternary, triangle, triangle_boundary
from ..norms import _iron_columns, split_FeOT
from ..parameters import getvalues_molwt
from ..utils import _discard_impossible, _to_float, molar_proportions

# Compositions in moles of (C, M, A, S) = (CaO, MgO, Al2O3, SiO2)
_OLIVINE = (0, 2, 0, 1)
_DIOPSIDE = (1, 1, 0, 2)
_ANORTHITE = (1, 0, 1, 2)
_PYROPE = (0, 3, 1, 3)
_GROSSULAR = (3, 0, 1, 3)

# Vertices (left, top, right) of each projection, and units of the percentages.
#   CS-MS-A: plane and wt% of O'Hara (1968), with the equations and the example of
#     Rollinson (1993, p. 91-92, table 3.8) and the layout of his fig. 3.27 (p. 93).
#   Ne-Di-Qz: the same mass balance with these vertices, in moles of oxides. The program
#     Pingu (Palma and Cortes) has this projection too. The positions are the same in
#     rocks without TiO2 and Fe2O3, which Pingu does not use.
#     Nepheline is CaAl2O4, because the equations convert its Na2O + Al2O3 + 2 SiO2 to
#     2 CaO + 2 Al2O3.
# 'marks' has the minerals inside or on the sides of the triangle: name, composition,
# offset of the name in points, and its alignment.
# 'plane' has the name of the olivine - gabbro plane, its position as a fraction of the
# distance from diopside to plagioclase, its offset in points and its alignment. Most
# basalts plot near plagioclase, so the names are away from it.
_KINDS = {
    "CS-MS-A": {
        "vertices": ((1, 0, 0, 1), (0, 0, 1, 0), (0, 1, 0, 1)), "units": "wt",
        "verts": ("CS", "A", "MS"),
        "title": "CMAS projection from olivine (O'Hara, 1968)",
        "marks": (("Di", _DIOPSIDE, (0, -5), "center", "top"),
                  ("Pl", _ANORTHITE, (12, 24), "left", "bottom"),
                  ("Prp", _PYROPE, (6, 0), "left", "center"),
                  ("Grs", _GROSSULAR, (-6, 0), "right", "center")),
        "plane": ("Olivine-\ngabbro\nplane", 0.35, (-14, 0), "right"),
    },
    "Ne-Di-Qz": {
        "vertices": ((1, 0, 1, 0), _DIOPSIDE, (0, 0, 0, 1)), "units": "mol",
        "verts": ("Ne", "Di", "Qz"),
        "title": "CMAS projection from olivine: Ne-Di-Qz",
        "marks": (("Pl", _ANORTHITE, (0, -5), "center", "top"),),
        "plane": ("Olivine-\ngabbro\nplane", 0.4, (6, 0), "left"),
    },
}

_COMPONENTS = ("C", "M", "A", "S")
_CMAS_OXIDES = ("CaO", "MgO", "Al2O3", "SiO2")
_MAIN_OXIDES = ("SiO2", "Al2O3", "MgO", "CaO", "Na2O", "K2O")
_MINOR_OXIDES = ("TiO2", "MnO", "P2O5")

# Fractions of the sample. Components and coordinates smaller than the first one are
# rounding errors, which can be negative. With less than the second one besides olivine, there is nothing to project
_ROUNDING = 1e-9
_MIN_WITHOUT_OLIVINE = 1e-4


def _check_kind(kind: str) -> None:
    """Raise ValueError if kind is not one of the projections."""
    if not isinstance(kind, str) or kind not in _KINDS:
        raise ValueError(f"Unknown kind '{kind}'. Expected one of: "
                         f"{', '.join(_KINDS)}")


def _clean_rounding(values: pd.DataFrame) -> pd.DataFrame:
    """Replace by zero the values that are only rounding errors of their sample."""
    limit = _ROUNDING * values.abs().sum(axis=1)
    return values.mask(values.abs().lt(limit, axis=0), 0.0)


def _project(moles: Sequence[Sequence[float]], kind: str) -> np.ndarray:
    """
    Solve sample = p olivine + x left + y top + z right.

    Args:
        moles: Samples x (C, M, A, S), in moles.
        kind: Projection, one of _KINDS.

    Returns:
        Array with the columns p, x, y and z, as fractions of the sample in the units
        of the projection. p is negative if olivine must be added to reach the plane.
    """
    weights = np.ones(4)
    if _KINDS[kind]["units"] == "wt":
        molwt = getvalues_molwt()
        weights = np.array([molwt[name] for name in _CMAS_OXIDES])
    phases = np.array([_OLIVINE, *_KINDS[kind]["vertices"]]) * weights
    phases = phases / phases.sum(axis=1, keepdims=True)
    samples = np.asarray(moles, dtype=float) * weights
    total = samples.sum(axis=1, keepdims=True)
    samples = samples / np.where(total > 0, total, np.nan)
    return samples @ np.linalg.inv(phases)


def _cmas_moles(data: pd.DataFrame, opt: Dict[str, Any]) -> pd.DataFrame:
    """
    Return C, M, A and S (moles) with the equations of O'Hara (1968).

    Samples with a missing oxide, also a negative or infinite one, are NaN.
    """
    iron = opt["iron"]
    minor = [name for name in _MINOR_OXIDES
             if not opt["minor_as_zero"] or name in data.columns]
    oxides = [*_MAIN_OXIDES, *minor]
    missing = [name for name in oxides if name not in data.columns]
    if missing:
        raise ValueError(f"Required columns not found: {', '.join(missing)}")
    if iron is None and not {"FeO", "Fe2O3"} <= set(data.columns):
        raise ValueError("The projection needs 'FeO' and 'Fe2O3'. If there is only "
                         "total iron, choose how to divide it, for example with "
                         "opt={'iron': 'lemaitre_volcanic'} or, with all the iron as "
                         "FeO, opt={'iron': 0} (see split_FeOT)")
    if iron is None:
        oxides += ["Fe2O3", "FeO"]
    # With those of split_FeOT, so that there is only one warning
    used = [] if iron is None else _iron_columns(data, iron)
    used = list(dict.fromkeys([*oxides, *used]))
    _check_unique(data, used)
    _source_columns(used)
    amounts = _discard_impossible(_to_float(data[used]))
    values = amounts[oxides].reset_index(drop=True)
    if opt["minor_as_zero"]:
        values[minor] = values[minor].fillna(0)
        values = values.assign(**{name: 0.0 for name in _MINOR_OXIDES
                                  if name not in minor})
    if iron is not None:
        values = values.join(split_FeOT(amounts, iron).reset_index(drop=True))
    else:
        missing_iron = values[["FeO", "Fe2O3"]].isna()
        no_iron = missing_iron.any(axis=1).sum()
        if no_iron > 0:
            _notify(
                "missing_iron",
                f"{no_iron} samples out of {len(values)} lack FeO or Fe2O3. To use "
                "their total iron ('FeOT'), choose how to divide it with "
                "opt['iron'].",
                mask=missing_iron,
            )

    n = molar_proportions(values)
    alkalis = n["Na2O"] + n["K2O"]
    # 10/3 is the CaO of apatite; Rollinson rounds it to 3.33
    moles = pd.DataFrame({
        "C": n["CaO"] - 10 / 3 * n["P2O5"] + 2 * alkalis,
        "M": n["FeO"] + n["MnO"] + n["MgO"] - n["TiO2"],
        "A": n["Al2O3"] + n["Fe2O3"] + alkalis + n["TiO2"],
        "S": n["SiO2"] - 2 * alkalis,
    })
    return moles.mask(n.isna().any(axis=1) | (n.sum(axis=1) <= 0))


def _plot_values(moles: pd.DataFrame, kind: str) -> pd.DataFrame:
    """
    Project the samples, and return the left, top and right components.

    Samples not to be plotted are NaN. Prints how many there are, and why.
    """
    total = len(moles)
    invalid = moles.isna().any(axis=1)
    # Subtracting the CaO of apatite, for example, can give -3e-17 instead of zero
    moles = _clean_rounding(moles)
    values = pd.DataFrame(_project(moles.to_numpy(), kind)[:, 1:], index=moles.index)
    values = values.mask(values.abs() < _ROUNDING, 0.0)
    only_olivine = ~invalid & (values.abs().sum(axis=1) < _MIN_WITHOUT_OLIVINE)
    # A sample with a negative C, M, A or S is outside of the tetrahedron
    outside = ~invalid & ~only_olivine & ((values < 0) | (
        moles.set_axis(range(4), axis=1) < 0)).any(axis=1)

    if invalid.any():
        _notify(
            "invalid_projection",
            f"{invalid.sum()} samples out of {total} cannot be projected due to "
            "missing values, or only zeros.",
            mask=invalid,
            reason=True,
        )
    if only_olivine.any():
        _notify(
            "only_olivine",
            f"{only_olivine.sum()} samples out of {total} have only olivine, which "
            "is the point of projection, and are not plotted.",
            mask=only_olivine,
            reason=True,
        )
    if outside.any():
        _notify(
            "outside_triangle",
            f"{outside.sum()} samples out of {total} plot outside the triangle, with "
            "negative components, and are not shown.",
            mask=outside,
            reason=True,
        )
    return values.mask(invalid | only_olivine | outside)


def cmas_diagram(kind: str = "CS-MS-A", fmt: Optional[Dict[str, Any]] = None,
                 ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the triangle of a CMAS projection from olivine, without data.

    The small dots are the ideal minerals: Di (diopside), Pl (plagioclase, projected
    as anorthite), Prp (pyrope) and Grs (grossular). The dashed line from Di to Pl is
    the olivine - gabbro plane, which contains olivine, diopside and plagioclase. It
    separates the compositions with normative nepheline (on the side of CS or Ne) from
    those with normative hypersthene (on the side of MS or Qz). Magnetite, equivalent
    to spinel (MgAl2O4), and ilmenite, equivalent to Al2O3, move the samples slightly to
    the side of nepheline, so rocks with little hypersthene can plot there. All the positions are calculated from the mineral formulas.

    The phase boundaries of the experiments are not drawn. Rollinson (1993, fig. 3.27)
    shows some of them, but their coordinates are not listed.

    Args:
        kind: Plane of the projection:
            'CS-MS-A': CaSiO3 (left), Al2O3 (top) and MgSiO3 (right), in wt%, as in
                O'Hara (1968) and Rollinson (1993).
            'Ne-Di-Qz': CaAl2O4, equivalent to nepheline (left), diopside (top) and
                SiO2 (right), in moles of oxides, as in the program Pingu. Enstatite
                is projected on Qz.
        fmt: Overrides for 'title', 'vertsize' (font size of the vertices, 12) and
            'show' (False by default). It is not modified.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the diagram.

    Raises:
        ValueError: If kind is unknown.
    """
    _check_kind(kind)
    options = _KINDS[kind]
    fmt_default = {"title": options["title"], "vertsize": 12, "show": False}
    fmt = _options("fmt", fmt_default, fmt)

    if ax is None:
        _, ax = plt.subplots(figsize=(7, 6))

    triangle(fmt={"title": fmt["title"], "verts": options["verts"],
                  "vertsize": fmt["vertsize"], "show": False}, ax=ax)

    # The projection of a mineral on a side of the triangle can be a tiny negative
    ends = np.clip(_project([_DIOPSIDE, _ANORTHITE], kind)[:, 1:], 0, None)
    triangle_boundary(ends, fmt={"fmt_plt": {"linestyle": "--"}}, ax=ax)
    start, end = np.column_stack(convert_abc_to_xy(*ends.T))
    name, fraction, offset, ha = options["plane"]
    ax.annotate(name, start + fraction * (end - start), xytext=offset,
                textcoords="offset points", fontsize=7, ha=ha, va="center")

    for name, composition, offset, ha, va in options["marks"]:
        point = np.clip(_project([composition], kind)[0, 1:], 0, None)
        x, y = convert_abc_to_xy(*point)
        ax.plot([x], [y], marker=".", linestyle="", color="black")
        # A line joins the names that are far from their minerals
        arrow = {"arrowstyle": "-", "linewidth": 0.6} if max(offset) > 10 else None
        ax.annotate(name, (x, y), xytext=offset, textcoords="offset points",
                    fontsize=9, ha=ha, va=va, arrowprops=arrow)

    if fmt["show"]:
        plt.show()
    return ax


@_track
def cmas(data: Union[pd.DataFrame, Sequence[np.ndarray]], kind: str = "CS-MS-A",
         fmt: Optional[Dict[str, Any]] = None,
         opt: Optional[Dict[str, Any]] = None,
         ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot rocks on a CMAS projection from olivine (O'Hara, 1968).

    The oxides are first reduced to four components, in moles (Rollinson, 1993, p. 91):

        C = CaO - 10/3 P2O5 + 2 (Na2O + K2O)
        M = FeO + MnO + MgO - TiO2
        A = Al2O3 + Fe2O3 + Na2O + K2O + TiO2
        S = SiO2 - 2 (Na2O + K2O)

    The original equations also add NiO to M and Cr2O3 to A. They are not used here.
    Then, olivine (Mg2SiO4) is added or subtracted until the composition is on the
    plane of the diagram, by solving

        CMAS + p olivine = x left + y top + z right

    and x, y and z are normalized to 100 %. With 'CS-MS-A' the balance is in wt%, and
    with 'Ne-Di-Qz' in moles of oxides. Pingu does not use TiO2 and Fe2O3, so its
    points are different in rocks that have them.

    The projection is useful only for magmas that coexist with olivine.

    Args:
        data: DataFrame with the numeric columns SiO2, TiO2, Al2O3, MnO, MgO, CaO,
            Na2O, K2O, P2O5 and iron (wt%). Or a sequence of four 1D arrays
            [C, M, A, S] in wt%, that is, the moles of the equations multiplied by the
            molecular weights of CaO, MgO, Al2O3 and SiO2. It is not modified. The
            analyses are not normalized to 100 wt%, because the total does not change
            the result. Negative and infinite values are taken as missing, with a
            warning. Samples with missing values, and those that plot outside the
            triangle, are not plotted.
        kind: 'CS-MS-A' or 'Ne-Di-Qz' (see cmas_diagram). Rocks with A > C in moles,
            such as most andesites and dacites, are outside of 'Ne-Di-Qz'.
        fmt: Overrides for 'title', 'vertsize', 'groupby', 'marker', 'linestyle', 'ms',
            'legend' and 'show' (True by default). It is not modified. Samples without a
            'groupby' value are in the group 'Others'.
        opt: Overrides for the data processing. It is not modified. 'iron' and
            'minor_as_zero' are only for a DataFrame.
            'iron' (None): oxidation state of iron, which changes M and A. None uses
                the measured 'FeO' and 'Fe2O3'. With total iron, use a Fe2O3/FeO
                ratio (0 for all the iron as FeO), a sequence of ratios,
                'lemaitre_volcanic' or 'lemaitre_plutonic', as in split_FeOT.
            'minor_as_zero' (False): take TiO2, MnO and P2O5 as zero where missing.
            'dropna' (True): drop the samples that cannot be plotted. If False, they
                are kept as NaN, which Matplotlib does not draw.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the plot.

    Raises:
        TypeError: If data is neither a DataFrame nor a four-item sequence.
        ValueError: If kind is unknown, if a required column is missing or repeated,
            if the oxidation state of iron is necessary or not valid, or if the arrays
            are not 1D or have different lengths.
    """
    fmt_default = {"groupby": None, "marker": "o", "linestyle": "", "ms": 6,
                   "legend": True, "show": True}
    opt_default = {"iron": None, "minor_as_zero": False, "dropna": True}
    fmt = _options("fmt", fmt_default, fmt, ("title", "vertsize"))
    opt = _options("opt", opt_default, opt)

    _check_kind(kind)
    groupby = fmt["groupby"]
    is_frame = isinstance(data, pd.DataFrame)
    if is_frame:
        _check_unique(data, [groupby])
        moles = _cmas_moles(data, opt)
    elif isinstance(data, (list, tuple)) and len(data) == 4:
        weights = _arrays_to_frame(_COMPONENTS, data, rounding=_ROUNDING)
        moles = molar_proportions(weights.set_axis(list(_CMAS_OXIDES), axis=1))
        moles = moles.mask(moles.isna().any(axis=1) | (moles.sum(axis=1) <= 0))
    else:
        raise TypeError("data must be a DataFrame or a sequence [C, M, A, S]")

    plot_data = _plot_values(moles, kind)
    # Longer than the name of the group column, so they can never be the same
    columns = [f"{groupby} {name}" for name in _KINDS[kind]["verts"]]
    plot_data.columns = columns
    if is_frame and groupby is not None and groupby in data.columns:
        plot_data[groupby] = data[groupby].reset_index(drop=True)

    fmt_diagram = {key: fmt[key] for key in ("title", "vertsize") if key in fmt}
    ax = cmas_diagram(kind, fmt=fmt_diagram, ax=ax)
    ternary(plot_data, columns, fmt={**fmt, "triangle": False, "show": False},
            opt={"dropna": opt["dropna"], "report": False}, ax=ax)

    if fmt["show"]:
        plt.show()
    return ax
