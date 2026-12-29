"""Normative basalt tetrahedron Ne-Di-Ol-Qz of Yoder and Tilley (1962)."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from typing import Union, Optional, Any, Dict, Sequence

from .._messages import _notify, _samples, _track
from ._common import (_arrays_to_frame, _check_unique, _group_legend, _options,
                      _read_amounts, _report_ungrouped, _set_group_label, _split_groups)
from .scatter import scatter
from ..norms import cipw
from ..parameters import getvalues_molwt

_KINDS = ("3D", "2D")
_VERTICES = ("Ne", "Di", "Ol", "Qz")

# Normative minerals of the diagram, in the order of the arrays. 'ne' includes the other
# feldspathoids and 'pl' is ab + an
_MINERALS = ("ne", "pl", "di", "hy", "ol", "Q")

# Regular tetrahedron with sides of length 1 and Di on top, as in Rollinson (1993,
# fig. 3.26a, p. 91). Rows: Ne, Di, Ol, Qz
_TETRAHEDRON = np.array([
    [0, np.sqrt(3) / 2, 0],
    [0.5, np.sqrt(3) / 3, np.sqrt(2 / 3)],
    [0.5, 0, 0],
    [1, np.sqrt(3) / 2, 0],
])

# Triangles Ne-Ol-Di, Ol-Di-Hy and Di-Hy-Q of Thompson (1984), with the layout of
# Rollinson (1993, fig. 3.7, p. 59). Plagioclase is not used
_HEIGHT = np.sqrt(3) / 2
_UNFOLDED = {"ne": (0, _HEIGHT), "di": (1, _HEIGHT), "Q": (2, _HEIGHT),
             "ol": (0.5, 0), "hy": (1.5, 0)}

_COLORS = {"critical": "tab:red", "saturation": "tab:blue"}

# Fraction of the sample. Smaller values are rounding errors, which can be negative
_ROUNDING = 1e-9


def _check_kind(kind: str) -> None:
    """Raise ValueError if kind is not one of the diagrams."""
    if not isinstance(kind, str) or kind not in _KINDS:
        raise ValueError(f"Unknown kind '{kind}'. Expected one of: "
                         f"{', '.join(_KINDS)}")


def _check_axes(kind: str, ax: Optional[plt.Axes]) -> None:
    """Raise ValueError if ax does not have the dimensions of the diagram."""
    if ax is not None and (ax.name == "3d") != (kind == "3D"):
        needed = "3D axes: plt.subplots(subplot_kw={'projection': '3d'})"
        raise ValueError(f"kind '{kind}' needs "
                         f"{needed if kind == '3D' else 'normal (2D) axes'}")


def _compositions() -> pd.DataFrame:
    """
    Return the fractions (wt) of Ne, Di, Ol and Qz in each mineral of the diagram.

    Plagioclase and hypersthene are inside the tetrahedron, by the reactions
    albite = nepheline + 4 SiO2 and 2 enstatite = forsterite + SiO2.
    """
    molwt = getvalues_molwt()
    nepheline = molwt["Na2O"] + molwt["Al2O3"] + 2 * molwt["SiO2"]
    forsterite = 2 * molwt["MgO"] + molwt["SiO2"]
    ne_in_ab = nepheline / (nepheline + 4 * molwt["SiO2"])
    fo_in_en = forsterite / (forsterite + molwt["SiO2"])
    return pd.DataFrame({
        "ne": (1, 0, 0, 0), "pl": (ne_in_ab, 0, 0, 1 - ne_in_ab), "di": (0, 1, 0, 0),
        "hy": (0, 0, fo_in_en, 1 - fo_in_en), "ol": (0, 0, 1, 0), "Q": (0, 0, 0, 1),
    }, index=list(_VERTICES), dtype=float).T


def _positions(kind: str) -> pd.DataFrame:
    """Return the coordinates of each mineral in the figure."""
    if kind == "2D":
        return pd.DataFrame(_UNFOLDED, dtype=float).T
    values = _compositions()
    return pd.DataFrame(values.to_numpy() @ _TETRAHEDRON, index=values.index)


def _normative_minerals(data: Union[pd.DataFrame, Sequence[np.ndarray]],
                        opt: Dict[str, Any]) -> pd.DataFrame:
    """
    Return the _MINERALS (wt%), NaN in the samples that cannot be plotted.

    The index is 0, 1, 2... Prints how many samples have no valid values, and why.
    """
    if isinstance(data, pd.DataFrame):
        iron = opt["iron"]
        if iron is None and not {"FeO", "Fe2O3"} <= set(data.columns):
            raise ValueError("The norm needs 'FeO' and 'Fe2O3'. If there is only total "
                             "iron, choose how to divide it, for example with "
                             "opt={'iron': 'lemaitre_volcanic'} (see cipw)")
        norm = cipw(data, iron=iron, minor_as_zero=opt["minor_as_zero"])
        norm = norm.reset_index(drop=True)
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
        values = norm[["di", "hy", "ol", "Q"]].assign(
            ne=norm["ne"] + norm["lc"] + norm["kp"], pl=norm["ab"] + norm["an"])
        values = values[list(_MINERALS)]
    elif isinstance(data, (list, tuple)) and len(data) == len(_MINERALS):
        values = _arrays_to_frame(_MINERALS, data, rounding=_ROUNDING)
        invalid = values.isna().any(axis=1)
        if invalid.any():
            _notify(
                "invalid_norm",
                f"{invalid.sum()} samples out of {len(values)} are not plotted due "
                "to missing values.",
                mask=invalid,
                reason=True,
            )
        values = values.mask(invalid)
        # They react to form other minerals, so a norm never has both
        impossible = (((values["ne"] > 0) & ((values["hy"] > 0) | (values["Q"] > 0)))
                      | ((values["ol"] > 0) & (values["Q"] > 0)))
        if impossible.any():
            _notify(
                "impossible_norm",
                f"{impossible.sum()} samples out of {len(values)} are not plotted: "
                "a CIPW norm cannot have ne with hy or Q, or ol with Q.",
                mask=impossible,
                reason=True,
            )
        values = values.mask(impossible)
    else:
        raise TypeError("data must be a DataFrame or a sequence "
                        f"[{', '.join(_MINERALS)}]")

    empty = values.sum(axis=1, skipna=False) <= 0
    if empty.any():
        _notify(
            "empty_norm",
            f"{empty.sum()} samples out of {len(values)} have none of the normative "
            "minerals of the diagram and are not plotted.",
            mask=empty,
            reason=True,
        )
    return values.mask(empty)


@_track
def yoder_tilley_norm(data: Union[pd.DataFrame, Sequence[np.ndarray]],
                      opt: Optional[Dict[str, Any]] = None) -> pd.DataFrame:
    """
    Calculate the position in the tetrahedron of Yoder and Tilley (1962), and the type.

    The CIPW norm (wt%) is reduced to four components:

        Ne = ne + lc + kp + 0.542 (ab + an)
        Di = di
        Ol = ol + 0.701 hy
        Qz = Q + 0.458 (ab + an) + 0.299 hy

    normalized to 100 %. The factors are calculated from the molecular weights, with
    albite = nepheline + 4 SiO2 and 2 enstatite = forsterite + SiO2 (moles of oxide
    formulas). All the plagioclase is on the point of albite and all the hypersthene on
    the point of enstatite, as in the generalized tetrahedron of Yoder and Tilley
    (Pl, Hy). For this reason, the two planes divide the samples exactly as the norm
    does. The other normative minerals are not used: or, C, wo, cs, ac, ns, ks,
    magnetite, ilmenite, apatite and the other minor ones.

    The types are the five groups of Yoder and Tilley (1962), from the normative
    minerals that define the volumes and the planes:

        'Alkali basalt': ne, or another feldspathoid (lc, kp)
        'Olivine basalt': ol, without ne or hy (on the critical plane)
        'Olivine tholeiite': hy and ol
        'Hypersthene basalt': hy, without ol or Q (on the plane of saturation)
        'Quartz tholeiite': Q (their oversaturated tholeiite)

    The names are for basalts. The function does not check that the rocks are basalts.

    Args:
        data: As in yoder_tilley. It is not modified.
        opt: Overrides for 'iron' and 'minor_as_zero', as in yoder_tilley.

    Returns:
        New DataFrame with the columns 'Ne', 'Di', 'Ol' and 'Qz' (%) and 'Type', and
        with the index of data. The samples that cannot be plotted are NaN. 'Type' is
        also NaN in the samples with only di and pl, which are on both planes.

    Raises:
        TypeError: If data is neither a DataFrame nor a six-item sequence.
        ValueError: If a required column is missing or repeated, if the oxidation state
            of iron is necessary or not valid, or if the arrays are not 1D or have
            different lengths.
    """
    # 'dropna' has no effect here, but it is valid in yoder_tilley
    opt = _options("opt", {"iron": None, "minor_as_zero": False}, opt, ("dropna",))
    minerals = _normative_minerals(data, opt)
    result = minerals @ _compositions()
    result = result.div(result.sum(axis=1, skipna=False), axis=0) * 100

    has = minerals > 0
    result["Type"] = pd.Series(np.nan, index=result.index, dtype=object)
    for name, selected in (
        ("Alkali basalt", has["ne"]),
        ("Olivine basalt", has["ol"] & ~has["ne"] & ~has["hy"]),
        ("Olivine tholeiite", has["ol"] & has["hy"]),
        ("Hypersthene basalt", has["hy"] & ~has["ol"] & ~has["Q"]),
        ("Quartz tholeiite", has["Q"]),
    ):
        result.loc[selected, "Type"] = name
    if isinstance(data, pd.DataFrame):
        result.index = data.index
    return result


def _draw_tetrahedron(ax: plt.Axes, vertsize: float) -> None:
    """Draw the tetrahedron, the two planes and the names."""
    vertices = dict(zip(_VERTICES, _TETRAHEDRON))
    points = _positions("3D")
    # Draw in the order of zorder. Otherwise the planes would cover the samples
    ax.computed_zorder = False

    for start, end in (("Ne", "Di"), ("Ne", "Ol"), ("Ol", "Di"), ("Ol", "Qz"),
                       ("Qz", "Di"), ("Ne", "Qz")):
        # The side at the back
        linestyle = "--" if (start, end) == ("Ne", "Qz") else "-"
        ax.plot(*np.array([vertices[start], vertices[end]]).T, color="black",
                linewidth=1, linestyle=linestyle)

    for name, corner in (("critical", "ol"), ("saturation", "hy")):
        corners = points.loc[["di", "pl", corner]].to_numpy()
        plane = Poly3DCollection([corners], alpha=0.2, facecolor=_COLORS[name],
                                 edgecolor="none", zorder=1)
        ax.add_collection3d(plane)
        ax.plot(*corners[[0, 1, 2, 0]].T, color=_COLORS[name], linewidth=1)

    center = _TETRAHEDRON.mean(axis=0)
    for name, point in vertices.items():
        ax.text(*(center + 1.12 * (point - center)), name, fontsize=vertsize,
                ha="center", va="center")
    ax.text(*(points.loc["hy"] + [0.03, -0.05, -0.02]), "En", fontsize=9, ha="center",
            va="top")
    # Most basalts plot just above Ab
    ax.text(*(points.loc["pl"] + [0.06, 0, -0.03]), "Ab", fontsize=9, ha="left",
            va="top")

    # Below the front sides, each one next to its volume
    for name, start, end, offset in (
        ("Alkali\nbasalt", "ne", "ol", (-0.03, 0, -0.06)),
        ("Olivine\ntholeiite", "ol", "hy", (0.03, 0, -0.08)),
        ("Quartz\ntholeiite", "hy", "Q", (0, 0, -0.06)),
    ):
        ax.text(*(points.loc[[start, end]].mean().to_numpy() + offset), name,
                fontsize=7, ha="center", va="top")

    ax.set(xlim=(0, 1), ylim=(0, _HEIGHT), zlim=(0, np.sqrt(2 / 3)))
    # The zoom fills the space of the axes, which are not drawn. The names must be
    # inside ax, because the notebooks crop the texts of 3D figures that are outside
    ax.set_box_aspect((1, _HEIGHT, np.sqrt(2 / 3)), zoom=1.15)
    ax.set_axis_off()
    # From the front, with Ne to the left and Qz to the right
    ax.view_init(elev=18, azim=-80)


def _draw_unfolded(ax: plt.Axes, vertsize: float) -> None:
    """Draw the three triangles, with the planes as the lines between them."""
    points = _positions("2D")
    outline = points.loc[["ne", "ol", "hy", "Q", "ne"]].to_numpy()
    ax.plot(*outline.T, color="black", linewidth=1)
    for name, corner in (("critical", "ol"), ("saturation", "hy")):
        ax.plot(*points.loc[["di", corner]].to_numpy().T, color=_COLORS[name],
                linewidth=1.5)

    for name, (x, y) in points.iterrows():
        ax.annotate(name.capitalize(), (x, y), xytext=(0, 6 if y > 0 else -6),
                    va="bottom" if y > 0 else "top", ha="center",
                    textcoords="offset points", fontsize=vertsize)
    # Outside the triangles, so that the samples do not cover them
    for name, x, y in (("Alkali basalt", 0.5, _HEIGHT), ("Olivine tholeiite", 1, 0),
                       ("Quartz tholeiite", 1.5, _HEIGHT)):
        ax.annotate(name, (x, y), xytext=(0, 6 if y > 0 else -6),
                    va="bottom" if y > 0 else "top", ha="center",
                    textcoords="offset points", fontsize=8)

    ax.set_frame_on(False)
    ax.set(xlim=(-0.1, 2.1), ylim=(-0.12, 1), xticks=[], yticks=[])
    ax.set_aspect("equal")


def yoder_tilley_diagram(kind: str = "3D", fmt: Optional[Dict[str, Any]] = None,
                         ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw the basalt tetrahedron of Yoder and Tilley (1962), without data.

    Two planes divide it into three volumes (Rollinson, 1993, fig. 3.26a, p. 91):

    - Di-Ab-Ol (red), the critical plane of silica undersaturation, between alkali
      basalts (normative nepheline) and olivine tholeiites (hypersthene and olivine);
    - Di-Ab-En (blue), the plane of silica saturation, between olivine tholeiites and
      quartz tholeiites (quartz).

    Ab and En are calculated in wt% from the mineral formulas (see yoder_tilley_norm).
    In the figure of Rollinson, which is schematic, they are closer to Qz.

    Args:
        kind: '3D', the tetrahedron, or '2D', the three triangles Ne-Ol-Di, Ol-Di-Hy
            and Di-Hy-Q of Thompson (1984), as in Rollinson (1993, fig. 3.7, p. 59).
            In 2D the planes are the lines Ol-Di and Hy-Di. The other names of rocks of
            that figure are not drawn.
        fmt: Overrides for 'title', 'vertsize' (font size of the vertices, 12) and
            'show' (False by default). It is not modified.
        ax: Axes to draw on, with projection='3d' if kind is '3D'. A new figure is
            created if None.

    Returns:
        The Axes containing the diagram. In 3D, ax.view_init(elev, azim) rotates it.

    Raises:
        ValueError: If kind is unknown, or if ax does not have its dimensions.
    """
    _check_kind(kind)
    _check_axes(kind, ax)
    title = ("Basalt tetrahedron (Yoder and Tilley, 1962)" if kind == "3D"
             else "Normative basalt triangles (Thompson, 1984)")
    fmt_default = {"title": title, "vertsize": 12, "show": False}
    fmt = _options("fmt", fmt_default, fmt)

    if ax is None:
        figsize, projection = ((7, 6), "3d") if kind == "3D" else ((9, 4.5), None)
        fig, ax = plt.subplots(figsize=figsize, subplot_kw={"projection": projection})
        if kind == "3D":
            fig.subplots_adjust(left=0, right=1, bottom=0, top=0.92)

    if kind == "3D":
        _draw_tetrahedron(ax, fmt["vertsize"])
    else:
        _draw_unfolded(ax, fmt["vertsize"])
    ax.set_title(fmt["title"], pad=6 if kind == "3D" else 14)

    if fmt["show"]:
        plt.show()
    return ax


@_track
def yoder_tilley(data: Union[pd.DataFrame, Sequence[np.ndarray]], kind: str = "3D",
                 fmt: Optional[Dict[str, Any]] = None,
                 opt: Optional[Dict[str, Any]] = None,
                 ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot basalts in the normative tetrahedron of Yoder and Tilley (1962).

    The position is calculated from the CIPW norm in wt% (see yoder_tilley_norm, which
    also returns the type of each sample). With kind='2D', each sample is in one of the
    three triangles of Thompson (1984), at the proportions (wt%) of its three minerals:
    Ne-Ol-Di, Ol-Di-Hy or Di-Hy-Q, where Ne is ne + lc + kp.

    The side of the planes is very sensitive to Na2O and to the oxidation state of
    iron, so the diagram is not adequate for altered rocks. Rollinson (1993, p. 57)
    recommends the triangles for basalts with more than 6 % of MgO.

    Args:
        data: DataFrame with the oxides that cipw needs, in numeric columns (wt%):
            SiO2, TiO2, Al2O3, MnO, MgO, CaO, Na2O, K2O, P2O5 and iron. Or a sequence
            of six 1D arrays [ne, pl, di, hy, ol, Q] with normative minerals in wt%,
            where pl is ab + an, and ne can include lc and kp. It is not modified. The
            analyses are not normalized to 100 wt%. Negative and infinite values are
            taken as missing, with a warning. Samples with missing values are not
            plotted.
        kind: '3D' or '2D' (see yoder_tilley_diagram).
        fmt: Overrides for 'title', 'vertsize', 'groupby', 'marker', 'linestyle', 'ms',
            'legend' and 'show' (True by default). It is not modified. Samples without a
            'groupby' value are in the group 'Others'.
        opt: Overrides for the data processing. It is not modified. 'iron' and
            'minor_as_zero' are only for a DataFrame.
            'iron' (None): oxidation state of iron, as in cipw. None uses the measured
                'FeO' and 'Fe2O3'. With total iron, use a Fe2O3/FeO ratio, a sequence
                of ratios, 'lemaitre_volcanic' or 'lemaitre_plutonic'. More Fe2O3 gives
                more silica-saturated norms.
            'minor_as_zero' (False): take TiO2, MnO and P2O5 as zero where missing.
            'dropna' (True): drop the samples that cannot be plotted. If False, they
                are kept as NaN, which Matplotlib does not draw.
        ax: Axes to draw on, with projection='3d' if kind is '3D'. A new figure is
            created if None.

    Returns:
        The Axes containing the plot. In 3D, ax.view_init(elev, azim) rotates it.

    Raises:
        TypeError: If data is neither a DataFrame nor a six-item sequence.
        ValueError: If kind is unknown, if ax does not have its dimensions, if a
            required column is missing or repeated, if the oxidation state of iron is
            necessary or not valid, or if the arrays are not 1D or have different
            lengths.
    """
    fmt_default = {"groupby": None, "marker": "o", "linestyle": "", "ms": 6,
                   "legend": True, "show": True}
    opt_default = {"iron": None, "minor_as_zero": False, "dropna": True}
    fmt = _options("fmt", fmt_default, fmt, ("title", "vertsize"))
    opt = _options("opt", opt_default, opt)

    _check_kind(kind)
    _check_axes(kind, ax)
    groupby = fmt["groupby"]
    if isinstance(data, pd.DataFrame):
        _check_unique(data, [groupby])
    minerals = _normative_minerals(data, opt)

    positions = _positions(kind)
    values = minerals[list(positions.index)]
    total = values.sum(axis=1, skipna=False)
    only_plagioclase = total <= 0
    if only_plagioclase.any():
        _notify(
            "only_plagioclase",
            f"{only_plagioclase.sum()} samples out of {len(values)} have only "
            "plagioclase, which these triangles do not use, and are not plotted.",
            mask=only_plagioclase,
            reason=True,
        )
    points = values.div(total.mask(only_plagioclase), axis=0) @ positions
    # Longer than the name of the group column, so they can never be the same
    points.columns = columns = [f"{groupby} {axis}" for axis in "xyz"[:points.shape[1]]]

    _samples(points.notna().all(axis=1))
    groups = None
    if groupby is not None:
        if isinstance(data, pd.DataFrame) and groupby in data.columns:
            groups = data[groupby].reset_index(drop=True)
            _report_ungrouped(groups, points.notna().all(axis=1))
        else:
            _notify(
                "group_column_missing",
                f"Warning: Grouping column '{groupby}' not found. "
                "Plotting all data together.",
                column=groupby,
            )

    fmt_diagram = {key: fmt[key] for key in ("title", "vertsize") if key in fmt}
    ax = yoder_tilley_diagram(kind, fmt=fmt_diagram, ax=ax)

    if kind == "2D":
        if groups is not None:
            points[groupby] = groups
        title = ax.get_title()
        fmt_samples = {key: fmt[key] for key in fmt if key != "vertsize"}
        scatter(points, *columns, ax=ax,
                fmt={**fmt_samples, "title": title, "grid": False, "show": False,
                     "groupby": None if groups is None else groupby},
                opt={"dropna": opt["dropna"], "report": False})
        ax.set(xlabel="", ylabel="")
    else:
        if opt["dropna"]:
            points = points.dropna()
        fmt_plt = {key: fmt[key] for key in ("marker", "linestyle", "ms")}
        if groups is None:
            ax.plot(*points.to_numpy().T, **fmt_plt)
        else:
            # Every group has a color, also those without valid samples
            groups, colors = _split_groups(groups)
            for name, group in points.groupby(groups[points.index], observed=True):
                line, = ax.plot(*group.to_numpy().T, color=colors[name], **fmt_plt)
                _set_group_label(line, name)
            if fmt["legend"] and ax.get_legend_handles_labels()[0]:
                _group_legend(ax, bbox_to_anchor=(0.72, 1.0), loc="upper left",
                              borderaxespad=0.)

    if fmt["show"]:
        plt.show()
    return ax
