"""TAS diagrams: Le Maitre et al. (1989) and Cox et al. (1979)."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Union, Optional, Any, Dict, Sequence

from .._messages import _notify, _track
from ._common import (_add_groups, _arrays_to_frame, _check_unique, _group_legend,
                      _normalize_major, _options, _read_major, _report_missing,
                      _report_not_normalized, _warn_incomplete_closure, _widen)
from .scatter import scatter

# Boundaries of Cox et al. (1979), as (SiO2, Na2O + K2O) pairs in wt%. They are
# APPROXIMATE: no table of coordinates is available. They were digitized from
# fig. 3.3 of Rollinson (1993, p. 52), which is the version adapted by Wilson
# (1989) for plutonic rocks, and rounded to 0.1 wt%. The verticals, drawn at
# 51.8-52.0, 54.9 and 62.9 wt% SiO2, were set to 52, 55 and 63. The volcanic scheme
# uses the same boundaries. As a check, they were compared with two other versions of
# the volcanic diagram: the program PINGU r929 and Massey (2011, British Columbia
# Geological Survey Paper 2011-1, p. 152, fig. 2). The vertices in common differ by up
# to 0.6 wt% SiO2 and 0.3 wt% Na2O + K2O, except the bend that PINGU places at (56.2,
# 5.6) and both figures at SiO2 = 55. Neither shows the complete outline.

# Limit of the classified area, clockwise from the lowest SiO2 (closed line)
COX_OUTLINE = (
    (36.0, 6.1), (36.0, 6.3), (36.3, 6.6), (37.1, 7.2), (38.6, 8.2), (40.7, 9.5),
    (49.1, 15.0), (50.4, 15.8), (50.7, 16.0), (51.5, 16.3), (52.5, 16.5),
    (53.8, 16.4), (54.9, 16.1), (57.4, 15.5), (59.9, 14.9), (62.3, 14.2),
    (65.0, 13.4), (67.6, 12.5), (69.4, 11.8), (70.6, 11.5), (72.0, 10.9),
    (73.3, 10.3), (74.3, 9.7), (75.0, 9.3), (75.4, 9.0), (75.5, 8.4), (75.4, 8.0),
    (75.0, 7.7), (74.2, 7.1), (73.2, 6.6), (72.2, 6.2), (71.1, 5.9), (70.1, 5.6),
    (67.3, 4.7), (64.9, 4.0), (63.0, 3.5), (60.3, 2.8), (57.6, 2.1), (56.2, 1.8),
    (55.0, 1.6), (52.0, 1.6), (46.8, 1.6), (45.5, 1.7), (44.3, 1.9), (43.0, 2.2),
    (41.2, 3.2), (39.4, 4.1), (37.0, 5.4), (36.2, 5.9), (36.0, 6.1),
)

# Boundaries between fields, named after the volcanic fields that they separate
COX_LINES = (
    # Nephelinites | basanite + tephrite and phonolitic tephrite
    ((39.4, 4.1), (43.7, 8.4), (45.4, 9.4), (51.6, 13.3)),
    # Nephelinite | phonolitic nephelinite
    ((40.7, 9.5), (43.7, 8.4)),
    # Basanite + tephrite | phonolitic tephrite
    ((45.4, 9.4), (48.2, 8.5)),
    # Basanite + tephrite and phonolitic tephrite | basalt to benmoreite
    ((41.2, 3.2), (44.6, 5.8), (46.2, 7.1), (48.2, 8.5), (50.1, 9.2), (54.9, 11.3)),
    # Phonolite | phonolitic nephelinite, phonolitic tephrite, benmoreite, trachyte
    ((49.1, 15.0), (51.6, 13.3), (54.9, 11.3), (58.0, 11.4), (62.3, 14.2)),
    # Trachyte and rhyolite | benmoreite, trachyandesite and dacite
    ((58.0, 11.4), (61.8, 10.0), (65.1, 8.9), (67.2, 7.6), (70.1, 5.6)),
    # Basalt, basaltic andesite and andesite | hawaiite and trachyandesite
    ((44.6, 5.8), (52.0, 5.6), (55.0, 5.6), (63.0, 7.0)),
    # Hawaiite | mugearite
    ((46.2, 7.1), (53.0, 7.1)),
    # Basalt, hawaiite and mugearite | basaltic andesite and trachyandesite. In the
    # figure, a field name hides the line between SiO2 = 54.0 and 56.1.
    ((52.0, 1.6), (52.0, 5.6), (52.1, 6.1), (52.4, 6.6), (53.0, 7.1), (54.0, 7.7),
     (56.1, 8.8), (56.7, 9.1)),
    # Mugearite and trachyandesite | benmoreite
    ((50.1, 9.2), (55.8, 9.2), (56.7, 9.1), (61.8, 10.0)),
    # Basaltic andesite | andesite
    ((55.0, 1.6), (55.0, 5.6)),
    # Dacite | andesite and trachyandesite; trachyte | rhyolite
    ((63.0, 3.5), (63.0, 7.0), (64.1, 8.0), (65.1, 8.9), (69.4, 11.8)),
)

# Division between alkalic (above) and subalkalic rocks (below), from the same
# figure. It is part of the plutonic version.
COX_ALKALIC_LINE = (
    (44.3, 1.9), (47.4, 3.5), (50.1, 4.5), (53.2, 5.5), (57.2, 6.6), (58.7, 7.0),
    (60.4, 7.3), (63.8, 7.7), (67.9, 8.1), (75.5, 8.4),
)

# Center of the field names (SiO2, Na2O + K2O, name, slope of the text in data
# units)
_COX_VOLCANIC_LABELS = (
    (39.3, 6.7, "Nephelinite", 0),
    (45.6, 11.4, "Phonolitic nephelinite", 0.65),
    (49.5, 10.6, "Phonolitic tephrite", 0.6),
    (43.4, 6.6, "Basanite + tephrite", 0.9),
    (55.5, 14, "Phonolite", 0),
    (63.2, 11.7, "Trachyte", 0),
    (56.6, 10.3, "Benmoreite", 0),
    (51, 8.2, "Mugearite", 0),
    (49.2, 6.4, "Hawaiite", 0),
    (47.5, 4, "Basalt", 0),
    (53.5, 3.6, "Basaltic andesite", np.inf),
    (59.2, 4.3, "Andesite", 0),
    (66, 6.1, "Dacite", 0),
    (70.7, 8.8, "Rhyolite", 0),
    (59, 7.8, "Trachyandesite", 0),
)
# The figure leaves the fields of the phonolitic rocks, basanite + tephrite and
# basaltic andesite without a plutonic name.
_COX_PLUTONIC_LABELS = (
    (39.3, 6.7, "Ijolite", 0),
    (55.5, 14, "Nepheline\nsyenite", 0),
    (63.2, 11.7, "Syenite", 0),
    (56.6, 10.3, "Syenite", 0),
    # One name in the figure, written across both fields
    (51, 8.2, "Syeno-diorite", 0),
    (59.4, 8.4, "Syeno-diorite", 0),
    (49.2, 6.4, "Gabbro", 0),
    (46.6, 4.6, "Gabbro", 0),
    (49.4, 2.8, "Gabbro", 0),
    (59.2, 4.3, "Diorite", 0),
    (65.8, 5.9, "Quartz diorite\n(granodiorite)", 0),
    (70.7, 9.4, "Alkali granite", 0),
    (71.4, 7.3, "Granite", 0),
)

_SCHEMES = {
    "lemaitre": {"title": "TAS diagram (Le Maitre et al., 1989)"},
    "cox_volcanic": {
        "title": "TAS diagram (Cox et al., 1979)",
        "labels": _COX_VOLCANIC_LABELS, "alkalic_line": False,
    },
    "cox_plutonic": {
        "title": "TAS diagram for plutonic rocks\n(Cox et al., 1979; Wilson, 1989)",
        "labels": _COX_PLUTONIC_LABELS, "alkalic_line": True,
    },
}

_ALKALIS = "Na2O + K2O"


def _check_scheme(scheme: str) -> None:
    """Raise ValueError if scheme is unknown."""
    if scheme not in _SCHEMES:
        raise ValueError(
            f"Unknown scheme '{scheme}'. Expected one of: {', '.join(_SCHEMES)}"
        )


def _draw_lemaitre(ax: plt.Axes, abbrev: bool) -> None:
    """Draw the fields, names and axes of Le Maitre et al. (1989)."""
    # Draw the lines
    ax.plot((41,41,45),(0.5,3,3), '-k') #picrobasalt
    ax.plot((45,45,52),(0.5,5,5), '-k') #basalt
    ax.plot((52,52,57),(0.5,5,5.9), '-k') #basaltic andesite
    ax.plot((57,57,63),(0.5,5.9,7), '-k') #andesite
    ax.plot((63,63,69),(0.5,7,8), '-k') #dacite
    ax.plot((69,69,77),(13,8,0.5), '-k') #rhyolite

    ax.plot((45,49.4,52),(5,7.3,5), '-k') #trachybasalt
    ax.plot((49.4,53,57),(7.3,9.3,5.9), '-k') #basaltic trachyandesite
    ax.plot((53,57.6,63),(9.3,11.7,7), '-k') #trachyandesite
    ax.plot((57.6,61),(11.7,13.5), '-k') #trachyte
    ax.plot((41,41,45),(3,7,9.4), '--k') #basanita / tephrita
    ax.plot((49.4,45,48.4),(7.3,9.4,11.5), '-k') #phonotephrite
    ax.plot((53,48.4,52.5),(9.3,11.5,14), '-k') #tephriphonolite
    ax.plot((57.6,52.5,49),(11.7,14,15.571), '-k') #phonolite

    ax.plot((39.2, 40, 43.2, 45, 48, 50, 53.7, 55, 60, 65, 77.4), \
            (0, 0.4, 2, 2.8, 4, 4.75, 6, 6.4, 8, 8.8, 10), 'k--', linewidth='0.7')

    # Set axis limits and text
    ax.set_xlim(40, 78)
    ax.set_ylim(0,15)
    ax.set_xlabel('SiO$_2$ (wt%)')
    ax.set_ylabel('Na$_2$O + K$_2$O (wt%)')

    # Add labels in each field

    if abbrev:
        ax.text(42.5,1,'PB', fontsize=8)
        ax.text(48,1,'B', fontsize=8)
        ax.text(54,1,'BA', fontsize=8)
        ax.text(59.5,1,'A', fontsize=8)
        ax.text(67,1,'D', fontsize=8)
        ax.text(74,8,'R', fontsize=8)

        ax.text(48.5,5.8,'TB', fontsize=8)
        ax.text(52,7,'BTA', fontsize=8)
        ax.text(57,8.2,'TA', fontsize=8)
        ax.text(64,10,'T', fontsize=8)
        ax.text(43.5,6.5,'TP', fontsize=8)
        ax.text(48,9.35,'PTP', fontsize=8)
        ax.text(52,11.6,'TPH', fontsize=8)
        ax.text(57,13.5,'PH', fontsize=8)
        ax.text(44,11,'F', fontsize=8)
    else:
        ax.text(41.5, 1.5, 'Picro-', fontsize=7)
        ax.text(41.5, 1, 'basalt', fontsize=7)
        ax.text(47.5, 1, 'Basalt', fontsize=7)
        ax.text(53, 1.5, 'Basaltic', fontsize=7)
        ax.text(53, 1, 'andesite', fontsize=7)
        ax.text(58.2, 1, 'Andesite', fontsize=7)
        ax.text(66, 1, 'Dacite', fontsize=7)
        ax.text(72, 7.5, 'Rhyolite', fontsize=7)
        ax.text(43, 7.5, 'Tephrite', fontsize=7)
        ax.text(42.5, 7, '(Ol < 10%)', fontsize=7)
        ax.text(42.2, 6.2, 'Basanite', fontsize=7)
        ax.text(42, 5.6, '(Ol > 10%)', fontsize=7)
        ax.text(47.6, 5.9, 'Trachy-', fontsize=7)
        ax.text(47.6, 5.4, 'basalt', fontsize=7)
        ax.text(51, 7.5, 'Basaltic', fontsize=7)
        ax.text(50.5, 7, 'trachyandesite', fontsize=7)
        ax.text(54.5, 9, 'Trachyandesite', fontsize=7)
        ax.text(61, 11.5, 'Trachyte', fontsize=7)
        ax.text(60.8, 11, '(Q < 20%)', fontsize=7)
        ax.text(61, 10, 'Trachydacite', fontsize=7)
        ax.text(61.4, 9.5, '(Q > 20%)', fontsize=7)
        ax.text(43, 12, 'Foidite', fontsize=7)
        ax.text(46, 9.3, 'Phonotephrite', fontsize=7)
        ax.text(50, 11.5, 'Tephriphonolite', fontsize=7)
        ax.text(55, 14, 'Phonolite', fontsize=7)


def _draw_cox(ax: plt.Axes, labels: Sequence, alkalic_line: bool) -> None:
    """Draw the fields, names and axes of Cox et al. (1979)."""
    ax.plot(*zip(*COX_OUTLINE), "-k")
    for line in COX_LINES:
        ax.plot(*zip(*line), "-k")
    if alkalic_line:
        ax.plot(*zip(*COX_ALKALIC_LINE), "--k", linewidth=0.7)

    for x, y, name, slope in labels:
        # The text follows the slope of its field for any size of the figure
        ax.text(x, y, name, fontsize=6, ha="center", va="center", clip_on=True,
                rotation=np.degrees(np.arctan(slope)), rotation_mode="anchor",
                transform_rotates_text=True)

    ax.set_xlim(35, 78)
    ax.set_ylim(0, 17)
    ax.set_xlabel("SiO$_2$ (wt%)")
    ax.set_ylabel("Na$_2$O + K$_2$O (wt%)")


def tas_diagram(fmt: Optional[Dict[str, Any]] = None,
                ax: Optional[plt.Axes] = None,
                scheme: str = "lemaitre") -> plt.Axes:
    """
    Draw the fields of a TAS diagram (Na2O + K2O against SiO2), without data.

    Args:
        fmt: Overrides for 'title', 'show' (False by default) and 'abbrev'
            (False by default), which writes abbreviated field names and is only
            used by the 'lemaitre' scheme. It is not modified.
        ax: Axes to draw on. A new figure is created if None.
        scheme: Source of the fields (SiO2 and Na2O + K2O in wt%):
            'lemaitre': volcanic rocks, Le Maitre et al. (1989).
            'cox_volcanic': volcanic rocks, Cox et al. (1979).
            'cox_plutonic': the fields of Cox et al. (1979) adapted by Wilson
                (1989) for plutonic rocks. The dashed line separates alkalic
                (above) from subalkalic rocks (below). The fields without a
                plutonic name are left blank, as in the source.
            The boundaries of both Cox schemes are approximate: they were
            digitized from fig. 3.3 of Rollinson (1993).

    Returns:
        The Axes containing the diagram.

    Raises:
        ValueError: If scheme is unknown.
    """
    _check_scheme(scheme)
    parts = _SCHEMES[scheme]
    fmt_default = {"title": parts["title"], "abbrev": False, "show": False}
    fmt = _options("fmt", fmt_default, fmt)

    if ax is None:
        _, ax = plt.subplots()

    if scheme == "lemaitre":
        _draw_lemaitre(ax, fmt["abbrev"])
    else:
        _draw_cox(ax, parts["labels"], parts["alkalic_line"])
    ax.set_title(fmt["title"])

    if fmt["show"]:
        plt.show()
    return ax


@_track
def TAS(data: Union[pd.DataFrame, Sequence[np.ndarray], None] = None,
        fmt: Optional[Dict[str, Any]] = None,
        opt: Optional[Dict[str, Any]] = None,
        ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot samples on a TAS diagram (Na2O + K2O against SiO2).

    Args:
        data: DataFrame with numeric 'SiO2', 'Na2O' and 'K2O' columns (wt%), and the
            other major oxides to normalize, or a sequence of two 1D arrays [SiO2, Na2O
            + K2O]. It is not modified. Negative and infinite values are taken as
            missing, with a warning. If None, only the diagram is drawn.
        fmt: Overrides for 'title', 'abbrev' (see tas_diagram), 'groupby', 'marker',
            'linestyle', 'ms', 'legend', 'grid' (False by default) and 'show' (True by
            default). It is not modified. Samples without a 'groupby' value are in the
            group 'Others'.
        opt: Overrides for the data processing. It is not modified.
            'scheme' ('lemaitre'): fields to draw, 'lemaitre', 'cox_volcanic' or
                'cox_plutonic' (see tas_diagram).
            'closure' (True): normalize the major oxides of a DataFrame to 100
                wt%. The correct way is to use the ten of getnames_major().
                Samples without TiO2, MnO or P2O5 are normalized with the others,
                as a first approximation, and a warning is printed. Samples that
                lack SiO2, Al2O3, FeOT, MgO, CaO, Na2O or K2O cannot be normalized:
                they are plotted with their original values if they have those of
                the axes, also with a warning. If one of these columns does not
                exist, no sample is normalized. Arrays are never normalized.
            'dropna' (True): drop the samples without SiO2, Na2O or K2O, or the
                pairs of arrays that lack a value.
        ax: Axes to draw on. A new figure is created if None.

    Returns:
        The Axes containing the plot. The axes are extended if any sample falls
        outside the template limits. The classification fields are not extended.

    Raises:
        TypeError: If data is neither a DataFrame nor a two-item sequence.
        ValueError: If 'SiO2', 'Na2O' or 'K2O' is missing, if fmt['groupby'] is
            one of the axes, if the scheme is unknown, if a column used is
            repeated, or if the arrays are not 1D or have different lengths.
    """
    fmt_default = {"abbrev": False, "groupby": None, "marker": "o",
                   "linestyle": "", "ms": 6, "legend": True, "grid": False,
                   "show": True}
    opt_default = {"closure": True, "dropna": True, "scheme": "lemaitre"}
    fmt = _options("fmt", fmt_default, fmt, ("title",))
    opt = _options("opt", opt_default, opt)

    scheme = opt["scheme"]
    _check_scheme(scheme)
    groupby = fmt["groupby"]
    if groupby in ("SiO2", _ALKALIS):
        raise ValueError(f"fmt['groupby'] cannot be '{groupby}': it is an axis of "
                         "the diagram. Use another column to group the samples.")

    if data is None:
        plot_data = None
    elif isinstance(data, pd.DataFrame):
        oxides = ["SiO2", "Na2O", "K2O"]
        missing = [col for col in oxides if col not in data.columns]
        if missing:
            raise ValueError(f"Required columns not found: {', '.join(missing)}")
        _check_unique(data, oxides + [groupby])
        values, normalize = _read_major(data, oxides, opt["closure"])
        major = _normalize_major(values, oxides) if normalize else values
        incomplete = values[oxides].isnull().any(axis=1)
        if not opt["closure"]:
            _notify(
                "closure_disabled",
                "Major elements have not been normalized (closed) to 100 wt% "
                "before plotting.",
            )
        plot_data = pd.DataFrame({"SiO2": major["SiO2"],
                                  _ALKALIS: major["Na2O"] + major["K2O"]})
        # The rows are kept, as NaN, so that scatter still knows every group
        not_normalized = plot_data.isnull().any(axis=1) & ~incomplete
        if incomplete.any() and opt["dropna"]:
            _notify(
                "missing_value",
                f"{incomplete.sum()} samples of a total of {len(data)} have been "
                "removed for having missing values.",
                mask=incomplete,
                columns=values[oxides].columns[values[oxides].isna().any()],
                dropped=opt["dropna"],
            )
        elif incomplete.any():
            _notify(
                "missing_value",
                f"{incomplete.sum()} samples with missing values have been kept "
                "for plotting.",
                mask=incomplete,
                columns=values[oxides].columns[values[oxides].isna().any()],
                dropped=opt["dropna"],
            )
        _report_not_normalized(not_normalized.sum(), len(data), not_normalized)
        if normalize:
            _warn_incomplete_closure(values, plot_data)
        _add_groups(plot_data, data, groupby)
    elif isinstance(data, (list, tuple)) and len(data) == 2:
        values = _arrays_to_frame(["SiO2", _ALKALIS], data)
        _report_missing(values, values, opt["dropna"])
        plot_data = values
    else:
        raise TypeError("data must be a DataFrame or a sequence [SiO2, Na2O + K2O]")

    fmt_diagram = {key: fmt[key] for key in ("title", "abbrev") if key in fmt}
    ax = tas_diagram(fmt=fmt_diagram, ax=ax, scheme=scheme)

    if plot_data is not None:
        # scatter writes its own title and axis labels. Its legend is not used
        # because it changes the size of the axes.
        xlabel, ylabel = ax.get_xlabel(), ax.get_ylabel()
        fmt_samples = {key: fmt[key] for key in fmt if key != "abbrev"}
        scatter(plot_data, "SiO2", _ALKALIS,
                fmt={**fmt_samples, "title": ax.get_title(), "legend": False,
                     "show": False},
                opt={"dropna": opt["dropna"], "report": False}, ax=ax)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        if len(plot_data.columns) == 2:
            # Without groups there is one line; name it for ax.legend()
            ax.get_lines()[-1].set_label("All data")
        elif fmt["legend"] and ax.get_legend_handles_labels()[0]:
            _group_legend(ax, bbox_to_anchor=(1.02, 1.05), loc="upper left")

        # Only the samples drawn: with both values
        points = plot_data.dropna(subset=["SiO2", _ALKALIS])
        if not points.empty:
            ax.set_xlim(_widen(ax.get_xlim(), points["SiO2"].to_numpy()))
            ax.set_ylim(_widen(ax.get_ylim(), points[_ALKALIS].to_numpy()))

    if fmt["show"]:
        plt.show()
    return ax
