import math
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Union, List, Optional, Any, Dict, Sequence

from .._messages import _collecting, _notify, _source_columns, _track
from ._common import (_OTHERS, _clean_arrays, _clean_components, _group_legend,
                      _is_ungrouped, _legend_label, _options, _report_ungrouped,
                      _warn_text)
from .scatter import _draw_scatter
from ..parameters import getnames_major, getvalues_molwt

def _add_mg_number(data: pd.DataFrame, fe2_fraction: float,
                   report: bool) -> pd.DataFrame:
    """
    Return a copy of data with the column 'Mg#', 100 MgO / (MgO + FeO) in moles.

    FeO is fe2_fraction times FeOT. Mg# is NaN where MgO or FeOT is missing, or where
    FeOT is zero, since the iron was then not measured.
    """
    if np.ndim(fe2_fraction) != 0 or not 0 < fe2_fraction <= 1:
        raise ValueError(f"opt['fe2_fraction'] must be above 0 and at most 1, "
                         f"not {fe2_fraction!r}")
    missing = [col for col in ('MgO', 'FeOT') if col not in data.columns]
    if missing:
        raise ValueError(f"Mg# needs MgO and FeOT; missing: {', '.join(missing)}. "
                         "Use preproc or calculate_FeOT before, or give a column 'Mg#'")
    # Numbers written as text are converted first, so their negatives are also discarded
    values = {}
    for col in ('MgO', 'FeOT'):
        try:
            values[col] = pd.to_numeric(
                data[col].astype(object).where(data[col].notna(), np.nan)).astype(float)
        except (ValueError, TypeError):
            raise ValueError(f"'{col}' has values that are not numbers: use preproc "
                             "before calculating Mg#") from None
    data = _clean_components(data.assign(**values), ['MgO', 'FeOT'])
    molwt = getvalues_molwt()
    mg = data['MgO'] / molwt['MgO']
    iron = data['FeOT']
    fe2 = fe2_fraction * iron.where(iron > 0) / molwt['FeO']
    if (report or _collecting()):
        _notify(
            "mg_number",
            f"Mg# calculated as 100 MgO / (MgO + FeO) in moles, with "
            f"{100 * fe2_fraction:g}% of FeOT as FeO (opt['fe2_fraction']). "
            "The table is not modified.",
            level="info",
            emit=report,
            fraction=fe2_fraction,
        )
    return data.assign(**{'Mg#': 100 * mg / (mg + fe2)})


@_track
def harker(data: Union[pd.DataFrame, Sequence[np.ndarray]], x_col: str = 'SiO2', y_cols: Optional[List[str]] = None, fmt: Optional[Dict[str, Any]] = None, opt: Optional[Dict[str, Any]] = None) -> plt.Figure:
    """
    Creates a Harker diagram (grid of scatter plots) for geochemical data.
    
    Args:
        data: pd.DataFrame or a sequence of numpy arrays [x_array, y_array_1, y_array_2, ...].
        x_col: The column name for the x-axis (default 'SiO2'), for example 'MgO' or
            'Mg#' (also written '#Mg'). If a DataFrame does not have the column 'Mg#',
            it is calculated from MgO and FeOT as 100 MgO / (MgO + FeO) in moles; a
            column 'Mg#' of the table is used as it is.
        y_cols: List of column names for the y-axes. If None, defaults to major oxides.
        fmt: Formatting options (see scatter function). When using `groupby`,
            the Harker figure shows a single shared legend. Optional
            figure-level legend keys are:
            `legend_loc`, `legend_bbox_to_anchor`, and `legend_ncol`.
            `legend` has no effect. The samples without a group are in 'Others', as
            in scatter.
        opt: Options dictionary (see scatter function), and 'fe2_fraction' (default
            1): fraction of FeOT taken as FeO to calculate Mg#. With 1, all the iron
            is Fe2+, which gives the lowest Mg#.

    Unknown keys of fmt and opt, columns with numbers written as text, and the negative
    or infinite values of components, which are taken as missing, are reported as in
    scatter, only once for the figure. The warning about negative or infinite values is
    printed even when 'report' is False.
        
    Returns:
        plt.Figure: The generated figure containing the grid of subplots.
    """
    fmt_default = {'title': 'Harker Diagrams', 'legend_loc': 'lower center',
                   'legend_bbox_to_anchor': (0.5, 0.0), 'legend_ncol': None,
                   'groupby': None, 'marker': 'o', 'linestyle': '', 'ms': 6,
                   'legend': True, 'grid': True, 'show': True}
    opt_default = {'dropna': True, 'report': True, 'fe2_fraction': 1.0}
    fmt = _options("fmt", fmt_default, fmt)
    opt = _options("opt", opt_default, opt)
    
    if x_col == '#Mg':
        x_col = 'Mg#'
        if isinstance(data, pd.DataFrame) and '#Mg' in data.columns:
            x_col = '#Mg'  # the column of the table
    if (x_col == 'Mg#' and isinstance(data, pd.DataFrame)
            and x_col not in data.columns):
        data = _add_mg_number(data, opt['fe2_fraction'], opt['report'])
        _source_columns(["MgO", "FeOT"])

    if y_cols is None:
        if isinstance(data, pd.DataFrame):
            all_majors = getnames_major()
            y_cols = [col for col in all_majors if col in data.columns and col != x_col]
        elif isinstance(data, (list, tuple)):
            y_cols = [f'Y{i}' for i in range(1, len(data))]
            
    num_plots = len(y_cols)
    if num_plots == 0:
        raise ValueError("No y-variables specified or found for plotting.")
    if isinstance(data, pd.DataFrame):
        _warn_text(data, [x_col, *y_cols])
        data = _clean_components(data, [x_col, *y_cols])
    elif isinstance(data, (list, tuple)):
        data = _clean_arrays(data, [x_col, *y_cols])
        
    # Determine grid size
    ncols = 3
    nrows = math.ceil(num_plots / ncols)
    
    fig, axes = plt.subplots(nrows=nrows, ncols=ncols, figsize=(ncols * 4, nrows * 3.5))
    if nrows * ncols == 1:
        axes = np.array([axes])
    axes = axes.flatten()
    
    fmt_scatter = fmt.copy()
    show_final = fmt_scatter.pop('show')
    fmt_scatter['show'] = False
    
    main_title = fmt_scatter.pop('title')
    legend_loc = fmt_scatter.pop('legend_loc')
    legend_bbox_to_anchor = fmt_scatter.pop('legend_bbox_to_anchor')
    legend_ncol = fmt_scatter.pop('legend_ncol')
    grouped = isinstance(data, pd.DataFrame) and fmt_scatter.get('groupby') is not None
    
    for i, y_col in enumerate(y_cols):
        ax = axes[i]
        
        fmt_sub = fmt_scatter.copy()
        fmt_sub['title'] = '' 
        if grouped:
            fmt_sub['legend'] = False
        
        if isinstance(data, pd.DataFrame):
            _draw_scatter(data, x_col, y_col, fmt_sub, opt, ax, report_groups=False)
        elif isinstance(data, (list, tuple)):
            _draw_scatter([data[0], data[i+1]], x_col, y_col, fmt_sub, opt, ax)

    if grouped and fmt['groupby'] in data.columns:
        groups = data[fmt['groupby']]
        if (opt['report'] or _collecting()):
            # Only once, and not in every panel
            _report_ungrouped(
                groups,
                data[x_col].notna() & data[list(y_cols)].notna().any(axis=1),
                emit=opt["report"],
            )
        others_last = _is_ungrouped(groups).any()
    else:
        others_last = False

    if grouped:
        handles_by_label = {}
        for ax in axes[:num_plots]:
            handles, labels = ax.get_legend_handles_labels()
            for handle, label in zip(handles, labels):
                key = (label, _legend_label(handle, label))
                handles_by_label.setdefault(key, handle)
            legend = ax.get_legend()
            if legend is not None:
                legend.remove()

        others_key = (_OTHERS, _OTHERS)
        if others_last and others_key in handles_by_label:
            # A group can be missing in the first panels
            handles_by_label[others_key] = handles_by_label.pop(others_key)
        if handles_by_label:
            if legend_ncol is None:
                legend_ncol = min(len(handles_by_label), 4)
            _group_legend(
                fig,
                handles_by_label.values(),
                [label for label, _ in handles_by_label],
                loc=legend_loc,
                bbox_to_anchor=legend_bbox_to_anchor,
                ncol=legend_ncol,
            )
            
    # Hide unused axes
    for j in range(num_plots, len(axes)):
        fig.delaxes(axes[j])
        
    fig.suptitle(main_title, fontsize=16)
    if grouped and legend_loc in ('lower center', 'upper center'):
        fig.tight_layout(rect=[0, 0.08, 1, 0.95])
    elif grouped and legend_loc in ('center left', 'center right', 'upper left', 'upper right', 'lower left', 'lower right'):
        fig.tight_layout(rect=[0, 0.03, 0.88, 0.95])
    else:
        fig.tight_layout(rect=[0, 0.03, 1, 0.95])
    
    if show_final:
        plt.show()
        
    return fig
