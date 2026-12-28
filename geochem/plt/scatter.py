#!/usr/bin/env python
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Union, Optional, Dict, Any, Sequence

from ._common import (_check_same_shape, _check_unique, _clean_arrays,
                      _clean_components, _group_colors, _missing_message, _options,
                      _warn_text)
from ..utils import _to_float

def scatter(data: Union[pd.DataFrame, Sequence[np.ndarray]], x_col: str = 'X', y_col: str = 'Y', fmt: Optional[Dict[str, Any]] = None, opt: Optional[Dict[str, Any]] = None, ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    scatter(data, x_col, y_col, fmt=None, opt=None, ax=None)

    Creates a scatter plot of two specified columns from a DataFrame,
    OR from a sequence of two 1D numpy arrays [x_array, y_array].

    A message warns about the keys of fmt and opt that do not exist, and about the
    columns with numbers written as text ('<5'), which are plotted as categories: use
    preproc() before.

    If x_col or y_col is the name of a component ('SiO2', 'Zr', 'HCO3'), its negative and
    infinite values are taken as missing, with a warning. The variables with any other
    name, such as 'LOI', 'Eh', 'd18O' or 'Rb/Sr', can be negative and are not changed. 'Y'
    is yttrium unless the DataFrame has an 'X' column or an array is labeled 'X'.

    Args:
        data: The input DataFrame containing the data OR sequence of two numpy arrays.
        x_col (str): The name of the column to plot on the x-axis (or x-axis label for numpy array).
        y_col (str): The name of the column to plot on the y-axis (or y-axis label for numpy array).
        fmt (dict, optional): Dictionary to override default formatting.
            Defaults:
                'title': f"{y_col} vs {x_col}",
                'groupby': None,  # Column name to group data by for different symbols/colors
                'marker': 'o',
                'linestyle': '',
                'ms': 6,          # Marker size
                'show': True,     # Call plt.show() at the end
                'legend': True,   # Add a legend when using groupby
                'grid': True      # Draw a light grid
        opt (dict, optional): Dictionary to override default behavior/options.
            Defaults:
                'dropna': True,   # Drop rows with NaN in x_col or y_col
                'report': True    # Print how many rows have NaN in x_col or y_col,
                                  # and the negative or infinite values of components.
                                  # Use False if the caller already reports them.
        ax (matplotlib.axes.Axes, optional): An existing Axes object to plot on.
                                            If None, a new figure and axes are created.

    Returns:
        matplotlib.axes.Axes: The Axes object containing the plot.

    Raises:
        TypeError: If data is neither a DataFrame nor a two-item sequence.
        ValueError: If a column used is missing or repeated, or if the arrays have
            different lengths.
    """
    opt_default = {'dropna': True, 'report': True}
    opt = _options("opt", opt_default, opt)

    fmt_default = {
        'title': f"{y_col} vs {x_col}",
        'groupby': None,
        'marker': 'o',
        'linestyle': '',
        'ms': 6,
        'show': True,
        'legend': True,
        'grid': True
    }
    fmt = _options("fmt", fmt_default, fmt)
    if isinstance(data, pd.DataFrame):
        _warn_text(data, [x_col, y_col])
        data = _clean_components(data, [x_col, y_col], opt['report'])
    elif isinstance(data, (list, tuple)) and len(data) == 2:
        data = _clean_arrays(data, [x_col, y_col], opt['report'])
    return _draw_scatter(data, x_col, y_col, fmt, opt, ax)


def _draw_scatter(data: Union[pd.DataFrame, Sequence[np.ndarray]], x_col: str,
                  y_col: str, fmt: Dict[str, Any], opt: Dict[str, Any],
                  ax: Optional[plt.Axes]) -> plt.Axes:
    """
    Draw the plot of scatter, without the warnings about fmt, opt and the values.

    harker uses it to print these warnings only once, and not in every panel.

    Args:
        data, x_col, y_col, ax: As in scatter.
        fmt: Complete formats of scatter. 'groupby' becomes None if it is not a column.
        opt: Complete options of scatter.
    """
    if isinstance(data, pd.DataFrame):
        _check_unique(data, [x_col, y_col, fmt['groupby']])
    elif isinstance(data, (list, tuple)) and len(data) == 2:
        # Without dropna, one x array can have several series (columns) of y
        _check_same_shape(["x_array", "y_array"], data, rows_only=not opt['dropna'])

    if ax is None:
        _, ax = plt.subplots()
    # Figure that contains ax, which may not be the active one. The second
    # .figure goes from a subfigure to its parent, the one with tight_layout.
    fig = ax.figure.figure

    if isinstance(data, pd.DataFrame):
        # Check if specified columns exist
        required_cols = [x_col, y_col]
        if fmt['groupby'] is not None:
            if fmt['groupby'] in data.columns:
                # Grouping by x_col or y_col must not duplicate the column
                if fmt['groupby'] not in required_cols:
                    required_cols.append(fmt['groupby'])
            else:
                print(f"Warning: Grouping column '{fmt['groupby']}' not found. Plotting all data together.")
                fmt['groupby'] = None # Reset groupby if column not found

        missing_cols = [col for col in required_cols if col not in data.columns]
        if missing_cols:
            raise ValueError(f"Required columns not found in DataFrame: {', '.join(missing_cols)}")

        # Select relevant data and handle NaNs
        plot_data = data[required_cols].copy()
        Nrows_orig = plot_data.shape[0]

        # Define columns to check for NaNs based on plotting requirements
        nan_check_cols = [x_col, y_col]
        if Nrows_orig > 0:
            Nrows_nan = plot_data[nan_check_cols].isnull().any(axis=1).sum()
        else:
            Nrows_nan = 0

        if Nrows_nan > 0 and opt['dropna']:
            plot_data = plot_data.dropna(subset=nan_check_cols)
        if Nrows_nan > 0 and opt['report']:
            print(_missing_message(Nrows_nan, Nrows_orig, nan_check_cols, opt['dropna']))

        # Plotting logic
        if fmt['groupby'] is not None:
            # Use every group in data, not only those left after dropping samples
            colors = _group_colors(data[fmt['groupby']])

            try:
                for name, group in plot_data.groupby(fmt['groupby']):
                    color = colors[name]
                    ax.plot(group[x_col], group[y_col], label=name,
                            marker=fmt['marker'], linestyle=fmt['linestyle'], ms=fmt['ms'], color=color)
                # Without samples there is nothing to put in the legend
                if fmt['legend'] and ax.get_legend_handles_labels()[0]:
                    # Place legend outside plot area if possible, adjust as needed
                    ax.legend(bbox_to_anchor=(1.02, 1.0), loc='upper left', borderaxespad=0.)
                    # Adjust layout to prevent legend overlap
                    fig.tight_layout(rect=[0, 0, 0.85, 1]) # Adjust right boundary to make space for legend
            except Exception as e:
                 print(f"An error occurred during grouped plotting: {e}")
                 # Fallback or re-raise depending on desired robustness
                 ax.plot(plot_data[x_col], plot_data[y_col], label='All data (grouped plot failed)',
                        marker=fmt['marker'], linestyle=fmt['linestyle'], ms=fmt['ms'])
        else:
            ax.plot(plot_data[x_col], plot_data[y_col],
                    marker=fmt['marker'], linestyle=fmt['linestyle'], ms=fmt['ms'])

        # Set labels and title
        ax.set_xlabel(x_col)
        ax.set_ylabel(y_col)
        ax.set_title(fmt['title'])
        if fmt['grid']:
            ax.grid(True, linestyle='--', alpha=0.6) # Add a light grid for better readability

    elif isinstance(data, (list, tuple)) and len(data) == 2:
        x_data = _to_float(data[0])
        y_data = _to_float(data[1])
        
        if opt['dropna']:
            valid = ~(np.isnan(x_data) | np.isnan(y_data))
            x_data = x_data[valid]
            y_data = y_data[valid]

        ax.plot(x_data, y_data, marker=fmt['marker'], linestyle=fmt['linestyle'], ms=fmt['ms'])
        
        ax.set_xlabel(x_col)
        ax.set_ylabel(y_col)
        ax.set_title(fmt['title'])
        if fmt['grid']:
            ax.grid(True, linestyle='--', alpha=0.6)
    else:
        raise TypeError("Input data must be a pandas DataFrame or a sequence of two 1D numpy arrays: [x_array, y_array]")

    if fmt['show']:
        # If legend was potentially added outside, ensure layout is adjusted before showing
        if fmt.get('groupby') is not None and isinstance(data, pd.DataFrame):
             try:
                 # Ensure tight_layout is called again in case it wasn't called due to plotting error
                 fig.tight_layout(rect=[0, 0, 0.85, 1])
             except Exception: # Handle cases where figure might not be valid
                 pass
        else:
             try:
                 fig.tight_layout()
             except Exception:
                 pass
        plt.show()

    return ax
