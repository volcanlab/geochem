#!/usr/bin/env python

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.cm as cm
from typing import Union, List, Tuple, Optional, Any, Dict, Sequence

from ._common import (_arrays_to_frame, _check_same_shape, _check_unique, _finite,
                      _group_colors, _missing_message)
from ..parameters import getnames_major, getvalues_IB71xy
from ..utils import _to_float, closure

def convert_abc_to_xy(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """
    x, y = convert_abc_to_xy(a, b, c)

    Convert the a, b, c coordinates of a triangle to x, y coordinates
    in the triangle plot.

    The triangle is defined by the vertices a, b, c, which are
    respectively the points (0,0), (0.5, sqrt(3)/2), (1,0); 
    a is the component on the bottom-left side, b is the component on 
    the top-middle side, and c is the component on the bottom-right side.

    a, b and c must be 1D numpy arrays
    """
    s = 2*(a+b+c)
    x = (b+(2*c))/s
    y = b*np.sqrt(3)/s
    return x, y

def triangle(fmt: Optional[Dict[str, Any]] = None, ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    triangle(fmt=None, ax=None)
    
    This function draws a triangle with labels at the vertices
    specified in the dictionary *fmt*.
    If *verts* is None in *fmt*, no labels are added to the plot.

    fmt_default = { 'title':None,
                    'verts':('X','Y','Z'),
                    'vertsize':12, #fontsize of labels in vertices
                    'fmt_plt': {'linestyle':'solid', 'color':'black'},
                    'show':False   #whether it shows it (plt.show)   
                }    
    """
    fmt_default = { 'title':None,
                    'verts':('X','Y','Z'),
                    'vertsize':12, #fontsize of labels in vertices
                    'fmt_plt': {'linestyle':'solid', 'color':'black'},
                    'show':False   #whether it shows the plot (plt.show)   
                    }
    if fmt is None: fmt = {}
    for key in fmt_default:
        if key not in fmt:
            fmt[key] = fmt_default[key]

    if ax is None:
        fig = plt.figure()
        ax  = fig.add_subplot(111)

    ax.set_frame_on(False)

    ax.plot((0, 1), (0, 0), **fmt['fmt_plt'])
    ax.plot((1, 0.5), (0, 0.86603), **fmt['fmt_plt'])
    ax.plot((0.5, 0), (0.86603, 0), **fmt['fmt_plt'])

    # Add names in the corners
    h1 = fmt['vertsize']/500 * len(fmt['verts'][0])
    h2 = (fmt['vertsize']/500 * len(fmt['verts'][1]))/2
    ax.text(-0.025-h1 , -0.02, fmt['verts'][0], fontsize=fmt['vertsize'])
    ax.text(0.5-h2   ,  0.89, fmt['verts'][1], fontsize=fmt['vertsize'])
    ax.text(1.02     , -0.02, fmt['verts'][2], fontsize=fmt['vertsize'])

    ax.set_xticks([])
    ax.set_yticks([])

    ax.set_aspect("equal")
    
    ax.set_xlim(-0.1, 1.1)
    ax.set_ylim(-0.1, 1.)

    if fmt['title'] is not None:
        ax.set_title(fmt['title'])

    if fmt['show']:
        plt.show()
    return ax

def tridata(x: np.ndarray = None, y: np.ndarray = None, z: np.ndarray = None, fmt: Optional[Dict[str, Any]] = None, ax: Optional[plt.Axes] = None) -> Optional[plt.Axes]:
    """
    tridata(x, y, z, fmt=None, ax=None)
    
    This function plots 3-component compositional data: x, y, z
    
    Inputs
        x, y, z Numpy 1D arrays
        fmt: dictionary for changing the default format of the elements in the diagram

    fmt_default =  {'fmt_str':None,
                    'fmt_plt': {'marker':'o', 'linestyle':'', 'ms':6},
                    'label': None,
                    'show':True
                    }
    """
    fmt_default =  {'fmt_str':None,
                    'fmt_plt': {'marker':'o', 'linestyle':'', 'ms':6},
                    'label': None,
                    'show':True
                    }
    if fmt is None: fmt = {}
    for key in fmt_default:
        if key not in fmt:
            fmt[key] = fmt_default[key]

    if (x is not None) and (y is not None) and (z is not None):

        if ax is None:
            fig = plt.figure()
            ax  = fig.add_subplot(111)

            ax.set_frame_on(False)
            ax.set_xticks([])
            ax.set_yticks([])

            ax.set_aspect("equal")
            
            ax.set_xlim(-0.1, 1.1)
            ax.set_ylim(-0.1, 1.)

        xt, yt = convert_abc_to_xy(x, y, z)
        
        if fmt['fmt_str'] is None:
            ax.plot(xt,yt, label=fmt['label'], **fmt['fmt_plt'])
        else:
            ax.plot(xt,yt, fmt['fmt_str'], label=fmt['label'])

        if fmt['show']:
            plt.show()
        return ax
    else:
        print("No data provided to plot")
        return ax

def AFM(data: Union[pd.DataFrame, Sequence[np.ndarray]] = None, fmt: Optional[Dict[str, Any]] = None, opt: Optional[Dict[str, Any]] = None, ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    AFM(data=None, fmt=None, opt=None, ax=None)

    Creates the AFM diagram and plots the data given in df.
    The data must be in the format of a pandas DataFrame with the structure
    explained in the README.md file OR a sequence of three 1D numpy arrays
    [A, F, M] for the ternary plot components. 
    If a DataFrame, the following four fields must be present: 'Na2O','K2O','FeOT','MgO'.

    The fmt dictionary can change the default format of the elements in the diagram. 
    fmt_default =  {'title': "",
                    'verts':('A','F','M'),
                    'vertsize':12, #fontsize of labels in vertices
                    'groupby':None,
                    'fmt_str':None,
                    'fmt_plt': {'marker':'o', 'linestyle':'', 'ms':6},
                    'show':True
                    }

    The opt dictionary can change the default behaviour/procedure.
    opt_default =  {'closure':True,   
                    'dropna':True,
                    'I&B71':True
                    }    

    Raises ValueError if a column used is repeated, or if the arrays have
    different shapes.
    """
    fmt_default =  {'title':"",
                    'verts':('A','F','M'),
                    'vertsize':12, 
                    'groupby':None,
                    'fmt_str':None,
                    'fmt_plt': {'marker':'o', 'linestyle':'', 'ms':6},
                    'show':True
                    }
    if fmt is None: fmt = {}
    for key in fmt_default:
        if key not in fmt:
            fmt[key] = fmt_default[key]

    opt_default =  {'closure':True, 
                    'dropna':True,
                    'I&B71':True
                    }
    if opt is None: opt = {}
    for key in opt_default:
        if key not in opt:
            opt[key] = opt_default[key]

    if isinstance(data, pd.DataFrame):
        # The other oxides are only used to normalize
        used = getnames_major() if opt['closure'] else ['Na2O', 'K2O', 'FeOT', 'MgO']
        _check_unique(data, used + [fmt['groupby']])
    elif isinstance(data, (list, tuple)) and len(data) == 3:
        _check_same_shape(['A', 'F', 'M'], data)

    if ax is None:
        fig = plt.figure()
        ax  = fig.add_subplot(111)

    # Draw the triangle
    fmt_fig = fmt.copy()
    fmt_fig['show'] = False
    fmt_fig['fmt_plt'] = {'linestyle':'solid', 'color':'black'}
    triangle(fmt=fmt_fig, ax=ax)

    # Draw the Irvine and Baragar's line 
    if opt['I&B71']:
        x,y = getvalues_IB71xy()
        ax.plot(x,y, label='Irvine & Baragar (1971)', 
                color='black', linestyle='-', linewidth=1)

    MAJOR_OXIDES = getnames_major()
    
    if isinstance(data, pd.DataFrame):     # Check that the data is in format of pandas Dataframe

        df_major = data[MAJOR_OXIDES].copy()

        #apply closure to the data
        if opt['closure']: 
            df_major = closure(df_major, 100)
        else:
            print("Major elements have not been normalized (closed) to 100 wt before plotting.")

        df_major = df_major[['Na2O','K2O','FeOT','MgO']]

        if fmt['groupby'] is not None:
            if fmt['groupby'] in data.columns:
                # Its own name could be that of an oxide, already closed, or 'alcalis'
                column_label = '_group'
                df_major[column_label] = data[fmt['groupby']]
            else:
                print(f"No column with the name {fmt['groupby']}")
                fmt['groupby'] = None

        #total number of samples
        Nrows_orig = df_major.shape[0]
        #samples with NaN values
        Nrows_nan  = df_major.isnull().any(axis=1).sum()

        #drop samples with NaN
        if Nrows_nan>0 and opt['dropna']: 
            df_major.dropna(inplace=True)
            print(f"{Nrows_nan} samples of a total of {Nrows_orig} have been removed for having missing values.")
        elif Nrows_nan>0:
            print(f"{Nrows_nan} samples with missing values have been kept for plotting.")

        #create new column with alcalis from closed data
        df_major['alcalis'] = df_major['Na2O'] + df_major['K2O']

        #scatter plot A-F-M
        if fmt['groupby'] is not None:
            unique_groups = df_major[column_label].unique()
            try:
                cmap = cm.get_cmap('tab10') if len(unique_groups) <= 10 else cm.get_cmap('viridis')
            except AttributeError:
                cmap = plt.colormaps['tab10'] if len(unique_groups) <= 10 else plt.colormaps['viridis']
            colors = cmap(np.linspace(0, 1, len(unique_groups)))
            
            # Group by the Series: the index could have the same name as the column
            for i, (name, group) in enumerate(df_major.groupby(df_major[column_label])):
                A = group.alcalis
                F = group.FeOT
                M = group.MgO
                
                xt, yt = convert_abc_to_xy(A, F, M)
                color = colors[i]
                
                if fmt['fmt_str'] is None:
                    ax.plot(xt, yt, label=name, color=color, **fmt['fmt_plt'])
                else:
                    ax.plot(xt, yt, fmt['fmt_str'], label=name, color=color)

            ax.legend(bbox_to_anchor=(1.02, 1.05), loc='upper left')
        else:
            A = df_major.alcalis
            F = df_major.FeOT
            M = df_major.MgO

            xt, yt = convert_abc_to_xy(A, F, M)

            ax.plot(xt,yt, label='All data', **fmt['fmt_plt'])

    elif isinstance(data, (list, tuple)) and len(data) == 3:
        A = _to_float(data[0])
        F = _to_float(data[1])
        M = _to_float(data[2])
        
        if opt['dropna']:
            valid = ~(np.isnan(A) | np.isnan(F) | np.isnan(M))
            A = A[valid]
            F = F[valid]
            M = M[valid]

        xt, yt = convert_abc_to_xy(A, F, M)
        if fmt['fmt_str'] is None:
            ax.plot(xt, yt, label='All data', **fmt['fmt_plt'])
        else:
            ax.plot(xt, yt, fmt['fmt_str'], label='All data')
    else:
        if data is not None:
            raise TypeError("Input data must be a pandas DataFrame or a sequence of three 1D numpy arrays: [A, F, M]")

    if fmt['show']:
        plt.show()
    return ax


def triangle_lineplot(icomp: int = 0, perc: Union[float, List[float], np.ndarray] = 0.5, dl: float = 0.01, fmt: Optional[Dict[str, Any]] = None, returnline: bool = False, ax: Optional[plt.Axes] = None) -> Optional[np.ndarray]:
    """
    x = triangle_lineplot(icomp=0, perc=0.5, dl=0.01, fmt=None, returnline=False)
    
    This function draws lines parallel to the sides of the triangle, at 
    percentages specified as fractions (0-1) in *perc*.
    
    Input 
        icomp: the index 0,1 or 2 of the component opposite to this line 
        perc: list/tuple/numpy 1darray with the percentages at which the lines are drawn
        dl: resolution of the line, as a sequence of points
        fmt: dictionary with detailed formatting 
        returnline: whether the function returns the line
        ax: figure axis to draw the lines on

    fmt_default =  {'fmt_str':None,
                    'fmt_plt': {'marker':'', 'linestyle':'solid', 'ms':6, 'color':'black'},
                    'label': None,
                    'show':False
                    }

    Output
        x (only if returnline is True) is a Numpy array with the points 
        that create the line(s)
    """
    fmt_default =  {'fmt_str':None,
                    'fmt_plt': {'marker':'', 'linestyle':'solid', 'ms':6},
                    'label': None,
                    'show':False
                    }
    if fmt is None: fmt = {}
    for key in fmt_default:
        if key not in fmt:
            fmt[key] = fmt_default[key]

    l  = np.arange(0.+dl, 1., dl)

    if isinstance(perc, (float, int)):
        perc = [perc]
        
    for p in perc:
        X  = np.array([[1.,0.,0.]])
        for v1 in l:
            if icomp == 0:
                row = (p, (1.-p)*v1, (1.-p)*(1.-v1))
            elif icomp == 1:
                row = ((1.-p)*v1, p, (1.-p)*(1.-v1))
            else:
                row = ((1.-p)*v1, (1.-p)*(1.-v1), p)
            X = np.vstack([X, row])
        X = np.delete(X, 0, 0)

        if not returnline:
            tridata(X[:,0], X[:,1], X[:,2], fmt=fmt, ax=ax)

    if returnline:
        return X


def triangle_boundary(points: Sequence[Sequence[float]],
                      fmt: Optional[Dict[str, Any]] = None,
                      ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Draw a line, such as the boundary of a field, through ternary points.

    Args:
        points: Two or more points (left, top, right), joined in this order by
            straight segments. Each one can be in %, fractions or any other unit,
            because only the proportions matter. If the diagram multiplies the
            components by factors, as in ternary, the points are the values after
            multiplying. Repeat the first point at the end to close a field.
        fmt: Overrides for 'fmt_plt' (properties of the line, added to the
            defaults: solid, black, linewidth 1), 'label' (None) and 'show'
            (False by default). It is not modified.
        ax: Axes with the triangle. If None, a new figure is created with a
            triangle without names.

    Returns:
        The Axes containing the line.

    Raises:
        ValueError: If points is not a sequence of two or more points with three
            values, or if a point has missing, infinite or negative values, or
            only zeros.
    """
    fmt_default = {"fmt_plt": {}, "label": None, "show": False}
    fmt = {**fmt_default, **(fmt or {})}
    fmt_plt = {"linestyle": "solid", "color": "black", "linewidth": 1,
               **fmt["fmt_plt"]}

    values = np.array(points, dtype=float)
    if values.ndim != 2 or values.shape[0] < 2 or values.shape[1] != 3:
        raise ValueError("points must have two or more points (left, top, right)")
    if not np.isfinite(values).all() or (values < 0).any() or (
        values.sum(axis=1) <= 0
    ).any():
        raise ValueError("points must have finite values, not negative, and at least "
                         "one of the three must be greater than zero")

    if ax is None:
        ax = triangle(fmt={"verts": ("", "", ""), "show": False})
    ax.plot(*convert_abc_to_xy(*values.T), label=fmt["label"], **fmt_plt)

    if fmt["show"]:
        plt.show()
    return ax


def _vertex_name(column: Any, factor: float) -> str:
    """Return the name of a vertex with its factor, such as 'Ti/100' or 'Y*3'."""
    if factor == 1:
        return str(column)
    divisor = 1 / factor
    if divisor > 1 and np.isclose(divisor, round(divisor), rtol=1e-9, atol=0):
        return f"{column}/{round(divisor)}"
    return f"{column}*{factor:g}"


def ternary(data: Union[pd.DataFrame, Sequence[np.ndarray]],
            columns: Sequence[str],
            fmt: Optional[Dict[str, Any]] = None,
            opt: Optional[Dict[str, Any]] = None,
            ax: Optional[plt.Axes] = None) -> plt.Axes:
    """
    Plot any three components on a ternary diagram.

    Each component is multiplied by its factor, and the three results are
    normalized to their sum. For this reason, normalizing the analyses to 100 wt%
    before does not change the diagram. The three components must have the same
    units, unless the factors convert them.

    Args:
        data: DataFrame with the three numeric columns, or a sequence of three 1D
            arrays in the order of the vertices: [left, top, right]. It is not
            modified. Infinite values are treated as missing.
        columns: Names of the left, top and right components, in this order. They
            are columns of the DataFrame, or only names if data is a sequence.
        fmt: Overrides for these keys. It is not modified.
            'title': title of the diagram ("").
            'verts': names of the three vertices. By default (None), the names of
                the components with their factors, such as 'Ti/100' or 'Y*3'.
            'vertsize': font size of the names of the vertices (12).
            'triangle': draw the triangle, its title and its names (True). Use
                False to add samples to an ax that already has a triangle.
            'groupby': column used to color the samples by group (None).
            'marker', 'linestyle', 'ms': symbols of the samples ("o", "", 6).
            'legend': add a legend when using groupby (True).
            'show': call plt.show() at the end (True).
        opt: Overrides for these keys. It is not modified.
            'factors': three positive numbers that multiply the left, top and
                right components ((1, 1, 1)).
            'dropna': drop samples with missing values (True). Samples with
                negative values, or with the three components equal to zero, are
                never plotted.
            'report': print how many samples have missing or invalid values (True).
                Use False if the caller already reports them.
        ax: Axes to draw on. If None, a new figure is created, always with the
            triangle.

    Returns:
        The Axes containing the plot. Use triangle_boundary to add boundaries.

    Raises:
        TypeError: If data is neither a DataFrame nor a three-item sequence.
        ValueError: If columns, 'verts' or 'factors' do not have three valid
            items, if a column (also that of 'groupby') is repeated, if one of
            the three is missing, or if the arrays are not 1D or have different
            lengths.
    """
    fmt_default = {"title": "", "verts": None, "vertsize": 12, "triangle": True,
                   "groupby": None, "marker": "o", "linestyle": "", "ms": 6,
                   "legend": True, "show": True}
    opt_default = {"factors": (1, 1, 1), "dropna": True, "report": True}
    fmt = {**fmt_default, **(fmt or {})}
    opt = {**opt_default, **(opt or {})}

    if not pd.api.types.is_list_like(columns, allow_sets=False) or (
        len(columns) != 3 or len(set(columns)) != 3
    ):
        raise ValueError("columns must have three different names: [left, top, right]")
    columns = list(columns)
    factors = np.array(opt["factors"], dtype=float)
    if factors.shape != (3,) or not (np.isfinite(factors) & (factors > 0)).all():
        raise ValueError("opt['factors'] must have three positive numbers")
    verts = fmt["verts"]
    if verts is None:
        verts = [_vertex_name(*item) for item in zip(columns, factors)]
    elif isinstance(verts, str) or len(verts) != 3:
        raise ValueError("fmt['verts'] must have three names: [left, top, right]")

    if isinstance(data, pd.DataFrame):
        missing_cols = [str(col) for col in columns if col not in data.columns]
        if missing_cols:
            raise ValueError(f"Required columns not found: {', '.join(missing_cols)}")
        _check_unique(data, columns + [fmt["groupby"]])
        values = _finite(data[columns]).reset_index(drop=True)
    elif isinstance(data, (list, tuple)) and len(data) == 3:
        values = _arrays_to_frame(columns, data)
    else:
        raise TypeError("data must be a DataFrame or a sequence [left, top, right]")

    total = len(values)
    missing = values.isnull().any(axis=1)
    # Otherwise they would be drawn outside the triangle or divided by zero
    invalid = ~missing & ((values < 0).any(axis=1) | (values.sum(axis=1) <= 0))
    if missing.any() and opt["report"]:
        print(_missing_message(missing.sum(), total, columns, opt["dropna"]))
    if invalid.any() and opt["report"]:
        print(f"{invalid.sum()} samples out of {total} have negative values, or only "
              "zeros, and are not plotted.")
    values = values[~(invalid | missing) if opt["dropna"] else ~invalid] * factors

    groupby = fmt["groupby"]
    if groupby is not None and not (
        isinstance(data, pd.DataFrame) and groupby in data.columns
    ):
        print(f"Warning: Grouping column '{groupby}' not found. "
              "Plotting all data together.")
        groupby = None

    if ax is None or fmt["triangle"]:
        ax = triangle(fmt={"title": fmt["title"], "verts": verts,
                           "vertsize": fmt["vertsize"], "show": False}, ax=ax)
        # triangle estimates the width of the names from their number of letters.
        # Aligning them is exact, also for long names and for mathtext.
        left, top, _ = ax.texts[-3:]
        left.set(x=-0.025, ha="right")
        top.set(x=0.5, ha="center")

    fmt_plt = {key: fmt[key] for key in ("marker", "linestyle", "ms")}
    if groupby is None:
        tridata(*values.to_numpy().T, fmt={"fmt_plt": fmt_plt, "show": False}, ax=ax)
    else:
        groups = data[groupby].reset_index(drop=True)
        # Every group has a color, also those without valid samples
        colors = _group_colors(groups)
        groups = groups[values.index]
        ungrouped = groups.isnull().sum()
        if ungrouped > 0:
            print(f"{ungrouped} samples out of {total} have no '{groupby}' "
                  "value and are not plotted.")
        for name, group in values.groupby(groups, observed=True):
            tridata(*group.to_numpy().T,
                    fmt={"label": name, "show": False,
                         "fmt_plt": {**fmt_plt, "color": colors[name]}}, ax=ax)
        if fmt["legend"] and ax.get_legend_handles_labels()[0]:
            # In the empty corner to the right of the top vertex
            ax.legend(bbox_to_anchor=(0.8, 1.0), loc="upper left", borderaxespad=0.)

    if fmt["show"]:
        plt.show()
    return ax
