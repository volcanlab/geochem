"""
Compositional data analysis (Aitchison geometry) of tables and single compositions.

Every function accepts one composition (1D) or a table with samples in the rows and
components in the columns (2D), and the result has the same dimensions. The labels of a
DataFrame or a Series are kept.

Negative and infinite values are not possible in a composition: they are taken as missing
(NaN), and a warning says in which components and samples. A negative loss on ignition (a
component labeled LOI) can be real, but it is not part of a composition: it is also taken
as missing, and its warning explains it. Leave LOI out to calculate these samples.
"""

import operator
from decimal import Decimal
from numbers import Real
from typing import Any, Callable, List, Optional, Union

import numpy as np
import pandas as pd

from ..utils import _discard_impossible, _discard_loss

Composition = Union[List[float], np.ndarray, pd.Series, pd.DataFrame]
Result = Union[np.ndarray, pd.Series, pd.DataFrame]


def _is_numeric(column: pd.Series) -> bool:
    """Tell if a column has only real numbers and missing values, without booleans."""
    if (pd.api.types.is_bool_dtype(column.dtype)
            or pd.api.types.is_complex_dtype(column.dtype)):
        return False
    if pd.api.types.is_numeric_dtype(column.dtype):
        return True
    # timedelta64 is a NumPy integer, but it is a duration
    return all(isinstance(value, (Real, Decimal))
               and not isinstance(value, (bool, np.timedelta64))
               for value in column.dropna())


def _to_floats(column: pd.Series) -> np.ndarray:
    """Return a new array with the values of a numeric column; the missing are NaN."""
    if not pd.api.types.is_numeric_dtype(column.dtype):  # it can have pd.NA
        column = column.astype(object).where(column.notna(), np.nan)
    return np.array(column.to_numpy(dtype=float, na_value=np.nan))


def _names(data: Composition) -> Optional[List[Any]]:
    """Return the labels of the components, or None if data does not have them."""
    if isinstance(data, pd.DataFrame):
        return data.columns.tolist()
    return data.index.tolist() if isinstance(data, pd.Series) else None


def _index(names: List[Any]) -> pd.Index:
    """Return names as an Index: unlike a list, it can compare NaN and pd.NA."""
    return pd.Index(names, dtype=object, tupleize_cols=False)


def _read(data: Composition, positive: bool = False, name: str = "c1",
          components: bool = True) -> np.ndarray:
    """
    Return the compositions as a new float array, after checking them.

    Args:
        data: One composition, or a table with compositions in the rows.
        positive: Reject zeros too, for the functions that need logarithms.
        name: Name of the argument in the messages.
        components: The labels of a Series are components, so they cannot be repeated.

    Returns:
        1D or 2D array. Missing values, also pd.NA and masked ones, are NaN, and also
        the negative and infinite ones, after a warning.

    Raises:
        ValueError: If a component is repeated, if there are values that are not
            numeric, if the dimensions are not valid, or if there are zeros (with
            positive) or samples whose total is zero.
    """
    names = _names(data)
    if names is not None and components:
        labels = _index(names)
        repeated = labels[labels.duplicated()].unique()
        if len(repeated) > 0:
            raise ValueError(f"Repeated components: {', '.join(map(repr, repeated))}. "
                             "Each one must be given only once")

    advice = ". Select only the components, and convert the text with preproc() before"
    if isinstance(data, pd.DataFrame):
        columns = [data.iloc[:, i] for i in range(data.shape[1])]
        text = [label for label, column in zip(names, columns)
                if not _is_numeric(column)]
        if text:
            raise ValueError("Columns that are not numeric: "
                             f"{', '.join(map(repr, text))}{advice}")
        values = np.empty(data.shape)
        for i, column in enumerate(columns):
            values[:, i] = _to_floats(column)
    else:
        # np.asarray makes numbers of the booleans of a mixed list, and of the dates
        if isinstance(data, (list, tuple)) and any(
                getattr(getattr(row, "dtype", None), "kind", "") in tuple("bcmM")
                for row in data):
            raise ValueError(f"{name} has values that are not numeric{advice}")
        raw = (np.asarray(data) if isinstance(data, (np.ndarray, pd.Series))
               else np.asarray(data, dtype=object))
        flat = data if isinstance(data, pd.Series) else pd.Series(raw.ravel())
        if not _is_numeric(flat):
            raise ValueError(f"{name} has values that are not numeric{advice}")
        values = _to_floats(flat).reshape(raw.shape)
        if isinstance(data, np.ma.MaskedArray):
            values[np.ma.getmaskarray(data)] = np.nan

    if values.ndim not in (1, 2):
        raise ValueError(f"{name} must be one composition (1D) or a table with samples "
                         "in the rows (2D)")
    if values.shape[-1] == 0:
        raise ValueError(f"{name} has no components")

    values = _clean(values, data, name, components)
    problem = "zero" if positive else "total of zero"
    wrong = values == 0 if positive else (values == 0).all(axis=-1, keepdims=True)
    if wrong.any():
        more = f" and {wrong.sum() - 1} more" if wrong.sum() > 1 else ""
        place = _place(data, np.argwhere(wrong)[0], positive)
        hint = (". Logarithms need positive values: replace the zeros before, "
                "or leave out these samples or components") if positive else ""
        raise ValueError(f"{name} is not a valid composition: {problem}{place}"
                         f"{more}{hint}")
    return values


def _clean(values: np.ndarray, data: Composition, name: str,
           components: bool) -> np.ndarray:
    """
    Return the values without the negative and infinite ones, after a warning.

    A negative loss on ignition has its own warning, since it can be real.

    Args:
        values: Array of _read, with the values of data.
        data, name, components: As in _read.
    """
    if values.ndim == 1 and not components:  # a vector with the samples of a component
        index = data.index if isinstance(data, pd.Series) else None
        table = pd.DataFrame({name: values}, index=index)
    else:
        table = pd.DataFrame(np.atleast_2d(values))
        names = _names(data)
        if names is None:
            names = [f"column {i}" for i in range(table.shape[1])]
        table.columns = _index(names)
        if isinstance(data, pd.DataFrame):
            table.index = data.index
        table, _ = _discard_loss(
            table, "and the results that need them are NaN. To calculate them, select "
            "only the components.", source=name if name == "c2" else "",
            labels=isinstance(data, pd.DataFrame))
    labels = isinstance(data, (pd.DataFrame, pd.Series))
    return _discard_impossible(table, positions=not labels).to_numpy().reshape(
        values.shape)


def _place(data: Composition, position: np.ndarray, component: bool) -> str:
    """Describe the position of a value, with its labels if data has them."""
    names = _names(data)
    if isinstance(data, pd.DataFrame):
        text = f" in {names[position[1]]!r}" if component else ""
        return f"{text} (sample {data.index.tolist()[position[0]]!r})"
    if len(position) == 1:
        if not component:
            return ""
        return f" in {names[position[0]]!r}" if names else \
            f" in the position {position[0]}"
    column = f", column {position[1]}" if component else ""
    return f" in the row {position[0]}{column}"


def _check_total(k: Optional[float]) -> None:
    """Raise a ValueError if the closure constant is not a positive number."""
    if k is not None and (np.ndim(k) != 0 or not 0 < k < np.inf):
        raise ValueError(f"k must be a positive number, not {k!r}")


def _total(cn: np.ndarray, k: Optional[float] = None) -> float:
    """Return k, or the total of the composition if k is None."""
    if k is not None:
        return k
    with np.errstate(over="ignore"):
        total = cn.sum()
    if np.isinf(total):
        raise ValueError("The total of a sample is too large. Use closure before")
    return total


def _by_sample(function: Callable[[np.ndarray], np.ndarray], values: np.ndarray,
               size: int) -> np.ndarray:
    """Apply a function to a composition or to each row; it returns size values."""
    if values.ndim == 1:
        return function(values)
    result = np.empty((len(values), size))
    for i, row in enumerate(values):
        result[i] = function(row)
    return result


def _like(result: np.ndarray, data: Composition, drop: Optional[int] = None) -> Result:
    """
    Give the labels of data to the result, if data has them.

    Args:
        result: Array with the dimensions of data.
        data: Composition or table from which the result was calculated.
        drop: Position of the component that the result does not have, if any.
    """
    if not isinstance(data, (pd.DataFrame, pd.Series)):
        return result
    labels = data.columns if isinstance(data, pd.DataFrame) else data.index
    if drop is not None:
        labels = labels.delete(drop)
    if isinstance(data, pd.DataFrame):
        return pd.DataFrame(result, index=data.index, columns=labels)
    return pd.Series(result, index=labels, name=data.name)


def closure1(cn: Union[List[float], np.ndarray], k: float = 1.0) -> np.ndarray:
    """
    Close one composition, a list or a 1D array.

    Args:
        cn: Composition.
        k: Sum of the components of the result.

    Returns:
        1D array that sums to k. It is NaN if any component is missing, also a negative
        or infinite one, which is reported with a warning.

    Raises:
        ValueError: If the total of cn is zero.
    """
    cn = np.asarray(cn, dtype=float)
    if ((cn < 0) | np.isinf(cn)).any():
        cn = _clean(cn, cn, "cn", components=True)
    largest = cn.max()
    if largest == 0:
        raise ValueError(f"The vector {cn} is not a composition (its total is zero)")
    scaled = cn / largest  # so the total and the product by k cannot overflow
    return scaled / scaled.sum() * k


def _close_logarithms(logarithms: np.ndarray, k: float) -> np.ndarray:
    """Close the composition with these logarithms; that of a zero is -inf."""
    largest = logarithms.max()
    if largest == -np.inf:
        raise ValueError("The result is not a composition (its total is zero)")
    return closure1(np.exp(logarithms - largest), k)


def closure(c1: Composition, k: float = 1.0) -> Result:
    """
    Apply a closure constant to compositions: each one sums to k.

    Args:
        c1: Composition (list, 1D array or Series), or table with compositions in the
            rows (list of lists, 2D array or DataFrame with numeric columns). It is
            not modified.
        k: Closure constant, 1 by default.

    Returns:
        New array with the dimensions of c1, or DataFrame or Series with its labels.
        A sample with any missing value, also a negative or infinite one, is NaN:
        missing is never taken as zero.

    Raises:
        ValueError: If c1 has samples whose total is zero, values that are not numeric
            (text, dates, booleans), or repeated components, or if k is not a positive
            number.
    """
    _check_total(k)
    values = _read(c1)
    result = _by_sample(lambda cn: closure1(cn, k), values, values.shape[-1])
    return _like(result, c1)


def geom(x: Union[List[float], np.ndarray, pd.Series]) -> float:
    """
    Calculate the geometric mean of a vector.

    Args:
        x: List, 1D array or Series of positive values. A table of only one row or
            one column is also accepted.

    Returns:
        The geometric mean, or NaN if any value is missing, negative or infinite.

    Raises:
        ValueError: If x has zeros, or if it is a table; use centrec for the geometric
            mean of each component.
    """
    # The labels of a Series can be samples here, and they can be repeated
    values = _read(x, positive=True, name="x", components=False)
    if values.ndim == 2 and 1 not in values.shape:
        raise ValueError("geom needs only one vector. Use centrec for the center of a "
                         "table")
    if values.size == 0:
        raise ValueError("x has no values")
    return np.exp(np.mean(np.log(values)))


def centrec(X: Union[List[List[float]], np.ndarray, pd.DataFrame]
            ) -> Union[np.ndarray, pd.DataFrame]:
    """
    Calculate the center of a set of compositions.

    The center is the closed geometric mean of each component. Its total is that of the
    first sample; if the samples have different totals, a warning is printed.

    Args:
        X: Table with samples in the rows and components in the columns. It is not
            modified.

    Returns:
        Array of one row, or DataFrame of one row, 'center', with the columns of X.
        It is NaN if any value of X is missing, negative or infinite.

    Raises:
        ValueError: If X is not a table with samples, or if it has zeros, or columns
            that are repeated or not numeric.
    """
    values = _read(X, positive=True, name="X")
    if values.ndim != 2:
        raise ValueError("X must be a table with samples in the rows (2D)")
    if len(values) == 0:
        raise ValueError("X has no samples")

    totals = np.array([_total(row) for row in values])
    if totals.max() - totals.min() > 1e-3 * totals.max():
        print(f"Warning: the samples have different totals ({totals.min():g} to "
              f"{totals.max():g}). The center has the total of the first one, "
              f"{totals[0]:g}; use closure before to choose another.")
    center = closure1([geom(component) for component in values.T], totals[0])
    center = center.reshape(1, -1)
    if isinstance(X, pd.DataFrame):
        return pd.DataFrame(center, index=["center"], columns=X.columns)
    return center


def _match(a2: np.ndarray, c1: Composition, c2: Composition) -> np.ndarray:
    """
    Return the values of c2 in the order of the components of c1, if both have names.

    The labels 0, 1, 2..., which pandas writes when there are no names, are positions,
    except if the other composition has the same ones in another order.
    """
    names, own = _names(c1), _names(c2)
    if names is None or own is None:
        return a2
    labels, others = _index(names), _index(own)
    if labels.equals(others):
        return a2
    order = others.get_indexer(labels)  # -1 if a label is not in the others
    if (order >= 0).all():
        return a2[order]
    positions = _index(list(range(len(names))))
    if labels.equals(positions) or others.equals(positions):
        return a2
    raise ValueError(f"c1 and c2 must have the same components: {names} and {own}")


def pertur(c1: Composition, c2: Composition, k: Optional[float] = None) -> Result:
    """
    Perturb the compositions of c1 by the composition c2.

    The perturbation is the closed product, component by component. To subtract c2,
    use its inverse, power(c2, -1).

    Args:
        c1: Composition or table of compositions, as in closure. It is not modified.
        c2: One composition, with the same components as c1. If both have names (a
            DataFrame or a Series), the components are matched by name; otherwise, by
            position. A DataFrame must have only one row.
        k: Closure constant of the result. If None, each sample keeps the total that
            it has in c1; the total of c2 has no effect.

    Returns:
        New array with the dimensions of c1, or DataFrame or Series with its labels.
        A sample with any missing value is NaN.

    Raises:
        ValueError: If c2 is not one composition with the components of c1, if k is
            not a positive number, or if the values are not valid, as in closure.
    """
    def pertur1(a1: np.ndarray) -> np.ndarray:
        """Perturb one composition by c2."""
        with np.errstate(divide="ignore"):  # the logarithm of zero is -inf
            logarithms = np.log(a1) + np.log(a2)
        return _close_logarithms(logarithms, _total(a1, k))

    _check_total(k)
    values = _read(c1)
    a2 = _read(c2, name="c2")
    size = values.shape[-1]
    # A DataFrame of one column has its names in the index, where they would be ignored
    if (a2.size != size or (a2.ndim == 2 and 1 not in a2.shape)
            or (isinstance(c2, pd.DataFrame) and len(c2) != 1)):
        raise ValueError(f"c2 must be one composition with {size} components, as c1; "
                         f"its shape is {a2.shape}")
    a2 = _match(a2.ravel(), c1, c2)
    return _like(_by_sample(pertur1, values, size), c1)


def power(c1: Composition, p: float = 1.0, k: Optional[float] = None) -> Result:
    """
    Apply the power operation to compositions.

    Args:
        c1: Composition or table of compositions, as in closure. It is not modified.
        p: Exponent, the same for all the components.
        k: Closure constant of the result. If None, each sample keeps its total.

    Returns:
        New array with the dimensions of c1, or DataFrame or Series with its labels.
        A sample with any missing value is NaN.

    Raises:
        ValueError: If p is not a finite number, if k is not a positive number, if
            there are zeros and p is not positive, or if the values are not valid, as
            in closure.
    """
    def power1(cn: np.ndarray) -> np.ndarray:
        """Apply the power operation to one composition."""
        with np.errstate(divide="ignore", over="ignore"):
            logarithms = np.log(cn)
            # Relative to the component that will be the largest: only the others,
            # which are then negligible, can reach -inf
            largest = logarithms.max() if p > 0 else logarithms.min()
            logarithms = p * (logarithms - largest)
        return _close_logarithms(logarithms, _total(cn, k))

    if np.ndim(p) != 0 or not np.isfinite(p):
        raise ValueError(f"p must be a finite number, not {p!r}")
    _check_total(k)
    values = _read(c1, positive=p <= 0)
    return _like(_by_sample(power1, values, values.shape[-1]), c1)


def _denominator(c1: Composition, ind: Union[int, str], size: int) -> int:
    """Return the position, from 0, of the denominator of alr."""
    if isinstance(ind, str):
        names = _names(c1)
        if names is None:
            raise TypeError("ind can be a name only if c1 is a DataFrame or a Series")
        labels = _index(names)
        if ind not in labels:
            raise ValueError(f"The denominator {ind!r} is not a component of c1")
        return labels.get_loc(ind)
    if isinstance(ind, (bool, np.bool_)) or not hasattr(ind, "__index__"):
        raise TypeError(f"ind must be a position or the name of a column, not {ind!r}")
    try:
        position = operator.index(ind)
    except TypeError:  # an array of several values
        raise TypeError(f"ind must be only one position, not {ind!r}") from None
    if not -size <= position < size:
        raise IndexError(f"ind = {position} is out of range: c1 has {size} components")
    return position % size


def alr(c1: Composition, ind: Union[int, str] = 0) -> Result:
    """
    Calculate the additive log-ratio transform, ln(x / denominator).

    Args:
        c1: Composition or table of compositions, as in closure, with positive values.
            It is not modified.
        ind: Position of the denominator, from 0, or its name if c1 is a DataFrame or
            a Series.

    Returns:
        New array with the dimensions of c1, or DataFrame or Series with its labels,
        without the denominator. Each log-ratio keeps the name of its numerator, and
        it is NaN if any of its two values is missing.

    Raises:
        TypeError: If ind is not a position or a name.
        IndexError: If the position ind does not exist.
        ValueError: If the column ind does not exist, if there are zeros, or if the
            values are not valid, as in closure.
    """
    values = _read(c1, positive=True)
    size = values.shape[-1]
    position = _denominator(c1, ind, size)

    def alr1(cn: np.ndarray) -> np.ndarray:
        """Transform one composition."""
        logarithms = np.log(cn)  # their difference cannot overflow, but a ratio can
        return np.delete(logarithms, position) - logarithms[position]

    return _like(_by_sample(alr1, values, size - 1), c1, drop=position)


def clr(c1: Composition) -> Result:
    """
    Calculate the centered log-ratio transform, ln(x / geometric mean of the sample).

    Args:
        c1: Composition or table of compositions, as in closure, with positive values.
            It is not modified.

    Returns:
        New array with the dimensions of c1, or DataFrame or Series with its labels.
        A sample with any missing value is NaN.

    Raises:
        ValueError: If there are zeros, or if the values are not valid, as in closure.
    """
    def clr1(cn: np.ndarray) -> np.ndarray:
        """Transform one composition."""
        logarithms = np.log(cn)
        return logarithms - logarithms.mean()

    values = _read(c1, positive=True)
    return _like(_by_sample(clr1, values, values.shape[-1]), c1)
