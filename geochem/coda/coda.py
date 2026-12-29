"""
Compositional data analysis (Aitchison geometry) of tables and single compositions.

Every function accepts one composition (1D) or a table with samples in the rows and
components in the columns (2D), and the result has the same dimensions. The labels of a
DataFrame or a Series are kept.

Negative and infinite values are not possible in a composition: they are taken as missing
(NaN), and a warning says in which components and samples.

The loss on ignition (a column of a DataFrame, or a label of a Series, such as LOI) is
not a component of the composition. Whatever its values are, it is always left out, with
a warning: it is NaN in the result, and the others are calculated as if it did not
exist. Arrays and lists do not have names, so it must be removed from them before.
"""

import operator
from decimal import Decimal
from numbers import Real
from typing import Any, Callable, List, Optional, Tuple, Union

import numpy as np
import pandas as pd

from .._messages import _notify, _track
from ..parameters import getnames_all
from ..utils import _discard_impossible, _is_loss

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


def _find_loss(data: Composition, name: str = "c1") -> Optional[np.ndarray]:
    """
    Return a mask of the components that are a loss on ignition, or None if none is.

    Raises:
        ValueError: If data does not have any other component.
    """
    loss = _is_loss(_names(data) or [])
    if not loss.any():
        return None
    if loss.all():
        raise ValueError(f"{name} has no components: the loss on ignition is not one")
    return loss


def _warn_loss(*names: Any) -> None:
    """Print the warning about the labels of loss on ignition that are left out."""
    labels = ", ".join(dict.fromkeys(repr(str(name)) for name in names))
    _notify(
        "loss_ignored",
        f"Warning: {labels} left out: the loss on ignition is not a component of the "
        "composition. The other components are calculated without it.",
    )


def _leave_out_loss(data: Composition, name: str = "c1") -> Optional[np.ndarray]:
    """Return the mask of _find_loss, after a warning if there is a loss on ignition."""
    loss = _find_loss(data, name)
    if loss is not None:
        _warn_loss(*_index(_names(data))[loss])
    return loss


def _read(data: Composition, positive: bool = False, name: str = "c1",
          components: bool = True, loss: Optional[np.ndarray] = None) -> np.ndarray:
    """
    Return the compositions as a new float array, after checking them.

    Args:
        data: One composition, or a table with compositions in the rows.
        positive: Reject zeros too, for the functions that need logarithms.
        name: Name of the argument in the messages.
        components: The labels of a Series are components, so they cannot be repeated.
        loss: Mask of the components that are a loss on ignition: they are not checked,
            and they are NaN.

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
        ignored = np.zeros(data.shape, dtype=bool)
        if loss is not None:
            ignored[:, loss] = True
            columns = [pd.Series(np.nan, index=data.index) if is_loss else column
                       for column, is_loss in zip(columns, loss)]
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
        ignored = np.zeros(raw.shape, dtype=bool)
        if loss is not None:
            # c2 of pertur can be an array of one column
            ignored |= loss.reshape(raw.shape) if raw.size == loss.size else loss
            flat = flat.where(~ignored.ravel())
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
    wrong = values == 0
    if not positive:
        wrong = ((wrong | ignored).all(axis=-1, keepdims=True)
                 & ~ignored.all(axis=-1, keepdims=True))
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
               loss: Optional[np.ndarray] = None) -> np.ndarray:
    """
    Apply a function to a composition or to each row; it returns a value by component.

    The function does not receive the components of the mask loss, which are NaN in the
    result.
    """
    keep = slice(None) if loss is None else ~loss
    result = np.full(values.shape, np.nan)
    if values.ndim == 1:
        result[keep] = function(values[keep])
        return result
    for i, row in enumerate(values):
        result[i, keep] = function(row[keep])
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


@_track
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


@_track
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
        missing is never taken as zero. A loss on ignition (LOI) is always left out of
        the sum, with a warning, and it is NaN; the same is done in the other functions.

    Raises:
        ValueError: If c1 has only a loss on ignition, samples whose total is
            zero, values that are not numeric (text, dates, booleans), or repeated
            components, or if k is not a positive number.
    """
    _check_total(k)
    loss = _leave_out_loss(c1)
    values = _read(c1, loss=loss)
    return _like(_by_sample(lambda cn: closure1(cn, k), values, loss), c1)


@_track
def geom(x: Union[List[float], np.ndarray, pd.Series]) -> float:
    """
    Calculate the geometric mean of a vector.

    Args:
        x: List, 1D array or Series of positive values. A table of only one row or
            one column is also accepted. The labels of a composition are components,
            and a loss on ignition (LOI) is left out, with a warning. In a column of a
            table, such as df['SiO2'], whose name is a component, the labels are names
            of samples, also one such as 'LOI-01'.

    Returns:
        The geometric mean, or NaN if any value is missing, negative or infinite.

    Raises:
        ValueError: If x has zeros, or if it is a table; use centrec for the geometric
            mean of each component.
    """
    if isinstance(x, pd.Series) or (isinstance(x, pd.DataFrame) and 1 in x.shape):
        # The name of only one column is not a label of its values
        by_row = isinstance(x, pd.DataFrame) and x.shape[1] > 1
        name = None
        if not by_row:
            name = x.name if isinstance(x, pd.Series) else x.columns[0]
        loss = None
        # A column with the name of a component, such as df['SiO2'], has samples. A name
        # with digits, such as 'LOI-01', is that of a sample, not of a column of LOI.
        is_loss = isinstance(name, str) and _is_loss([name])[0]
        is_loss = is_loss and not any(char.isdigit() for char in name)
        if not (isinstance(name, str) and (name in getnames_all() or is_loss)):
            loss = _leave_out_loss(x if by_row else pd.Series(0, index=x.index), "x")
        if loss is not None:
            x = x.loc[:, ~loss] if by_row else x.loc[~loss]
    # The labels of a Series can be samples here, and they can be repeated
    values = _read(x, positive=True, name="x", components=False)
    if values.ndim == 2 and 1 not in values.shape:
        raise ValueError("geom needs only one vector. Use centrec for the center of a "
                         "table")
    if values.size == 0:
        raise ValueError("x has no values")
    return np.exp(np.mean(np.log(values)))


@_track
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
        It is NaN if any value of X is missing, negative or infinite. A loss on
        ignition (LOI) is always left out, with a warning, and only it is NaN.

    Raises:
        ValueError: If X is not a table with samples, or if it has zeros, or columns
            that are repeated or not numeric.
    """
    loss = _leave_out_loss(X, "X")
    values = _read(X, positive=True, name="X", loss=loss)
    if values.ndim != 2:
        raise ValueError("X must be a table with samples in the rows (2D)")
    if len(values) == 0:
        raise ValueError("X has no samples")

    keep = slice(None) if loss is None else ~loss
    totals = np.array([_total(row) for row in values[:, keep]])
    if totals.max() - totals.min() > 1e-3 * totals.max():
        _notify(
            "different_totals",
            f"Warning: the samples have different totals ({totals.min():g} to "
            f"{totals.max():g}). The center has the total of the first one, "
            f"{totals[0]:g}; use closure before to choose another.",
        )
    center = np.full((1, values.shape[1]), np.nan)
    center[0, keep] = closure1([geom(component) for component in values[:, keep].T],
                               totals[0])
    if isinstance(X, pd.DataFrame):
        return pd.DataFrame(center, index=["center"], columns=X.columns)
    return center


def _find_losses(c1: Composition, c2: Composition
                 ) -> Tuple[Optional[np.ndarray], Optional[np.ndarray]]:
    """
    Return the masks of the loss on ignition of c1 and c2, after only one warning.

    If only one of them has names, the components are matched by position, so the loss
    of one is also that of the other.
    """
    losses = [_find_loss(c1), _find_loss(c2, "c2")]
    found = [label for data, loss in zip((c1, c2), losses) if loss is not None
             for label in _index(_names(data))[loss]]
    if not found:
        return None, None
    _warn_loss(*found)
    if _by_position(c1) or _by_position(c2):
        loss = losses[0] if losses[0] is not None else losses[1]
        if np.shape(c1)[-1:] != (loss.size,) or np.size(c2) != loss.size:
            raise ValueError("c2 must be one composition with the components of "
                             "c1, also with the loss on ignition if only one of them "
                             "has names; "
                             f"their shapes are {np.shape(c1)} and {np.shape(c2)}")
        return loss, loss
    return losses[0], losses[1]


def _by_position(data: Composition) -> bool:
    """Tell if data has no names, or only the labels 0, 1, 2... that pandas writes."""
    names = _names(data)
    return names is None or _index(names).equals(_index(list(range(len(names)))))


def _match(a2: np.ndarray, c1: Composition, c2: Composition,
           loss1: Optional[np.ndarray], loss2: Optional[np.ndarray]) -> np.ndarray:
    """
    Return the values of c2 in the order of the components of c1, if both have names.

    The labels 0, 1, 2..., which pandas writes when there are no names, are positions,
    except if the other composition has the same ones in another order. a2 does not have
    the components of loss2, the loss on ignition of c2.
    """
    names, own = _names(c1), _names(c2)
    if names is None or own is None:
        return a2
    labels, others = _index(names), _index(own)
    if loss1 is not None or loss2 is not None:
        if _by_position(c1) or _by_position(c2):
            return a2
        labels = labels if loss1 is None else labels[~loss1]
        others = others if loss2 is None else others[~loss2]
    if labels.equals(others):
        return a2
    order = others.get_indexer(labels)  # -1 if a label is not in the others
    if (order >= 0).all():
        return a2[order]
    if _by_position(c1) or _by_position(c2):
        return a2
    raise ValueError("c1 and c2 must have the same components: "
                     f"{labels.tolist()} and {others.tolist()}")


@_track
def pertur(c1: Composition, c2: Composition, k: Optional[float] = None) -> Result:
    """
    Perturb the compositions of c1 by the composition c2.

    The perturbation is the closed product, component by component. To subtract c2,
    use its inverse, power(c2, -1).

    Args:
        c1: Composition or table of compositions, as in closure. It is not modified.
        c2: One composition, with the same components as c1. If both have names (a
            DataFrame or a Series), the components are matched by name; otherwise, by
            position. A DataFrame must have only one row. A loss on ignition (LOI) is
            left out of both, with one warning, and it can be in only one of them; by
            position, the other must also have a value for it, which is not used.
        k: Closure constant of the result. If None, each sample keeps the total that
            it has in c1; the total of c2 has no effect.

    Returns:
        New array with the dimensions of c1, or DataFrame or Series with its labels.
        A sample with any missing value is NaN. A loss on ignition is NaN, and it is not
        in the total.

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
    loss1, loss2 = _find_losses(c1, c2)
    values = _read(c1, loss=loss1)
    a2 = _read(c2, name="c2", loss=loss2)
    size = values.shape[-1] - (0 if loss1 is None else loss1.sum())
    own_size = a2.size - (0 if loss2 is None else loss2.sum())
    # A DataFrame of one column has its names in the index, where they would be ignored
    if (own_size != size or (a2.ndim == 2 and 1 not in a2.shape)
            or (isinstance(c2, pd.DataFrame) and len(c2) != 1)):
        raise ValueError(f"c2 must be one composition with {size} components, as c1; "
                         f"its shape is {a2.shape}")
    a2 = a2.ravel() if loss2 is None else a2.ravel()[~loss2]
    a2 = _match(a2, c1, c2, loss1, loss2)
    return _like(_by_sample(pertur1, values, loss1), c1)


@_track
def power(c1: Composition, p: float = 1.0, k: Optional[float] = None) -> Result:
    """
    Apply the power operation to compositions.

    Args:
        c1: Composition or table of compositions, as in closure. It is not modified.
        p: Exponent, the same for all the components.
        k: Closure constant of the result. If None, each sample keeps its total.

    Returns:
        New array with the dimensions of c1, or DataFrame or Series with its labels.
        A sample with any missing value is NaN. A loss on ignition (LOI) is always left
        out, also of the total, with a warning, and it is NaN.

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
    loss = _leave_out_loss(c1)
    values = _read(c1, positive=p <= 0, loss=loss)
    return _like(_by_sample(power1, values, loss), c1)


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


@_track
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
        it is NaN if any of its two values is missing. A loss on ignition (LOI) is
        always left out, with a warning: its log-ratio is NaN.

    Raises:
        TypeError: If ind is not a position or a name.
        IndexError: If the position ind does not exist.
        ValueError: If the column ind does not exist or is a loss on ignition, if there
            are zeros, or if the values are not valid, as in closure.
    """
    loss = _leave_out_loss(c1)
    values = _read(c1, positive=True, loss=loss)
    position = _denominator(c1, ind, values.shape[-1])
    own = position  # among the components that alr1 receives
    if loss is not None:
        if loss[position]:
            raise ValueError(f"The denominator {_names(c1)[position]!r} is a loss on "
                             "ignition, not a component. Choose another one with ind")
        own -= loss[:position].sum()

    def alr1(cn: np.ndarray) -> np.ndarray:
        """Transform one composition."""
        logarithms = np.log(cn)  # their difference cannot overflow, but a ratio can
        return logarithms - logarithms[own]

    result = np.delete(_by_sample(alr1, values, loss), position, axis=-1)
    return _like(result, c1, drop=position)


@_track
def clr(c1: Composition) -> Result:
    """
    Calculate the centered log-ratio transform, ln(x / geometric mean of the sample).

    Args:
        c1: Composition or table of compositions, as in closure, with positive values.
            It is not modified.

    Returns:
        New array with the dimensions of c1, or DataFrame or Series with its labels.
        A sample with any missing value is NaN. A loss on ignition (LOI) is always left
        out, also of the geometric mean, with a warning, and it is NaN.

    Raises:
        ValueError: If there are zeros, or if the values are not valid, as in closure.
    """
    def clr1(cn: np.ndarray) -> np.ndarray:
        """Transform one composition."""
        logarithms = np.log(cn)
        return logarithms - logarithms.mean()

    loss = _leave_out_loss(c1)
    values = _read(c1, positive=True, loss=loss)
    return _like(_by_sample(clr1, values, loss), c1)
