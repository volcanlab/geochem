import re
import numpy as np
import pandas as pd
from datetime import date, timedelta
from numbers import Real
from typing import Any, List, Optional, Tuple, Union, Sequence

from ._messages import _collecting, _notify, _track
from .parameters import getvalues_molwt

# Oxides with two cations per formula unit; the other major oxides have one
_TWO_CATIONS = ("Al2O3", "Fe2O3", "Na2O", "K2O", "P2O5")

# Names of the loss on ignition, in lower case and only with letters. It can be really
# negative: the iron takes oxygen when the sample is heated
_LOSS_NAME = re.compile(r"(loi|goi|lossonignition)(wt|wtpct|pct|percent)?")

@_track
def closure(data: Union[pd.DataFrame, np.ndarray] = None, total: float = 100.) -> Union[pd.DataFrame, np.ndarray]:
    """
    Normalize each sample to a constant sum, 100 by default.

    A DataFrame and an array with the same values give the same numbers. Missing
    values are left out of the sum and stay missing, so the other components of these
    samples are overestimated: a message says how many samples are affected. Negative and
    infinite values are not possible amounts: they are taken as missing, and a warning
    says in which components and samples.

    A negative loss on ignition (a column such as 'LOI') can be real, but it is not a
    component to normalize: it is left out of the sum, and it is NaN in the result, with
    its own warning. A positive one is in the sum, as any other column.

    Args:
        data: DataFrame with only the components in the columns and the samples in the
            rows, or numpy array of one sample (1D) or samples x components (2D), all
            of them in the same units. It is not modified.
        total: Sum of each sample after normalizing, a positive number.

    Returns:
        New DataFrame or array of floats. Samples with only zeros or missing values are
        NaN, and a message says how many.

    Raises:
        TypeError: If data is neither a DataFrame nor a numpy array.
        ValueError: If total is not a positive number, if a column is repeated, if the
            array is not 1D or 2D, or if there is text, booleans, dates or complex
            numbers.
    """
    if (isinstance(total, (bool, np.bool_, np.timedelta64))
            or not isinstance(total, Real) or not 0 < total < np.inf):
        raise ValueError(f"total must be a positive number, not {total!r}")

    names = None
    if isinstance(data, pd.DataFrame):
        names = data.columns.tolist()
        # Unlike a list, an Index can compare labels such as NaN and pd.NA
        repeated = data.columns[data.columns.duplicated()].unique().map(str)
        if len(repeated) > 0:
            raise ValueError(f"Repeated columns: {', '.join(repeated)}. They would be "
                             "counted twice in the sum")
        columns = [data.iloc[:, i] for i in range(len(names))]
        text = [repr(name) for name, col in zip(names, columns) if _has_text(col)]
        if text:
            raise ValueError(f"Columns with text: {', '.join(text)}. Select only the "
                             "components, and convert the text with preproc() before")
        values = np.empty(data.shape)
        for i, column in enumerate(columns):
            _check_amounts(str(names[i]), column)
            values[:, i] = _to_float(column)
    elif isinstance(data, np.ndarray):
        if data.ndim not in (1, 2):
            raise ValueError("numpy array must be 1D or 2D")
        if _has_text(data):
            raise ValueError("data has text. Convert it to numbers before")
        _check_amounts("data", data)
        values = _to_float(data)
    else:
        raise TypeError("Input data must be a pandas DataFrame or numpy array")

    loss = np.zeros(np.atleast_2d(values).shape, dtype=bool)
    if names is None:
        table = pd.DataFrame(np.atleast_2d(values))
        table.columns = [f"column {i}" for i in range(table.shape[1])]
    else:
        table = pd.DataFrame(values, index=data.index, columns=data.columns)
        table, loss = _discard_loss(
            table, "out of the sum. A positive one is in the sum: select only the "
            "components to normalize all the samples in the same way.")
    table = _discard_impossible(table, positions=names is None)
    values = table.to_numpy().reshape(values.shape)

    # Without the negative losses, the other components are not overestimated
    _report_closure(np.where(loss, 0, np.atleast_2d(values)), names)
    closed = _close(values, total)
    if names is None:
        return closed
    return pd.DataFrame(closed, index=data.index, columns=data.columns)


def _close(values: np.ndarray, total: float) -> np.ndarray:
    """
    Normalize the last axis to total, without checks or messages.

    Missing values are left out of the sum. Samples without a positive sum are NaN.
    """
    row_sum = np.nansum(values, axis=-1, keepdims=True)
    return values / np.where(row_sum > 0, row_sum, np.nan) * total


def _report_closure(values: np.ndarray, names: Optional[List[Any]]) -> None:
    """Print which samples of a table (2D) closure cannot normalize correctly."""
    count = len(values)
    missing = np.isnan(values)
    empty = np.nansum(values, axis=1) <= 0
    if names is None:
        names = [f"column {i}" for i in range(values.shape[1])]
    if empty.any():
        _notify(
            "zero_total",
            f"{empty.sum()} samples out of {count} have only zeros or missing values "
            "and cannot be normalized: they are NaN.",
            mask=empty,
        )
    partial = missing.any(axis=1) & ~empty
    if partial.any():
        per_column = missing[partial].sum(axis=0)
        detail = ", ".join(f"{name} (missing in {number})"
                           for name, number in zip(names, per_column) if number > 0)
        _notify(
            "partial_closure",
            f"Warning: {partial.sum()} samples out of {count} were normalized without "
            f"{detail}. The other components of these samples are overestimated.",
            mask=partial,
        )
    # A label can be pd.NA, which cannot be compared in a condition
    position = {name: i for i, name in enumerate(names) if isinstance(name, str)}
    if "FeOT" in position:
        iron = [position[name] for name in ("FeO", "Fe2O3") if name in position]
        twice = (values[:, position["FeOT"]] > 0) & (values[:, iron] > 0).any(axis=1)
        if twice.any():
            _notify(
                "double_iron",
                f"Warning: iron is counted twice in {twice.sum()} samples out of "
                f"{count}. Use either FeOT or FeO and Fe2O3, not both.",
                mask=twice,
            )


@_track
def calculate_FeOT(data: Union[pd.DataFrame, Sequence[np.ndarray]]) -> Union[None, Sequence[np.ndarray]]:
    """
    If FeOT doesn't exist, it calculates the values based on FeO and Fe2O3.

    FeOT = FeO + 0.8998 Fe2O3, only in the samples without FeOT, or with zero. A missing
    oxide counts as zero: FeOT is correct if the other one is the total iron, and too low
    if not. A warning counts these samples, also if data does not have the column of the
    other oxide.

    Negative and infinite values are taken as missing, and a warning says in which oxides
    and samples. A negative FeOT is then calculated from the oxides, or it is NaN. The
    values of FeO and Fe2O3 in data do not change.

    Args:
        data: A pandas DataFrame (modified in-place), OR
              A sequence (list or tuple) of exactly 3 numpy 1D arrays: [FeO, Fe2O3, FeOT].
              If using numpy arrays, returns the updated [FeO, Fe2O3, FeOT].

    Raises:
        TypeError: If data is neither a DataFrame nor a sequence of three arrays.
        ValueError: If an iron oxide has booleans, dates or complex numbers, or it is
            repeated. data is not modified.
    """
    if isinstance(data, pd.DataFrame):
        df = data
        for name in ("FeO", "Fe2O3", "FeOT"):
            if name in df.columns:
                _check_amounts(name, df[name])
        #Number of rows (samples) in the dataframe
        n_rows = df.shape[0]

        #Create numpy arrays with FeO and Fe2O3
        #An oxide without a column is missing in all the samples
        if "FeO" in df.columns:
            FeO = _to_float(df["FeO"])
        else:
            FeO = np.full(n_rows, np.nan)

        if "Fe2O3" in df.columns:
            Fe2O3 = _to_float(df["Fe2O3"])
        else:
            Fe2O3 = np.full(n_rows, np.nan)

        FeOT = _to_float(df["FeOT"]) if "FeOT" in df.columns else np.full(n_rows, np.nan)
        FeO, Fe2O3, FeOT = _clean_iron(FeO, Fe2O3, FeOT, df.index)
        _report_one_oxide(FeO, Fe2O3, FeOT)
        FeO[np.isnan(FeO)] = 0. #necessary for calculating FeOT
        Fe2O3[np.isnan(Fe2O3)] = 0.

        #Calculate the FeOT
        FeOT_calc = 0.8998*Fe2O3 + FeO

        if "FeOT" in df.columns:
            #I shouldn't modified FeOT, in a row, 
            #unless it's np.nan or 0, and FeO-Fe2O3 exist.
            for i,feot0 in enumerate(FeOT):
                #Check if FeOT has a value
                if np.isnan(feot0) or feot0==0:   
                    #Since FeOT doesn't have a value, check if 
                    #FeO and/or Fe2O3 has a value to calculate FeOT
                    if FeO[i]>0 or Fe2O3[i]>0:
                        FeOT[i] =FeOT_calc[i]
                    else:
                        FeOT[i] = np.nan
            df["FeOT"] = FeOT
        else:
            FeOT_calc[FeOT_calc <= 0] = np.nan
            #Add FeOT to the dataframe
            df['FeOT'] = FeOT_calc
        return None
    elif isinstance(data, (list, tuple)) and len(data) == 3:
        FeO_orig, Fe2O3_orig, FeOT_orig = data
        for name, values in zip(("FeO", "Fe2O3", "FeOT"), data):
            _check_amounts(name, values)
        FeO = _to_float(FeO_orig)
        Fe2O3 = _to_float(Fe2O3_orig)
        FeOT = _to_float(FeOT_orig)
        FeO, Fe2O3, FeOT = _clean_iron(FeO, Fe2O3, FeOT)
        _report_one_oxide(FeO, Fe2O3, FeOT)

        FeO_clean = FeO.copy()
        FeO_clean[np.isnan(FeO_clean)] = 0.

        Fe2O3_clean = Fe2O3.copy()
        Fe2O3_clean[np.isnan(Fe2O3_clean)] = 0.

        FeOT_calc = 0.8998 * Fe2O3_clean + FeO_clean

        for i, feot0 in enumerate(FeOT):
            if np.isnan(feot0) or feot0 == 0:
                if FeO_clean[i] > 0 or Fe2O3_clean[i] > 0:
                    FeOT[i] = FeOT_calc[i]
                else:
                    FeOT[i] = np.nan
        return [FeO_orig, Fe2O3_orig, FeOT]
    else:
        raise TypeError("Input must be a pandas DataFrame or a sequence of 3 numpy arrays: [FeO, Fe2O3, FeOT]")


def _some(values: List[Any], limit: int) -> str:
    """Return the first values between quotes, shortened, and how many remain."""
    texts = [repr(value if not isinstance(value, str) or len(value) <= 30
                  else value[:30] + "...") for value in values[:limit]]
    more = f" and {len(values) - limit} more" if len(values) > limit else ""
    return ", ".join(texts) + more


def _impossible(values: pd.DataFrame, signed: Sequence[str] = (),
                positions: bool = False) -> Tuple[pd.DataFrame, str]:
    """
    Take as missing the negative and infinite values, which are not possible amounts.

    Every function that reads concentrations uses it, only once for each value, so that
    the warning is not repeated.

    Args:
        values: Floats, with the samples in the rows. It is not modified.
        signed: Columns in which a negative value is possible, such as R1.
        positions: The samples do not have labels, because data was an array.

    Returns:
        The table with NaN instead of these values, and the text of the warning, which
        is empty if there are none.
    """
    numbers = values.to_numpy()
    infinite = np.isinf(numbers)
    allowed = [isinstance(name, str) and name in signed for name in values.columns]
    negative = (numbers < 0) & ~infinite & ~np.array(allowed, dtype=bool)
    wrong = negative | infinite
    if not wrong.any():
        return values, ""
    found = []
    for problem, mask in (("negative", negative), ("infinite", infinite)):
        if mask.any():
            counts = ", ".join(f"{name} ({count})" for name, count
                               in zip(values.columns, mask.sum(axis=0)) if count > 0)
            found.append(f"{problem} values in {counts}")
    text = f"Warning: {' and '.join(found)} taken as missing (NaN)."
    if len(values) > 1:
        where = "in positions" if positions else "with index"
        labels = values.index[wrong.any(axis=1)].tolist()
        text += f" Check the samples {where} {_some(labels, 10)}."
    return values.mask(wrong), text


def _discard_impossible(values: pd.DataFrame, signed: Sequence[str] = (),
                        positions: bool = False, *, warn: bool = True) -> pd.DataFrame:
    """Return the table of _impossible; warn=False is for inputs already reported."""
    original = values
    values, text = _impossible(values, signed, positions)
    if text and warn:
        wrong = original.notna() & values.isna() if _collecting() else None
        _notify("impossible_values", text, mask=wrong)
    return values


def _is_loss(names: Sequence[Any]) -> np.ndarray:
    """Tell which of the labels are names of a loss on ignition, such as LOI."""
    return np.array([_LOSS_NAME.fullmatch(re.sub(r"[^a-z]", "", str(name).lower()))
                     is not None for name in names], dtype=bool)


def _discard_loss(values: pd.DataFrame, effect: str) -> Tuple[pd.DataFrame, np.ndarray]:
    """
    Take as missing the negative values of a loss on ignition, and print one warning.

    They can be real, unlike those of _impossible, but not part of a composition. Use it
    before _discard_impossible, which reports the other values.

    Args:
        values: Floats, with the samples in the rows. It is not modified.
        effect: End of the warning, with the consequences for the result.

    Returns:
        The table with NaN instead of these values, and a mask with their positions.
    """
    numbers = values.to_numpy()
    wrong = (numbers < 0) & np.isfinite(numbers) & _is_loss(values.columns)
    if not wrong.any():
        return values, wrong
    found = [repr(str(name)) for name in values.columns[wrong.any(axis=0)]]
    samples = values.index[wrong.any(axis=1)].tolist()
    _notify(
        "negative_loss",
        f"Warning: {', '.join(found)} has negative values in the samples with index "
        f"{_some(samples, 10)}. They can be real, since iron takes oxygen when the "
        "sample is heated, but the loss on ignition is not a component of the "
        f"composition: they are taken as missing (NaN), {effect}",
    )
    return values.mask(wrong), wrong


def _clean_iron(FeO: np.ndarray, Fe2O3: np.ndarray, FeOT: np.ndarray,
                index: Optional[pd.Index] = None) -> List[np.ndarray]:
    """
    Return FeO, Fe2O3 and FeOT without impossible values, and print the warning.

    The oxides are NaN in the samples with a valid FeOT, where they are not used.

    Args:
        FeO, Fe2O3, FeOT: Arrays of floats, one value for each sample.
        index: Labels of the samples for the warning, or None to give the positions.
    """
    # NaN is not larger than zero either
    calculated = ~((FeOT > 0) & np.isfinite(FeOT))
    table = pd.DataFrame({"FeO": np.where(calculated, FeO, np.nan),
                          "Fe2O3": np.where(calculated, Fe2O3, np.nan), "FeOT": FeOT},
                         index=index)
    table = _discard_impossible(table, positions=index is None)
    return [table[name].to_numpy(copy=True) for name in table]


def _report_one_oxide(FeO: np.ndarray, Fe2O3: np.ndarray, FeOT: np.ndarray) -> None:
    """
    Print how many samples get FeOT from one oxide because the other one is missing.

    A zero is a value, not a missing one. If data does not have the column of an oxide,
    it must be given as NaN.
    """
    calculated = np.isnan(FeOT) | (FeOT == 0)
    only_FeO = calculated & (FeO > 0) & np.isnan(Fe2O3)
    only_Fe2O3 = calculated & (Fe2O3 > 0) & np.isnan(FeO)
    count = only_FeO.sum() + only_Fe2O3.sum()
    if count > 0:
        detail = " and ".join(
            f"only from {used} in {mask.sum()} (without {missing})"
            for used, missing, mask in (("FeO", "Fe2O3", only_FeO),
                                        ("Fe2O3", "FeO", only_Fe2O3)) if mask.any())
        _notify(
            "single_oxide",
            f"Warning: FeOT was calculated with one oxide in {count} samples out of "
            f"{len(FeOT)}: {detail}. It is correct if that oxide is the total iron; "
            "if not, FeOT is too low. Check the source.",
            mask=only_FeO | only_Fe2O3,
            columns=["FeO", "Fe2O3"],
        )


def _check_amounts(name: str, values: Any) -> None:
    """
    Raise a ValueError if values cannot be amounts of a component.

    A conversion to float makes numbers of booleans and dates, so they are rejected
    before. Missing values, also NaT and pd.NA, are accepted.
    """
    if isinstance(values, pd.DataFrame):
        raise ValueError(f"{name} is repeated")
    typed = isinstance(values, (pd.Series, np.ndarray))
    kind = values.dtype.kind if typed else "O"
    wrong = kind in tuple("bcmM")
    if kind == "O":
        not_amounts = (bool, np.bool_, complex, date, timedelta,
                       np.datetime64, np.timedelta64)
        wrong = any(isinstance(value, not_amounts) and not pd.isna(value)
                    for value in np.asarray(values, dtype=object).ravel())
    if wrong:
        raise ValueError(f"{name} has booleans, dates or complex numbers, "
                         "not amounts")


def _has_text(values: Any) -> bool:
    """Tell if an array or a Series has any text, also numbers written as text."""
    raw = np.asarray(values)
    return raw.dtype.kind in "SU" or (raw.dtype.kind == "O" and any(
        isinstance(value, (str, bytes)) for value in raw.ravel()))


def _to_float(data: Union[pd.DataFrame, Sequence[float]]
              ) -> Union[pd.DataFrame, np.ndarray]:
    """
    Return a float copy of a DataFrame, or a float array from any other sequence.

    Any missing value, also pd.NA and the masked values of an array, becomes NaN.
    """
    if isinstance(data, np.ma.MaskedArray):
        # np.asarray would return the values under the mask
        return np.where(np.ma.getmaskarray(data), np.nan, _to_float(data.data))
    if not isinstance(data, pd.DataFrame):
        values = np.asarray(data)
        if values.dtype != object:
            return values.astype(float)
        # only object arrays can hold pd.NA
        return np.where(pd.isna(values), np.nan, values).astype(float)
    # DataFrame.to_numpy(na_value=...) and astype fail with pd.NA in object columns
    return data.mask(data.isna(), np.nan).astype(float)


def _oxide_names(data: Union[pd.DataFrame, np.ndarray],
                 oxides: Optional[Sequence[str]]) -> List[str]:
    """Return the oxide of each column of data, after checking them."""
    if isinstance(data, pd.DataFrame):
        names = list(data.columns if oxides is None else oxides)
        columns = data.columns
        missing = [str(name) for name in names if name not in columns]
        if missing:
            raise ValueError(f"Required columns not found: {', '.join(missing)}")
    elif isinstance(data, np.ndarray):
        if oxides is None:
            raise ValueError("oxides is required when data is a numpy array")
        names = list(oxides)
        columns = pd.Index(names, dtype=object, tupleize_cols=False)
        if data.ndim not in (1, 2) or data.shape[-1] != len(names):
            raise ValueError("numpy array must be 1D or 2D, with one value or "
                             f"column for each of the {len(names)} oxides")
    else:
        raise TypeError("Input data must be a pandas DataFrame or numpy array")

    # Unlike a list, an Index can compare labels such as NaN and pd.NA
    given = pd.Index(names, dtype=object, tupleize_cols=False)
    twice = {*given[given.duplicated()], *columns[columns.duplicated()]}
    repeated = [str(name) for name in dict.fromkeys(names) if name in twice]
    if repeated:
        raise ValueError(f"Repeated oxides: {', '.join(repeated)}. Each one must be "
                         "given only once")

    known = getvalues_molwt()
    unknown = [str(name) for name in names if name not in known]
    if unknown:
        raise ValueError(f"No molecular weight for: {', '.join(unknown)}. "
                         f"Select only these oxides: {', '.join(known)}")
    return names


@_track
def molar_proportions(data: Union[pd.DataFrame, np.ndarray],
                      oxides: Optional[Sequence[str]] = None
                      ) -> Union[pd.DataFrame, np.ndarray]:
    """
    Divide the oxides (wt%) by their molecular weights.

    Args:
        data: DataFrame with oxides in the columns, or numpy array of one sample
            (1D) or samples x oxides (2D), in wt%. It is not modified. Negative
            and infinite values are taken as missing (NaN), with a warning.
        oxides: Names of the oxides, as in getvalues_molwt. Required for arrays,
            in the order of the columns. In a DataFrame, columns to use (all of
            them by default).

    Returns:
        New DataFrame or array with the moles of each oxide per 100 g of rock.

    Raises:
        TypeError: If data is neither a DataFrame nor a numpy array.
        ValueError: If an oxide is not a column of data or has no molecular
            weight, if it is repeated, or if oxides does not match the array.
    """
    names = _oxide_names(data, oxides)
    molwt = getvalues_molwt()
    if isinstance(data, pd.DataFrame):
        values = _discard_impossible(_to_float(data[names])).to_numpy()
    else:
        values = _to_float(data)
        table = pd.DataFrame(np.atleast_2d(values), columns=names)
        values = _discard_impossible(table, positions=True).to_numpy().reshape(
            values.shape)
    moles = values / [molwt[name] for name in names]
    moles[~np.isfinite(moles)] = np.nan
    if isinstance(data, pd.DataFrame):
        return pd.DataFrame(moles, index=data.index, columns=names)
    return moles


@_track
def cation_percent(data: Union[pd.DataFrame, np.ndarray],
                   oxides: Optional[Sequence[str]] = None
                   ) -> Union[pd.DataFrame, np.ndarray]:
    """
    Convert oxides (wt%) to cation percentages that sum to 100.

    The total includes only the oxides given. The result does not depend on the
    sum of the analysis, so closure is not necessary before.

    Args:
        data: DataFrame or numpy array, as in molar_proportions. It is not
            modified.
        oxides: Names of the oxides, as in molar_proportions.

    Returns:
        New DataFrame or array. Each column keeps the name of its oxide but
        contains the percentage of its cation (Al in 'Al2O3'). Samples with any
        missing value, or with a total that is not positive, are NaN: missing
        oxides are never taken as zero.

    Raises:
        TypeError: If data is neither a DataFrame nor a numpy array.
        ValueError: As in molar_proportions, or if FeOT is given together with
            FeO or Fe2O3, since iron would be counted twice.
    """
    names = _oxide_names(data, oxides)
    if "FeOT" in names and ("FeO" in names or "Fe2O3" in names):
        raise ValueError("Use either FeOT or FeO and Fe2O3, not both: iron would "
                         "be counted twice")
    moles = molar_proportions(data, oxides)
    cations = np.asarray(moles) * [2 if name in _TWO_CATIONS else 1 for name in names]
    total = cations.sum(axis=-1, keepdims=True)
    percent = 100 * cations / np.where(total > 0, total, np.nan)
    if isinstance(data, pd.DataFrame):
        return pd.DataFrame(percent, index=data.index, columns=names)
    return percent
