"""Preprocessing of DataFrames: column names, text to numbers, and total iron."""

import re
from decimal import Decimal
from numbers import Real
from typing import Any, List, Sequence

import numpy as np
import pandas as pd

from ._messages import _collecting, _notify, _track
from .parameters import getnames_all
from .utils import _impossible, _some, calculate_FeOT

# A plain number. float() also accepts texts such as '1_000', 'inf' and 'nan'
_UNSIGNED = r"(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?"
_NUMBER = re.compile(rf"[+-]?{_UNSIGNED}", re.ASCII)
_BELOW_LIMIT = re.compile(rf"<\s*({_UNSIGNED})", re.ASCII)
# A number with commas, which can be decimals or thousands: '52,3', '<0,5', '1.234,5'
_WITH_COMMA = re.compile(r"[<>]?\s*[+-]?[\d.,\s]*(?:\d,|,\d)[\d.,\s]*", re.ASCII)
_IRON = ("FeO", "Fe2O3", "FeOT")
# Texts without a measurement, in lower case and only with letters and digits: 'n.d.',
# '-', '<LOD'. Any other text can be a measurement that was not read
_ABSENT = frozenset([
    "", "nan", "na", "none", "null", "nodata", "missing", "nd", "notdetected",
    "notdetermined", "nm", "notmeasured", "notanalysed", "notanalyzed", "nr",
    "notreported", "sd", "sindato", "sindatos", "dl", "bdl", "bd", "lod", "blod",
    "loq", "bloq", "belowdetection", "belowdetectionlimit", "tr", "trace", "traces",
])
# Names of getnames_all that are not amounts: they can be coordinates, also negative
_NOT_AMOUNTS = ("X", "Z")


def _amount_columns(columns: Sequence[Any]) -> List[str]:
    """
    Return the names, of those of getnames_all, that cannot have negative values.

    They are the oxides, the elements, the volatiles and Mg#. 'Y' is yttrium, but not in a
    table that also has 'X', where both can be coordinates.
    """
    columns = pd.Index(columns)
    excluded = _NOT_AMOUNTS + (("Y",) if "X" in columns else ())
    return [name for name in dict.fromkeys(getnames_all())
            if name in columns and name not in excluded]


def _parse_geochem_value(value: Any) -> float:
    """
    Convert a value to float: '<x' becomes x/2, and what is not a number, NaN.

    Booleans and dates are not numbers.
    """
    if isinstance(value, str):
        text = value.strip()
        below_limit = _BELOW_LIMIT.fullmatch(text)
        if below_limit:
            number = float(below_limit.group(1)) / 2.0
        elif _NUMBER.fullmatch(text):
            number = float(text)
        else:
            return np.nan
        return number if np.isfinite(number) else np.nan
    # Real includes the numbers of NumPy, also timedelta64, which is a duration
    if (isinstance(value, (Real, Decimal))
            and not isinstance(value, (bool, np.timedelta64))):
        return float(value)
    return np.nan


def _strip_names(df: pd.DataFrame) -> pd.Index:
    """Return the names of the columns without spaces around, and do not change df."""
    # rename without inplace, which pandas deprecated; only the names are necessary
    return df.head(0).rename(columns=lambda x: str(x).strip()).columns


def _check_repeated(names: List[Any]) -> None:
    """Raise a ValueError if a geochemical component is in more than one column."""
    repeated = [name for name in dict.fromkeys(getnames_all()) if names.count(name) > 1]
    if repeated:
        raise ValueError(f"Repeated columns: {', '.join(map(repr, repeated))}, without "
                         "the spaces around the names. Keep only one column for each "
                         "component. The DataFrame was not modified")


def _is_absent(value: Any) -> bool:
    """Tell if a text only says that there is no measurement, such as 'n.d.'."""
    return isinstance(value, str) and re.sub(r"[\W_]+", "", value.lower()) in _ABSENT


def _check_iron(df: pd.DataFrame) -> None:
    """
    Raise a ValueError if FeOT would be calculated without a measurement of iron.

    It has to be found before the conversion to numbers: later, a measurement that was
    not read ('3,2') is NaN, as one that does not exist, and every calculation of FeOT
    would take it as zero. Texts such as 'n.d.' and samples with FeOT are accepted.
    """
    numbers = {name: np.full(len(df), np.nan) for name in _IRON}
    unread = {}
    for name in _IRON:
        if name in df.columns:
            column = df[name]
            numbers[name] = np.array([_parse_geochem_value(item) for item in column],
                                     dtype=float)
            absent = np.array([_is_absent(item) for item in column], dtype=bool)
            unread[name] = (np.isnan(numbers[name]) & ~absent
                            & column.notna().to_numpy(dtype=bool))
            # They will be missing, as in calculate_FeOT
            impossible = (numbers[name] < 0) | np.isinf(numbers[name])
            numbers[name][impossible] = np.nan
    # The same conditions as calculate_FeOT
    calculated = ((np.isnan(numbers["FeOT"]) | (numbers["FeOT"] == 0))
                  & ((numbers["FeO"] > 0) | (numbers["Fe2O3"] > 0)))
    wrong = np.zeros(len(df), dtype=bool)
    texts = []
    for name, mask in unread.items():
        wrong |= calculated & mask
        texts += [str(item) for item in df[name][calculated & mask]]
    if wrong.any():
        raise ValueError(
            f"FeOT cannot be calculated in {wrong.sum()} samples, because some values "
            f"of iron cannot be read: {_some(list(dict.fromkeys(texts)), 5)}. Without "
            "them, FeOT would be wrong. Check the samples with index "
            f"{_some(df.index[wrong].tolist(), 10)}: correct the values (3,2 can be "
            "3.2), write the FeOT of the source, or leave them empty if iron was not "
            "measured. The DataFrame was not modified")


def _report_lost(cname: str, lost: pd.Series, positions: np.ndarray) -> None:
    """Print how many values of a column are lost, with some examples."""
    texts = list(dict.fromkeys(str(value) for value in lost))
    _notify(
        "invalid_text",
        f">  Warning: {cname}: {len(lost)} values are not numbers and become missing "
        f"(NaN): {_some(texts, 5)}",
        column=cname,
        mask=positions,
    )
    if any(_WITH_COMMA.fullmatch(text.strip()) for text in texts):
        _notify(
            "comma_text",
            f"   {cname}: the commas can be decimals (1,5 is 1.5) or thousands "
            "(1,500 is 1500). They are not converted: check the source, and correct "
            "them before the preprocessing",
            column=cname,
            mask=positions,
        )


@_track
def preproc_strip_whitespace(df: pd.DataFrame) -> None:
    """
    Removes leading/trailing whitespace from column names in the DataFrame.

    Modifies the DataFrame in place.

    Args:
        df (pd.DataFrame): The input DataFrame.

    Raises:
        ValueError: If a geochemical component is repeated, also if the names only
            differ in the spaces around them. The DataFrame is not modified.
    """
    columns = _strip_names(df)
    _check_repeated(list(columns))

    # Strip whitespaces from the column names
    _notify("strip_whitespace", "Strip whitespaces from column names", level="info")
    _notify(
        "columns_before",
        ">  column names before:\n",
        df.columns.to_list(),
        columns=df.columns,
        level="info",
    )

    df.columns = columns
    _notify(
        "columns_after",
        ">  column names after:\n",
        df.columns.to_list(),
        columns=df.columns,
        level="info",
    )
    print()


@_track
def preproc_make_numeric_columns(df: pd.DataFrame) -> None:
    """
    Convert the columns with geochemical data, those of getnames_all(), to float.

    - Text with a number becomes that number.
    - Text such as '<x', below the detection limit, becomes x/2.
    - Any other text becomes NaN: 'n.d.', '>5', and also numbers with commas, since
      '1,234' can be 1.234 or 1234. Dates and booleans are not numbers either. The
      number of values lost in each column is printed, with some examples.
    - Negative and infinite values, which are not possible amounts, become NaN. A warning
      says in which columns and samples. 'X' and 'Z' keep them, and also 'Y' if there is
      a column 'X', since they can be coordinates. Other columns, such as 'LOI' or the
      isotopic ratios, are never changed.

    Modifies the DataFrame in place.

    Args:
        df (pd.DataFrame): The input DataFrame.

    Raises:
        ValueError: If a geochemical component is repeated, or if FeOT would have to
            be calculated in a sample where a value of iron cannot be read ('3,2').
            The DataFrame is not modified.
    """
    _check_repeated(list(df.columns))
    _check_iron(df)
    _notify(
        "make_numeric", "Ensuring geochemical data columns are numeric", level="info"
    )
    relevant_cols = [cname for cname in dict.fromkeys(getnames_all())
                     if cname in df.columns]
    processed = []
    lost_iron = pd.Series(False, index=df.index)

    for cname in relevant_cols:
        column = df[cname]
        is_number = (pd.api.types.is_numeric_dtype(column.dtype)
                     and not pd.api.types.is_bool_dtype(column.dtype))
        if is_number:
            if column.dtype.kind != "f" or not isinstance(column.dtype, np.dtype):
                df[cname] = column.to_numpy(dtype=float, na_value=np.nan)
                processed.append(f"{cname} (type set to float)")
            continue

        values = np.array([_parse_geochem_value(item) for item in column], dtype=float)
        if _collecting():
            below = np.array(
                [
                    isinstance(item, str) and bool(_BELOW_LIMIT.fullmatch(item.strip()))
                    for item in column
                ],
                dtype=bool,
            )
            if below.any():
                _notify(
                    "below_limit",
                    f"{cname}: values below detection taken as half the limit.",
                    emit=False,
                    level="info",
                    mask=below,
                    columns=[cname],
                    treatment="half",
                )
        empty = np.array([isinstance(item, str) and item.strip().lower() in ("", "nan")
                          for item in column], dtype=bool)
        lost = np.isnan(values) & column.notna().to_numpy(dtype=bool) & ~empty
        if lost.any():
            _report_lost(cname, column[lost], lost)
        if cname in _IRON:
            lost_iron |= lost
        df[cname] = values
        processed.append(f"{cname} (parsed)")

    amounts = _amount_columns(df.columns)
    text = ""
    if amounts:
        clean, text = _impossible(df[amounts])
        if text:
            _notify(
                "impossible_values",
                f">  {text}",
                mask=df[amounts].notna() & clean.isna(),
            )
            for cname in amounts:
                if not clean[cname].equals(df[cname]):
                    df[cname] = clean[cname].to_numpy()
    if "Y" in relevant_cols and "Y" not in amounts and (df["Y"] < 0).any():
        _notify(
            "coordinate_y",
            ">  Y has negative values, which were not changed: with a column X, they "
            "can be coordinates. If Y is yttrium, rename X",
            mask=df["Y"] < 0,
            column="Y",
        )

    if lost_iron.any():
        labels = df.index[lost_iron].tolist()
        _notify(
            "iron_text",
            f">  Warning: {len(labels)} samples have a text in FeO, Fe2O3 or FeOT, "
            "which is missing now. Check the samples with index "
            f"{_some(labels, 10)}",
            mask=lost_iron,
            columns=_IRON,
        )
    if processed:
        _notify(
            "processed_columns",
            f">  Processed/verified numeric columns: {'; '.join(processed)}",
            columns=relevant_cols,
            level="info",
        )
    elif not text:
        _notify(
            "no_columns",
            ">  No relevant columns found or required processing.",
            level="info",
        )
    print()


@_track
def preproc_calculate_feot(df: pd.DataFrame) -> None:
    """
    Checks for FeO and Fe2O3 columns and calculates FeOT (Total Fe as FeO).

    Uses the `calculate_FeOT` utility function. If 'FeOT' column doesn't
    exist, it will be created. Warnings count the samples where only one of the two
    oxides has a value, also if the other one has no column, and the negative or
    infinite values, taken as missing.
    Modifies the DataFrame in place.

    Args:
        df (pd.DataFrame): The input DataFrame.

    Raises:
        ValueError: If a geochemical component is repeated. The DataFrame is not
            modified.
    """
    _check_repeated(list(df.columns))
    # Check columns with Fe oxides
    _notify(
        "check_iron", "Check columns with Fe oxides and calculate FeOT", level="info"
    )
    if "FeO" in df.columns:
        _notify("iron_present", ".. FeO column in database", level="info", column="FeO")
    else:
        _notify("iron_absent", ".. FeO column missing", level="info", column="FeO")
    if "Fe2O3" in df.columns:
        _notify(
            "iron_present", ".. Fe2O3 column in database", level="info", column="Fe2O3"
        )
    else:
        _notify("iron_absent", ".. Fe2O3 column missing", level="info", column="Fe2O3")
    if "FeOT" in df.columns:
        _notify(
            "iron_present", ".. FeOT column in database", level="info", column="FeOT"
        )
    else:
        _notify("iron_created", ".. FeOT column created", level="info", column="FeOT")

    _notify("calculate_feot", ".. Calculating FeOT where necessary", level="info")
    calculate_FeOT(df)


@_track
def preproc(df: pd.DataFrame) -> None:
    """
    Applies a sequence of preprocessing steps to the DataFrame.

    1. Strips whitespace from column names.
    2. Ensures relevant geochemical columns are numeric, and reports the values lost.
       Negative and infinite values become missing (NaN), with a warning.
    3. Calculates FeOT.

    Modifies the DataFrame in place.

    Args:
        df (pd.DataFrame): The input DataFrame.

    Raises:
        ValueError: If a geochemical component is repeated, as in
            preproc_strip_whitespace, or if FeOT would have to be calculated in a
            sample where a value of iron cannot be read ('3,2'). The DataFrame is not
            modified.
    """
    # Every check goes before the first change
    columns = _strip_names(df)
    _check_repeated(list(columns))
    _check_iron(df.set_axis(columns, axis=1))
    preproc_strip_whitespace(df)
    preproc_make_numeric_columns(df)
    preproc_calculate_feot(df)
