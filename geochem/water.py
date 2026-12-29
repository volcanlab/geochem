"""Water analyses: units, charge balance, facies of Piper, and geothermometers."""

from numbers import Real
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd

from ._messages import _source_columns, _collecting, _notify, _track
from .parameters import getvalues_ions
from .preproc import _BELOW_LIMIT, _is_absent, _parse_geochem_value
from .utils import _check_amounts, _discard_impossible, _to_float

CATIONS = ("Ca", "Mg", "Na", "K")
ANIONS = ("Cl", "SO4", "HCO3")
# Order of the arrays: the seven major ions, and CO3 if it was measured
MAJOR_IONS = CATIONS + ANIONS
OPTIONAL_IONS = ("CO3",)

_UNITS = ("mg/L", "meq/L")
_CENSORED = ("half", "missing")

# Horizontal distance between the two triangles of the Piper diagram, with sides of 100
PIPER_GAP = 20
_HEIGHT = np.sqrt(3) / 2

_PERCENT = ("Ca", "Mg", "Na+K", "HCO3+CO3", "SO4", "Cl")
# Geothermometers of Giggenbach (1988, eqs. 24 and 25, p. 2761), in mg/kg and T in
# kelvins: log(K/Na) = 1.75 - 1390/T, and log(K**2/Mg) = 14.0 - 4410/T
_K_NA = (1.75, 1390)
_K_MG = (14.0, 4410)
_KELVIN = 273.15
# Coefficient of log(K**2/Mg) in the maturity index, from Mitrofan et al. (2010, eq. 1)
_MATURITY = 0.315

_XY = ("x_cation", "y_cation", "x_anion", "y_anion", "x_diamond", "y_diamond")

WaterData = Union[pd.DataFrame, Sequence[np.ndarray]]


def _exceeds(values: Any, limit: float) -> Any:
    """Tell which values are larger than limit, and not only by a rounding error."""
    # 0.1 + 0.2 is 0.30000000000000004. NaN is not larger than any number
    return values > limit * (1 + 1e-9)


def _check_choice(name: str, value: Any, choices: Sequence[str]) -> None:
    """Raise a ValueError if value is not one of the choices."""
    if not isinstance(value, str) or value not in choices:
        raise ValueError(f"{name} must be {' or '.join(map(repr, choices))}, "
                         f"not {value!r}")


def _count_text(counts: Dict[str, int]) -> str:
    """Return the names with their counts, such as 'Mg (3), HCO3 (1)'."""
    return ", ".join(f"{name} ({count})" for name, count in counts.items() if count)


def _water_columns(data: WaterData, required: Sequence[str],
                   optional: Sequence[str]) -> Dict[str, Any]:
    """
    Return the column of each component that is in data, without changing them.

    Raises:
        TypeError: If data is neither a DataFrame nor a list or tuple with one array for
            each component, with or without the optional ones.
        ValueError: If a required column is missing, if a column used is repeated, or if
            the arrays are not 1D or have different lengths.
    """
    if isinstance(data, pd.DataFrame):
        missing = [name for name in required if name not in data.columns]
        if missing:
            raise ValueError(f"Required columns not found: {', '.join(missing)}. A "
                             "component that was not measured is not zero")
        used = [name for name in (*required, *optional) if name in data.columns]
        # Unlike a list, an Index can compare labels such as NaN and pd.NA
        repeated = set(data.columns[data.columns.duplicated()])
        repeated = [name for name in used if name in repeated]
        if repeated:
            raise ValueError("data has more than one column with the same name: "
                             f"{', '.join(repeated)}")
        return {name: data[name] for name in used}

    names = [*required, *optional]
    if not isinstance(data, (list, tuple)) or len(data) not in (len(required),
                                                                len(names)):
        order = ", ".join(required) + "".join(f"[, {name}]" for name in optional)
        raise TypeError(f"data must be a DataFrame or a sequence of 1D arrays: {order}")
    columns = {}
    for name, array in zip(names, data):
        # Before np.asarray, which makes numbers of booleans mixed with floats
        _check_amounts(name, array)
        if isinstance(array, np.ma.MaskedArray):
            array = np.where(np.ma.getmaskarray(array), np.nan,
                             array.data.astype(object))
        columns[name] = np.asarray(array)
    if any(column.ndim != 1 for column in columns.values()) or (
        len({len(column) for column in columns.values()}) != 1
    ):
        raise ValueError(f"[{', '.join(columns)}] must be 1D arrays of the same length")
    return columns


def _read_column(name: str, column: Any) -> Tuple[np.ndarray, np.ndarray, List[str]]:
    """
    Convert a column to floats.

    Returns:
        The values, with '<x' as x/2 and NaN where there is no number; which of them are
        '<x'; and the text, or None, of the cells that have something unreadable.
    """
    _check_amounts(name, column)
    raw = np.asarray(column)
    below = np.zeros(len(raw), dtype=bool)
    unread = [None] * len(raw)
    if raw.dtype.kind not in "OSU":
        return _to_float(raw), below, unread
    values = np.full(len(raw), np.nan)
    for i, item in enumerate(raw):
        values[i] = _parse_geochem_value(item)
        if isinstance(item, str):
            below[i] = bool(_BELOW_LIMIT.fullmatch(item.strip()))
            if np.isnan(values[i]) and not _is_absent(item):
                unread[i] = item
        elif np.isnan(values[i]) and not (pd.api.types.is_scalar(item)
                                          and pd.isna(item)):
            unread[i] = str(item)
    return values, below, unread


def _clean_water(values: Dict[str, np.ndarray], data: WaterData) -> pd.DataFrame:
    """
    Return the values as a table with a RangeIndex, and the impossible ones as missing.

    The warning about the negative and infinite values has the labels of data.
    """
    frame = isinstance(data, pd.DataFrame)
    table = pd.DataFrame(values, index=data.index if frame else None)
    table = _discard_impossible(table, positions=not frame)
    return table.reset_index(drop=True)


def _read_water(data: WaterData, required: Sequence[str], optional: Sequence[str] = (),
                censored: str = "half", action: str = "calculated",
                report: bool = True) -> pd.DataFrame:
    """
    Read the concentrations of a table of water analyses, and report the problems.

    It is the common first step of the calculations and diagrams of waters. It does not
    change the units.

    Args:
        data: DataFrame with the components in its columns, or a sequence of 1D arrays
            in the order of required and optional. It is not modified.
        required: Components without which a sample cannot be used.
        optional: Components that are used if they were measured. If their column
            exists, a message counts the samples used without them.
        censored: 'half' takes '<x' as x/2, as preproc; 'missing' takes it as missing.
        action: What the samples left out are not, for the message.
        report: Print the sample messages. Negative and infinite values are always
            reported.

    Returns:
        New DataFrame of floats with every row of data, in the same order, and a
        RangeIndex. It has the columns of required and those of optional that exist.
        Negative and infinite values are missing. A sample is all NaN if a required
        component is missing, or if any component is an unreadable text: it is never
        taken as zero.
    """
    _check_choice("censored", censored, _CENSORED)
    _source_columns(required)
    columns = _water_columns(data, required, optional)
    count = len(next(iter(columns.values())))
    values = {}
    limits = {}
    problems = {"missing values": {}, "text that is not a number": {}}
    texts = {}
    examples = []
    for name, column in columns.items():
        values[name], limits[name], unread = _read_column(name, column)
        if censored == "missing":
            values[name][limits[name]] = np.nan
        texts[name] = np.array([text is not None for text in unread], dtype=bool)
        examples += [text for text in unread if text is not None]
    result = _clean_water(values, data)
    invalid = np.zeros(count, dtype=bool)
    for name, is_text in texts.items():
        found = {"text that is not a number": is_text}
        if name in required:
            found["missing values"] = result[name].isna().to_numpy() & ~is_text
        for problem, mask in found.items():
            problems[problem][name] = int(mask.sum())
            invalid |= mask
    if (report or _collecting()):
        used = {name: int((mask & (~invalid | (censored == "missing"))).sum())
                for name, mask in limits.items()}
        if any(used.values()):
            what = ("half of the limit" if censored == "half" else "missing")
            _notify(
                "below_limit",
                f"Values below the detection limit ('<x') taken as {what}: "
                f"{_count_text(used)}.",
                emit=report,
                mask=pd.DataFrame(limits).mul(
                    ~invalid | (censored == "missing"), axis=0
                ),
                treatment=censored,
            )
        if invalid.any():
            reasons = "; ".join(f"{problem} in {_count_text(counts)}"
                                for problem, counts in problems.items()
                                if any(counts.values()))
            sample = f". Text such as {examples[0]!r}" if examples else ""
            _notify(
                "invalid_water",
                f"{invalid.sum()} samples out of {count} are not {action}: "
                f"{reasons}{sample}.",
                mask=pd.DataFrame(
                    {
                        k: texts[k]
                        | (result[k].isna().to_numpy() if k in required else False)
                        for k in result
                    }
                ),
                emit=report,
                reason=True,
            )
        lacking = {name: int((result[name].isna() & ~invalid).sum())
                   for name in optional if name in result.columns}
        if any(lacking.values()):
            _notify(
                "optional_missing",
                "Warning: samples used without a component that they lack: "
                f"{_count_text(lacking)}.",
                mask=result[list(lacking)].isna().any(axis=1) & ~invalid,
                columns=[k for k in lacking if lacking[k]],
                emit=report,
            )
    return result.mask(pd.Series(invalid, index=result.index))


def _to_meq(values: pd.DataFrame, units: str) -> pd.DataFrame:
    """Return the values in meq/L. They must be in one of _UNITS."""
    _check_choice("units", units, _UNITS)
    if units == "meq/L":
        return values
    ions = getvalues_ions()
    factors = [abs(ions[name][1]) / ions[name][0] for name in values.columns]
    return values * factors


@_track
def water_meq(data: WaterData, ions: Optional[Sequence[str]] = None,
              censored: str = "half") -> pd.DataFrame:
    """
    Convert concentrations of ions from mg/L to meq/L.

    meq/L = mg/L * |charge| / molar mass, with the values of getvalues_ions(). Each
    value is converted on its own: the missing ones stay missing.

    Args:
        data: DataFrame with the ions in its columns, in mg/L, or a sequence of 1D
            arrays in the order of ions. It is not modified.
        ions: Names of the ions, as in getvalues_ions(). By default, those that are
            columns of data; with arrays, [Ca, Mg, Na, K, Cl, SO4, HCO3] and CO3 if
            there is an eighth array.
        censored: 'half' takes the text '<x' as x/2, as preproc; 'missing', as missing.

    Returns:
        New DataFrame with the ions in meq/L, and the index of data. Negative and
        infinite values, and text that is not a number, are NaN, and messages count
        them.

    Raises:
        TypeError: If data is neither a DataFrame nor a sequence with an array per ion.
        ValueError: If an ion is unknown, missing or repeated, if the arrays are not 1D
            or have different lengths, or if there are booleans, dates or complex
            numbers.
    """
    known = getvalues_ions()
    frame = isinstance(data, pd.DataFrame)
    if ions is None and frame:
        ions = [name for name in known if name in data.columns]
    elif ions is None:
        ions = MAJOR_IONS
        if isinstance(data, (list, tuple)) and len(data) > len(MAJOR_IONS):
            ions = MAJOR_IONS + OPTIONAL_IONS
    ions = [ions] if isinstance(ions, str) else list(ions)
    unknown = [str(name) for name in ions if name not in known]
    if unknown or not ions or len(set(ions)) != len(ions):
        raise ValueError("ions must have one or more different names of "
                         f"{', '.join(known)}" + (f", not {', '.join(unknown)}"
                                                  if unknown else ""))
    _check_choice("censored", censored, _CENSORED)
    values = {}
    lost = {}
    below = {}
    for name, column in _water_columns(data, ions, ()).items():
        numbers, limit, unread = _read_column(name, column)
        if censored == "missing":
            numbers[limit] = np.nan
        lost[name] = sum(text is not None for text in unread)
        below[name] = int(limit.sum())
        values[name] = numbers
    table = _clean_water(values, data)
    if any(below.values()):
        what = "half of the limit" if censored == "half" else "missing"
        _notify(
            "below_limit",
            f"Values below the detection limit ('<x') taken as {what}: "
            f"{_count_text(below)}.",
        )
    if any(lost.values()):
        _notify(
            "invalid_text",
            f"Text that is not a number, taken as missing: {_count_text(lost)}.",
        )
    result = _to_meq(table, "mg/L")
    return result.set_axis(data.index, axis=0) if frame else result


def _balance(meq: pd.DataFrame) -> pd.DataFrame:
    """Return the sums of cations and anions, and the charge balance error (%)."""
    charges = {name: charge for name, (_, charge) in getvalues_ions().items()}
    cations = meq[[name for name in meq.columns if charges[name] > 0]].sum(axis=1)
    anions = meq[[name for name in meq.columns if charges[name] < 0]].sum(axis=1)
    # Samples that _read_water left out are all NaN, and their sum is not zero
    absent = meq.isna().all(axis=1)
    total = (cations + anions).where(lambda x: x > 0)
    return pd.DataFrame({"Cations": cations.mask(absent), "Anions": anions.mask(absent),
                         "CBE": 100 * (cations - anions) / total})


def _check_tolerance(tolerance: Any) -> None:
    """Raise a ValueError if tolerance is neither a positive number nor None."""
    if tolerance is not None and (isinstance(tolerance, (bool, np.bool_)) or not
                                  isinstance(tolerance, Real)
                                  or not 0 < tolerance < np.inf):
        raise ValueError("tolerance must be a positive number (%), or None to skip the "
                         f"check, not {tolerance!r}")


def _report_balance(error: pd.Series, tolerance: Optional[float],
                    consequence: str, emit: bool = True, drop: bool = False) -> None:
    """Print how many samples have a charge balance error larger than tolerance."""
    if tolerance is None:
        return
    large = _exceeds(error.abs(), tolerance).sum()
    if large:
        _notify(
            "charge_balance",
            f"Warning: the charge balance error is larger than {tolerance:g} % in "
            f"{large} of the {error.notna().sum()} samples with a balance (up to "
            f"{error.abs().max():.1f} %). {consequence}",
            mask=_exceeds(error.abs(), tolerance),
            tolerance=tolerance,
            emit=emit,
            reason=drop,
        )


@_track
def ion_balance(data: WaterData, units: str = "mg/L", extra: Sequence[str] = (),
                tolerance: Optional[float] = 5, censored: str = "half") -> pd.DataFrame:
    """
    Calculate the charge balance error of water analyses.

    CBE (%) = 100 * (cations - anions) / (cations + anions), with the sums in meq/L
    (Hem, 1985, p. 164). No sample is removed. A good balance does not prove that the
    analysis is correct, and a poor one can come from an ion that is not included, such
    as H+, Al or Fe in acid waters, or NH4.

    'HCO3' can be the total alkalinity expressed as HCO3, if HCO3 and CO3 are
    practically the only species that contribute to it. It is not valid with a pH over
    about 9.5, or with much borate, silicate, sulfide or organic acids (Hem, 1985). If
    you give the alkalinity, do not give 'CO3', which would be counted twice.

    Args:
        data: DataFrame with the columns 'Ca', 'Mg', 'Na', 'K', 'Cl', 'SO4' and 'HCO3',
            and 'CO3' if it was measured, or a sequence of 1D arrays in this order.
            It is not modified.
        units: 'mg/L' or 'meq/L'.
        extra: Other ions of getvalues_ions() to include, such as ['Li', 'F', 'NO3'].
            They must be columns of a DataFrame. Where they are missing, the balance is
            calculated without them, and a message counts these samples.
        tolerance: A message counts the samples in which the absolute value of CBE is
            larger than this value, in %. The default is a common choice, not a
            standard. Use None to skip it.
        censored: 'half' takes the text '<x' as x/2, as preproc; 'missing', as missing.

    Returns:
        New DataFrame, with the index of data, and the columns 'Cations' and 'Anions'
        (meq/L) and 'CBE' (%). Negative and infinite values are taken as missing, with
        a warning. Samples without one of the seven ions, or with an unreadable text,
        are NaN, and a message counts them.

    Raises:
        TypeError: If data is neither a DataFrame nor a sequence of seven or eight
            arrays.
        ValueError: If a column is missing or repeated, if the arrays are not 1D or have
            different lengths, if there are booleans, dates or complex numbers, or if
            units, extra, tolerance or censored are not valid.
    """
    _check_choice("units", units, _UNITS)
    _check_tolerance(tolerance)
    extra = [extra] if isinstance(extra, str) else list(extra)
    others = [name for name in getvalues_ions()
              if name not in MAJOR_IONS + OPTIONAL_IONS]
    if any(name not in others for name in extra) or len(set(extra)) != len(extra):
        raise ValueError(f"extra must have different names of {', '.join(others)}")
    if extra and not isinstance(data, pd.DataFrame):
        raise ValueError("extra needs a DataFrame, with a column for each ion")
    absent = [name for name in extra if name not in data.columns]
    if absent:
        raise ValueError(f"Required columns not found: {', '.join(absent)}")
    values = _read_water(data, MAJOR_IONS, (*OPTIONAL_IONS, *extra), censored)
    result = _balance(_to_meq(values, units))
    _report_balance(result["CBE"], tolerance, "No sample is removed.")
    if isinstance(data, pd.DataFrame):
        result.index = data.index
    return result


def _major_meq(data: WaterData, opt: Dict[str, Any], action: str) -> pd.DataFrame:
    """
    Return the major ions in meq/L for a diagram, after reporting their problems.

    Args:
        data: As in ion_balance.
        opt: 'units', 'censored', 'tolerance', 'drop_unbalanced' and 'report'.
        action: What the samples left out are not, such as 'plotted'.

    Returns:
        As _read_water, with the samples left out as NaN, also those without a good
        balance if 'drop_unbalanced' is True.
    """
    _check_choice("units", opt["units"], _UNITS)
    _check_tolerance(opt["tolerance"])
    if opt["drop_unbalanced"] and opt["tolerance"] is None:
        raise ValueError("opt['drop_unbalanced'] needs a number in opt['tolerance']")
    values = _read_water(data, MAJOR_IONS, OPTIONAL_IONS, opt["censored"], action,
                         opt["report"])
    meq = _to_meq(values, opt["units"])
    error = _balance(meq)["CBE"]
    if (opt["report"] or _collecting()):
        _report_balance(error, opt["tolerance"],
                        f"They are not {action}." if opt["drop_unbalanced"] else
                        f"They are {action}: opt['drop_unbalanced'] leaves them out.",
                        emit=opt["report"], drop=opt["drop_unbalanced"])
    if opt["drop_unbalanced"]:
        meq = meq.mask(_exceeds(error.abs(), opt["tolerance"]))
    return meq


def _piper_percent(meq: pd.DataFrame, action: str, report: bool = True) -> pd.DataFrame:
    """Return the percentages of the two triangles, NaN where a sum is zero."""
    carbonate = meq["HCO3"]
    if "CO3" in meq.columns:
        # _read_water has already reported the samples without CO3
        carbonate = carbonate + meq["CO3"].fillna(0)
    parts = pd.DataFrame({"Ca": meq["Ca"], "Mg": meq["Mg"],
                          "Na+K": meq["Na"] + meq["K"],
                          "HCO3+CO3": carbonate, "SO4": meq["SO4"], "Cl": meq["Cl"]})
    cations = parts[["Ca", "Mg", "Na+K"]].sum(axis=1)
    anions = parts[["HCO3+CO3", "SO4", "Cl"]].sum(axis=1)
    empty = parts.notna().all(axis=1) & ((cations <= 0) | (anions <= 0))
    if empty.any() and (report or _collecting()):
        _notify(
            "zero_total",
            f"{empty.sum()} samples out of {len(parts)} have only zeros in the "
            f"cations or in the anions, and are not {action}.",
            mask=empty,
            reason=True,
            emit=report,
        )
    percent = parts.copy()
    for names, total in ((["Ca", "Mg", "Na+K"], cations),
                         (["HCO3+CO3", "SO4", "Cl"], anions)):
        percent[names] = 100 * parts[names].div(total.where(total > 0), axis=0)
    return percent.mask(empty)


def _piper_xy(percent: pd.DataFrame) -> pd.DataFrame:
    """Return the coordinates of _XY from the percentages of _piper_percent."""
    left = 100 + PIPER_GAP
    x_cation = percent["Na+K"] + percent["Mg"] / 2
    y_cation = percent["Mg"] * _HEIGHT
    x_anion = left + percent["Cl"] + percent["SO4"] / 2
    y_anion = percent["SO4"] * _HEIGHT
    # Intersection of the parallels to the outer sides of the triangles
    x_diamond = (x_cation + x_anion) / 2 + (y_anion - y_cation) / (2 * np.sqrt(3))
    y_diamond = (y_anion + y_cation) / 2 + np.sqrt(3) * (x_anion - x_cation) / 2
    columns = (x_cation, y_cation, x_anion, y_anion, x_diamond, y_diamond)
    return pd.DataFrame(dict(zip(_XY, columns)))


@_track
def piper_coordinates(data: WaterData, units: str = "mg/L",
                      censored: str = "half") -> pd.DataFrame:
    """
    Calculate the percentages and the position of the samples in the Piper diagram.

    The sides of the triangles measure 100, and the distance between them is PIPER_GAP.
    The lower left vertex of the triangle of the cations is the origin. These are the
    coordinates of the axes of piper_diagram.

    Args:
        data: As in ion_balance. It is not modified.
        units: 'mg/L' or 'meq/L'.
        censored: 'half' takes the text '<x' as x/2, as preproc; 'missing', as missing.

    Returns:
        New DataFrame, with the index of data. The columns 'Ca', 'Mg' and 'Na+K' are %
        of the cations, and 'HCO3+CO3', 'SO4' and 'Cl', % of the anions, in meq.
        'x_cation', 'y_cation', 'x_anion', 'y_anion', 'x_diamond' and 'y_diamond' are
        the positions.
        Samples that cannot be plotted are NaN, and a message counts them.

    Raises:
        TypeError: As in ion_balance.
        ValueError: As in ion_balance.
    """
    _check_choice("units", units, _UNITS)
    values = _read_water(data, MAJOR_IONS, OPTIONAL_IONS, censored)
    percent = _piper_percent(_to_meq(values, units), "calculated")
    result = pd.concat([percent, _piper_xy(percent)], axis=1)
    if isinstance(data, pd.DataFrame):
        result.index = data.index
    return result


@_track
def piper_facies(data: WaterData, units: str = "mg/L",
                 censored: str = "half") -> pd.DataFrame:
    """
    Classify waters with the hydrochemical facies of Back (1966, fig. 5 and table 2).

    - Triangles: an ion is dominant with more than 50 % of the meq of the cations or of
      the anions. With exactly 50 %, there is no dominant ion.
    - Diamond: the limits are 10, 50 and 90 % of Ca + Mg, and of HCO3 + CO3. The source
      does not say to which side a sample on a limit belongs: here, to the one with more
      Ca + Mg, or with more HCO3 + CO3. For example, 90 % is 'Calcium-magnesium'.

    The percentages are rounded to nine decimals before comparing them with the limits.

    Args:
        data: As in ion_balance. It is not modified.
        units: 'mg/L' or 'meq/L'.
        censored: 'half' takes the text '<x' as x/2, as preproc; 'missing', as missing.

    Returns:
        New DataFrame of text, with the index of data, and the columns 'Cation type' and
        'Anion type' (triangles), and 'Cation facies' and 'Anion facies' (diamond).
        Samples that cannot be classified are None, and a message counts them.

    Raises:
        TypeError: As in ion_balance.
        ValueError: As in ion_balance.
    """
    percent = piper_coordinates(data, units, censored)[list(_PERCENT)].round(9)
    valid = percent.notna().all(axis=1).to_numpy()
    result = {}
    for column, types in (
        ("Cation type", {"Ca": "Calcium", "Mg": "Magnesium",
                         "Na+K": "Sodium-potassium"}),
        ("Anion type", {"HCO3+CO3": "Bicarbonate", "SO4": "Sulfate", "Cl": "Chloride"}),
    ):
        labels = np.full(len(percent), "No dominant", dtype=object)
        for name, label in types.items():
            labels[(percent[name] > 50).to_numpy()] = label
        result[column] = labels
    for column, amount, names in (
        ("Cation facies", 100 - percent["Na+K"],
         ("Sodium-potassium", "Sodium-calcium", "Calcium-sodium", "Calcium-magnesium")),
        ("Anion facies", percent["HCO3+CO3"],
         ("Chloride-sulfate", "Chloride-sulfate-bicarbonate",
          "Bicarbonate-chloride-sulfate", "Bicarbonate")),
    ):
        # side='right' puts a value equal to a limit in the upper class
        position = np.searchsorted([10, 50, 90], amount.fillna(0), side="right")
        result[column] = np.array(names, dtype=object)[position]
    facies = pd.DataFrame(result, index=percent.index, dtype=object)
    facies[~valid] = None
    return facies


def _positive_na_k_mg(values: pd.DataFrame, what: str) -> pd.DataFrame:
    """
    Return the values of Na, K and Mg with the zeros as missing, and report them.

    Args:
        values: Columns of 'Na', 'K' and 'Mg', as _read_water returns them.
        what: What cannot be done with these samples, for the message; '' to be silent.
    """
    zero = values == 0
    if zero.any(axis=None) and (what or _collecting()):
        _notify(
            "zero_value",
            f"{zero.any(axis=1).sum()} samples out of {len(values)} "
            f"{what or 'are not plotted'}: zero in "
            f"{_count_text(zero.sum().to_dict())}. A zero is usually a value below "
            "the detection limit, and it has no logarithm. If you know the limit, "
            "write '<limit'.",
            mask=zero,
            reason=True,
            emit=bool(what),
        )
    return values.mask(zero)


def _solve_temperature(logarithm: pd.Series, constants: Tuple[float, float]
                       ) -> pd.Series:
    """Return T (deg C) from log = a - b/T, NaN where no temperature is possible."""
    a, b = constants
    difference = a - logarithm
    return b / difference.where(difference > 0) - _KELVIN


@_track
def geothermometers(data: WaterData, censored: str = "half") -> pd.DataFrame:
    """
    Calculate the K-Na and K-Mg temperatures of Giggenbach (1988).

    log(K/Na) = 1.75 - 1390/T and log(K**2/Mg) = 14.0 - 4410/T, with mg/kg and T in
    kelvins (Giggenbach, 1988, eqs. 24 and 25, p. 2761).

    If T(K-Mg) < T(K-Na), the water could have lost its equilibrium by mixing, or by
    adjusting K-Mg near the surface. If T(K-Mg) > T(K-Na), it is not immature: Mg can be
    near the detection limit, or the water could have boiled.

    The result is a number for any water, but it is a temperature of the reservoir only
    if the water was in equilibrium with the minerals. It is not the case of acid
    waters, nor of immature ones: see maturity_index.

    Args:
        data: DataFrame with the columns 'Na', 'K' and, if it was measured, 'Mg', in
            mg/L, or a sequence of 1D arrays in this order. It is not modified. mg/L is
            practically mg/kg in dilute waters. In brines, divide mg/L by the density
            (kg/L): it changes T(K-Mg), but not T(K-Na), which is a ratio.
        censored: 'half' takes the text '<x' as x/2, as preproc; 'missing', as missing.

    Returns:
        New DataFrame, with the index of data, and the columns 'T(K-Na)' and 'T(K-Mg)'
        in deg C. Negative and infinite values are taken as missing. T(K-Mg) is NaN
        where Mg is missing or zero, and both are NaN without Na or K, or if any of the
        three is an unreadable text. Messages count these samples.

    Raises:
        TypeError: If data is neither a DataFrame nor a sequence of two or three arrays.
        ValueError: If a column is missing or repeated, if the arrays are not 1D or have
            different lengths, if there are booleans, dates or complex numbers, or if
            censored is not valid.
    """
    values = _read_water(data, ("Na", "K"), ("Mg",), censored)
    if "Mg" not in values.columns:
        _notify("missing_mg", "T(K-Mg) is not calculated: there is no column 'Mg'.")
        values["Mg"] = np.nan
    values = _positive_na_k_mg(values, "lack one or both temperatures")
    result = pd.DataFrame({
        "T(K-Na)": _solve_temperature(np.log10(values["K"] / values["Na"]), _K_NA),
        "T(K-Mg)": _solve_temperature(np.log10(values["K"] ** 2 / values["Mg"]), _K_MG),
    })
    if isinstance(data, pd.DataFrame):
        result.index = data.index
    return result


def _maturity_index(values: pd.DataFrame) -> pd.Series:
    """Return the maturity index of positive Na, K and Mg, in mg/kg."""
    return (_MATURITY * np.log10(values["K"] ** 2 / values["Mg"])
            - np.log10(values["K"] / values["Na"]))


@_track
def maturity_index(data: WaterData, censored: str = "half") -> pd.Series:
    """
    Calculate the maturity index (MI) of Giggenbach (1988).

    MI = 0.315 * log(K**2/Mg) - log(K/Na), with mg/kg. It is about 2.66 if T(K-Na) and
    T(K-Mg) are equal, lower if T(K-Mg) is lower, and higher if T(K-Mg) is higher.
    Waters with MI < 2.0 are called immature, and their T(K-Na) is not reliable. This
    limit is somewhat arbitrary, and a rough guide. An MI well over 2.66 is not a better
    equilibrium: the two temperatures do not agree either.

    Equations (28) and (29) of Giggenbach (1988, pp. 2761–2763) give the index
    and its boundary; the discussion on p. 2763 calls the boundary a rough guideline.

    Args:
        data: DataFrame with the columns 'Na', 'K' and 'Mg', in mg/L, or a sequence of
            three 1D arrays in this order. It is not modified. In brines, divide mg/L by
            the density (kg/L), as in geothermometers.
        censored: 'half' takes the text '<x' as x/2, as preproc; 'missing', as missing.

    Returns:
        New Series named 'MI', with the index of data. It is NaN where one of the three
        is missing, zero or an unreadable text, and messages count these samples.
        Negative and infinite values are taken as missing.

    Raises:
        TypeError: If data is neither a DataFrame nor a sequence of three arrays.
        ValueError: As in geothermometers.
    """
    values = _read_water(data, ("Na", "K", "Mg"), (), censored)
    result = _maturity_index(_positive_na_k_mg(values, "have no maturity index"))
    if isinstance(data, pd.DataFrame):
        result.index = data.index
    return result.rename("MI")


@_track
def na_k_mg_equilibrium(temperature: Union[float, Sequence[float]]) -> pd.DataFrame:
    """
    Calculate the waters with T(K-Na) = T(K-Mg), the full equilibrium curve.

    Args:
        temperature: One or more temperatures, in deg C.

    Returns:
        New DataFrame with a row for each temperature, which is the index, and the
        columns 'K/100', 'Na/1000' and 'sqrt(Mg)', in %. They are the left, top and
        right vertices of na_k_mg_diagram, in the order of triangle_boundary.

    Raises:
        ValueError: If a temperature is not a finite number over -273.15.
    """
    celsius = np.atleast_1d(_to_float(temperature))
    if celsius.ndim != 1 or not (np.isfinite(celsius) & (celsius > -_KELVIN)).all():
        raise ValueError("temperature must have finite numbers over -273.15 (deg C), "
                         f"not {temperature!r}")
    kelvin = celsius + _KELVIN
    # With K = 1: K/Na, and K/sqrt(Mg), which is the square root of K**2/Mg
    k_na = 10 ** (_K_NA[0] - _K_NA[1] / kelvin)
    k_mg = 10 ** ((_K_MG[0] - _K_MG[1] / kelvin) / 2)
    parts = np.column_stack([np.full(len(kelvin), 0.01), 0.001 / k_na, 1 / k_mg])
    return pd.DataFrame(100 * parts / parts.sum(axis=1, keepdims=True),
                        index=pd.Index(celsius, name="T"),
                        columns=["K/100", "Na/1000", "sqrt(Mg)"])
