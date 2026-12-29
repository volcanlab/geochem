"""Normative mineralogy: CIPW norm in wt% or in cation %."""
import numpy as np
import pandas as pd
from typing import Any, Dict, List, Optional, Sequence, Union

from ._messages import _source_columns, _notify, _track
from .parameters import getvalues_molwt
from .utils import (_TWO_CATIONS, _discard_impossible, _oxide_names, _to_float,
                    molar_proportions)

# Oxides of the norm besides iron. The minor ones can be taken as zero on request
_MAIN_OXIDES = ("SiO2", "Al2O3", "MgO", "CaO", "Na2O", "K2O")
_MINOR_OXIDES = ("TiO2", "MnO", "P2O5")

# Moles of each oxide in one mole of the normative minerals, with the formulas of
# Washington (1917). FeO includes MnO. Without F data, apatite is 10/3 CaO.P2O5
_MINERALS = {
    "Q": {"SiO2": 1},
    "C": {"Al2O3": 1},
    "or": {"K2O": 1, "Al2O3": 1, "SiO2": 6},
    "ab": {"Na2O": 1, "Al2O3": 1, "SiO2": 6},
    "an": {"CaO": 1, "Al2O3": 1, "SiO2": 2},
    "lc": {"K2O": 1, "Al2O3": 1, "SiO2": 4},
    "ne": {"Na2O": 1, "Al2O3": 1, "SiO2": 2},
    "kp": {"K2O": 1, "Al2O3": 1, "SiO2": 2},
    "ac": {"Na2O": 1, "Fe2O3": 1, "SiO2": 4},
    "ns": {"Na2O": 1, "SiO2": 1},
    "ks": {"K2O": 1, "SiO2": 1},
    "di_wo": {"CaO": 1, "SiO2": 1},
    "di_en": {"MgO": 1, "SiO2": 1},
    "di_fs": {"FeO": 1, "SiO2": 1},
    "wo": {"CaO": 1, "SiO2": 1},
    "hy_en": {"MgO": 1, "SiO2": 1},
    "hy_fs": {"FeO": 1, "SiO2": 1},
    "ol_fo": {"MgO": 2, "SiO2": 1},
    "ol_fa": {"FeO": 2, "SiO2": 1},
    "cs": {"CaO": 2, "SiO2": 1},
    "mt": {"FeO": 1, "Fe2O3": 1},
    "hm": {"Fe2O3": 1},
    "il": {"FeO": 1, "TiO2": 1},
    "tn": {"CaO": 1, "TiO2": 1, "SiO2": 1},
    "pf": {"CaO": 1, "TiO2": 1},
    "ru": {"TiO2": 1},
    "ap": {"CaO": 10 / 3, "P2O5": 1},
    "excess_MgO": {"MgO": 1},
    "excess_FeO": {"FeO": 1},
    "excess_P2O5": {"P2O5": 1},
}

# Solid solutions and their end members
_SOLUTIONS = {
    "di": ("di_wo", "di_en", "di_fs"),
    "hy": ("hy_en", "hy_fs"),
    "ol": ("ol_fo", "ol_fa"),
}

# Le Maitre (1976): FeO/(FeO + Fe2O3) = a - b*SiO2 - c*(Na2O + K2O), in wt%
_LEMAITRE = {
    "lemaitre_volcanic": (0.93, 0.0042, 0.022),
    "lemaitre_plutonic": (0.88, 0.0016, 0.027),
}

# Moles per 100 g below this value are rounding errors
_TOLERANCE = 1e-10


def _to_frame(data: Union[pd.DataFrame, np.ndarray],
              oxides: Optional[Sequence[str]]) -> pd.DataFrame:
    """Return data as a DataFrame, with the oxides as columns if it is an array."""
    if isinstance(data, pd.DataFrame):
        return data if oxides is None else data[_oxide_names(data, oxides)]
    names = _oxide_names(data, oxides)
    return pd.DataFrame(np.atleast_2d(data), columns=names)


def _valid(data: pd.DataFrame, names: Sequence[str]) -> pd.DataFrame:
    """Return the oxides as floats; negative and infinite values become NaN."""
    names = _oxide_names(data, list(dict.fromkeys(names)))
    _source_columns(names)
    return _discard_impossible(_to_float(data[names]))


def _iron_columns(data: pd.DataFrame, iron: Any) -> List[str]:
    """Return the oxides that split_FeOT uses, of those that are in data."""
    names = [name for name in ("FeOT",) if name in data.columns]
    if "FeO" in data.columns and "Fe2O3" in data.columns:
        names += ["FeO", "Fe2O3"]
    if isinstance(iron, str) and iron in _LEMAITRE:
        names += ["SiO2", "Na2O", "K2O"]
    return names


@_track
def split_FeOT(data: Union[pd.DataFrame, np.ndarray],
               iron: Union[str, float, Sequence[float]],
               oxides: Optional[Sequence[str]] = None) -> pd.DataFrame:
    """
    Divide total iron into Fe2O3 and FeO (wt%).

    The total is 'FeOT', or FeO + 0.8998 Fe2O3 in the samples without FeOT that have
    both oxides. The iron of the sample does not change, only its oxidation state.

    Args:
        data: DataFrame with oxides in wt%, or numpy array of one sample (1D) or
            samples x oxides (2D). It is not modified.
        iron: How to divide the iron of all the samples:

            - a number: Fe2O3/FeO weight ratio;
            - a sequence with the ratio of each sample. A Series must have the index
              of data;
            - 'lemaitre_volcanic' or 'lemaitre_plutonic': equations of Le Maitre
              (1976), where Ox = FeO/(FeO + Fe2O3) in wt% is
              0.93 - 0.0042 SiO2 - 0.022 (Na2O + K2O) for volcanic rocks, and
              0.88 - 0.0016 SiO2 - 0.027 (Na2O + K2O) for plutonic rocks. They use
              the oxides as given, so normalize the analyses before if necessary.
        oxides: Names of the oxides of an array, in the order of the columns.

    Returns:
        New DataFrame with the columns 'Fe2O3' and 'FeO'. Samples without a valid
        total or ratio are NaN. Negative and infinite oxides, and ratios of a sequence,
        are taken as missing, with a warning.

    Raises:
        TypeError: If data is neither a DataFrame nor a numpy array.
        ValueError: If iron is not one of the options, or only one ratio that is negative,
            infinite or missing, or if a column is missing.
    """
    data = _to_frame(data, oxides)
    # weight of FeO with the iron of one gram of Fe2O3
    molwt = getvalues_molwt()
    factor = 2 * molwt["FeO"] / molwt["Fe2O3"]

    has_both = "FeO" in data.columns and "Fe2O3" in data.columns
    if "FeOT" not in data.columns and not has_both:
        raise ValueError("Total iron not found: use a 'FeOT' column (see "
                         "calculate_FeOT), or both 'FeO' and 'Fe2O3'")
    if isinstance(iron, str) and iron not in _LEMAITRE:
        raise ValueError(f"Unknown iron option '{iron}'. Use a Fe2O3/FeO ratio, "
                         f"or one of: {', '.join(_LEMAITRE)}")
    values = _valid(data, _iron_columns(data, iron))
    total = pd.Series(np.nan, index=data.index)
    if has_both:
        total = values["FeO"] + factor * values["Fe2O3"]
    if "FeOT" in data.columns:
        given = values["FeOT"]
        # only a missing FeOT is replaced, or a zero in a sample with iron, as in
        # calculate_FeOT
        replaced = given.isna() | (given.eq(0) & total.gt(0))
        total = given.where(~replaced, total)
    total = total.to_numpy()

    if isinstance(iron, str):
        a, b, c = _LEMAITRE[iron]
        ox = a - b * values["SiO2"] - c * (values["Na2O"] + values["K2O"])
        ox = ox.where(ox > 0).to_numpy()
        ratio = (1 - ox) / ox
    else:
        if isinstance(iron, pd.Series) and not iron.index.equals(data.index):
            raise ValueError("The Series with the Fe2O3/FeO ratios must have the "
                             "same index as data")
        ratio = _to_float(iron)
        if ratio.ndim > 0 and ratio.shape != (len(data),):
            raise ValueError("iron must be one Fe2O3/FeO ratio, or one for each of "
                             f"the {len(data)} samples")
        if ratio.ndim > 0:  # data of each sample, unlike only one ratio
            table = pd.DataFrame({"Fe2O3/FeO": ratio}, index=data.index)
            ratio = _discard_impossible(table)["Fe2O3/FeO"].to_numpy()
        elif ratio < 0 or np.isinf(ratio):
            raise ValueError("The Fe2O3/FeO ratio must be finite and not negative")
        elif np.isnan(ratio):
            raise ValueError("The Fe2O3/FeO ratio is missing")

    ferrous = total / (1 + factor * ratio)
    return pd.DataFrame({"Fe2O3": ratio * ferrous, "FeO": ferrous}, index=data.index)


def _norm_moles(moles: Dict[str, np.ndarray]) -> Dict[str, np.ndarray]:
    """
    Distribute the moles of the oxides among the normative minerals.

    FeO must include MnO. Follows the rules of Washington (1917, p. 1163-1165), with
    the same numbers in the comments. Returns the moles of the _MINERALS, and the
    silica that is still missing at the end ('deficit').
    """
    si, ti, al, fe3, fe2, mg, ca, na, k, p = (
        moles[name] for name in ("SiO2", "TiO2", "Al2O3", "Fe2O3", "FeO", "MgO",
                                 "CaO", "Na2O", "K2O", "P2O5"))
    n = {}

    # 3a, 3f: apatite and ilmenite
    n["ap"] = np.minimum(p, 0.3 * ca)
    n["excess_P2O5"] = p - n["ap"]
    ca = ca - n["ap"] * 10 / 3
    n["il"] = np.minimum(ti, fe2)
    ti = ti - n["il"]
    fe2 = fe2 - n["il"]

    # 4: feldspars with all their silica, and corundum
    n["or"] = np.minimum(k, al)
    n["ks"] = k - n["or"]
    al = al - n["or"]
    n["ab"] = np.minimum(na, al)
    na = na - n["ab"]
    al = al - n["ab"]
    n["an"] = np.minimum(ca, al)
    ca = ca - n["an"]
    n["C"] = al - n["an"]

    # 3f: titanite takes only the CaO left by anorthite
    n["tn"] = np.minimum(ti, ca)
    n["ru"] = ti - n["tn"]
    ca = ca - n["tn"]

    # 5: sodium without alumina, and ferric iron
    n["ac"] = np.minimum(na, fe3)
    n["ns"] = na - n["ac"]
    fe3 = fe3 - n["ac"]
    n["mt"] = np.minimum(fe3, fe2)
    n["hm"] = fe3 - n["mt"]
    fe2 = fe2 - n["mt"]

    # 6, 7: all the ferromagnesian silicates have the same Mg/(Mg + Fe)
    femg = mg + fe2
    mg_number = np.divide(mg, femg, out=np.zeros_like(femg), where=femg > 0)
    di = np.minimum(ca, femg)
    n["wo"] = ca - di
    hy = femg - di
    ol = np.zeros_like(hy)

    # 8a, 8b: silica
    needed = (6 * (n["or"] + n["ab"]) + 2 * n["an"] + 4 * n["ac"] + n["ns"] + n["ks"]
              + n["tn"] + 2 * di + n["wo"] + hy)
    n["Q"] = np.maximum(si - needed, 0)
    deficit = np.maximum(needed - si, 0)

    # 8c: 2 hypersthene = olivine + SiO2
    step = np.minimum(deficit, hy / 2)
    hy = hy - 2 * step
    ol = ol + step
    deficit = deficit - step
    # 8d: titanite = perovskite + SiO2
    n["pf"] = np.minimum(deficit, n["tn"])
    n["tn"] = n["tn"] - n["pf"]
    deficit = deficit - n["pf"]
    # 8e: albite = nepheline + 4 SiO2
    n["ne"] = np.minimum(deficit / 4, n["ab"])
    n["ab"] = n["ab"] - n["ne"]
    deficit = deficit - 4 * n["ne"]
    # 8f: orthoclase = leucite + 2 SiO2
    n["lc"] = np.minimum(deficit / 2, n["or"])
    n["or"] = n["or"] - n["lc"]
    deficit = deficit - 2 * n["lc"]
    # 8g: 2 wollastonite = calcium orthosilicate + SiO2
    n["cs"] = np.minimum(deficit, n["wo"] / 2)
    n["wo"] = n["wo"] - 2 * n["cs"]
    deficit = deficit - n["cs"]
    # 8g: 2 diopside = calcium orthosilicate + olivine + 2 SiO2
    step = np.minimum(deficit, di)
    di = di - step
    n["cs"] = n["cs"] + step / 2
    ol = ol + step / 2
    deficit = deficit - step
    # 8h: leucite = kaliophilite + 2 SiO2
    n["kp"] = np.minimum(deficit / 2, n["lc"])
    n["lc"] = n["lc"] - n["kp"]
    deficit = deficit - 2 * n["kp"]
    # olivine = 2 (Mg,Fe)O + SiO2, as in GNAP (Stuckless and VanTrump, 1979)
    step = np.minimum(deficit, ol)
    ol = ol - step
    deficit = deficit - step

    n["di_wo"] = di
    for magnesian, ferrous, amount in (("di_en", "di_fs", di), ("hy_en", "hy_fs", hy),
                                       ("ol_fo", "ol_fa", ol),
                                       ("excess_MgO", "excess_FeO", 2 * step)):
        n[magnesian] = mg_number * amount
        n[ferrous] = (1 - mg_number) * amount
    n["deficit"] = deficit
    return n


@_track
def cipw(data: Union[pd.DataFrame, np.ndarray],
         iron: Optional[Union[str, float, Sequence[float]]] = None,
         oxides: Optional[Sequence[str]] = None,
         units: str = "wt",
         endmembers: bool = False,
         minor_as_zero: bool = False) -> pd.DataFrame:
    """
    Calculate the CIPW norm, with the rules of Washington (1917).

    Args:
        data: DataFrame with the oxides in wt%, or numpy array of one sample (1D) or
            samples x oxides (2D). It is not modified. The norm needs SiO2, TiO2,
            Al2O3, MnO, MgO, CaO, Na2O, K2O, P2O5 and iron. Other columns, such as
            volatiles and trace elements, are ignored. The analyses are not
            normalized to 100%.
        iron: Oxidation state of iron. It changes the norm, so it is never assumed:

            - None: use the measured 'FeO' and 'Fe2O3', which must be both present;
            - a Fe2O3/FeO weight ratio, a sequence with the ratio of each sample,
              'lemaitre_volcanic' or 'lemaitre_plutonic': divide the total iron as in
              split_FeOT. It is applied to all the samples, also to those with
              measured FeO and Fe2O3.
        oxides: Names of the oxides of an array, in the order of the columns. In a
            DataFrame, columns to use (all of them by default).
        units: 'wt' for wt% of each mineral, or 'cation' for the cation norm: the
            percentage of the cations of the rock that are in each mineral.
        endmembers: If True, give the end members of diopside (di_wo, di_en, di_fs),
            hypersthene (hy_en, hy_fs) and olivine (ol_fo, ol_fa) instead of di, hy
            and ol.
        minor_as_zero: If True, TiO2, MnO and P2O5 are zero where they are missing.
            By default, missing oxides are never taken as zero.

    Returns:
        New DataFrame with the index of data and always the same columns: Q, C, or,
        ab, an, lc, ne, kp, ac, ns, ks, di, wo, hy, ol, cs, mt, hm, il, tn, pf, ru,
        ap, and the oxides that do not fit in any mineral: excess_MgO, excess_FeO
        (not enough SiO2 for olivine) and excess_P2O5 (not enough CaO for apatite).
        In wt%, each row sums to the total of the oxides used. MnO is included in the
        minerals with FeO, with its own weight. Negative and infinite oxides are taken
        as missing, with a warning. Samples with a missing oxide, or with too little
        SiO2 for any norm, are NaN, and a message reports how many.

    Raises:
        TypeError: If data is neither a DataFrame nor a numpy array.
        ValueError: If a column is missing or repeated, or if an option is not valid.
    """
    if units not in ("wt", "cation"):
        raise ValueError(f"Unknown units '{units}'. Use 'wt' or 'cation'")
    data = _to_frame(data, oxides)

    if iron is None:
        if "FeO" not in data.columns or "Fe2O3" not in data.columns:
            raise ValueError("The norm needs 'FeO' and 'Fe2O3'. If there is only "
                             "total iron ('FeOT'), choose how to divide it with "
                             "'iron': a Fe2O3/FeO ratio, 'lemaitre_volcanic' or "
                             "'lemaitre_plutonic'")
    minor = [name for name in _MINOR_OXIDES
             if not minor_as_zero or name in data.columns]
    oxides = [*_MAIN_OXIDES, *minor]
    used = ["Fe2O3", "FeO"] if iron is None else _iron_columns(data, iron)
    # All together, so that there is only one warning
    amounts = _valid(data, [*oxides, *used])
    iron_oxides = amounts[used] if iron is None else split_FeOT(amounts, iron)
    values = amounts[oxides]
    if minor_as_zero:
        values = values.fillna({name: 0 for name in minor}).assign(
            **{name: 0.0 for name in _MINOR_OXIDES if name not in minor})
    values = pd.concat([values, iron_oxides], axis=1)

    moles = molar_proportions(values)
    complete = moles.notna().all(axis=1).to_numpy()
    moles = {name: moles[name].fillna(0).to_numpy() for name in moles.columns}

    # MnO behaves as FeO, but both keep their weight to conserve the mass
    molwt = getvalues_molwt()
    ferrous = moles["FeO"] + moles["MnO"]
    ferrous_weight = np.divide(
        moles["FeO"] * molwt["FeO"] + moles["MnO"] * molwt["MnO"], ferrous,
        out=np.full_like(ferrous, molwt["FeO"]), where=ferrous > 0)
    minerals = _norm_moles({**moles, "FeO": ferrous})

    if units == "wt":
        factors = {**molwt, "FeO": ferrous_weight}
    else:
        factors = {name: 2 if name in _TWO_CATIONS else 1 for name in molwt}
    norm = pd.DataFrame({
        name: np.where(minerals[name] > _TOLERANCE, minerals[name], 0)
        * sum(number * factors[oxide] for oxide, number in formula.items())
        for name, formula in _MINERALS.items()
    }, index=data.index)
    total = norm.sum(axis=1)
    if units == "cation":
        norm = norm.div(total.where(total > 0), axis=0) * 100

    solved = (minerals["deficit"] <= _TOLERANCE) & (total > 0).to_numpy()
    norm[~(complete & solved)] = np.nan
    if not complete.all():
        _notify(
            "missing_oxides",
            f"{(~complete).sum()} samples out of {len(data)} without norm due to "
            "missing oxides.",
            mask=~complete,
            reason=True,
        )
    if not solved[complete].all():
        _notify(
            "insufficient_silica",
            f"{(~solved[complete]).sum()} samples out of {len(data)} without norm "
            "due to insufficient SiO2.",
            mask=complete & ~solved,
            reason=True,
        )

    if endmembers:
        return norm
    columns = []
    for name in _MINERALS:
        solution = name.split("_")[0]
        if solution not in _SOLUTIONS:
            columns.append(name)
        elif solution not in columns:
            columns.append(solution)
    for solution, members in _SOLUTIONS.items():
        norm[solution] = norm[list(members)].sum(axis=1, skipna=False)
    return norm[columns]
