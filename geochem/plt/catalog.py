"""Machine-readable descriptions of high-level table diagrams."""

import inspect
import json
from typing import Any, Dict, List, Sequence

import geochem
from .. import norms, parameters, water
from . import _catalog_data as meta
from ._common import _CLOSURE_REQUIRED, _CLOSURE_OPTIONAL, _WATER_NAMES
from .adakite import _CHONDRITES
from .giggenbach import _TRACE_UNITS
from .qz_ab_or import GRANITE_MINIMA
from .spider import _MODES

_Record = Dict[str, Any]
_GENERAL = ("scatter", "harker", "ternary")
_COLUMNS = {
    "TAS": "SiO2 Na2O K2O",
    "AFM": "Na2O K2O FeOT MgO",
    "K2O_SiO2": "SiO2 K2O",
    "miyashiro": "SiO2 FeOT MgO",
    "shervais": "V",
    "cr_y": "Cr Y",
    "la_yb": "La Yb",
    "sr_y": "Sr Y",
    "na_k_mg": "Na K Mg",
    "cl_li_b": "Cl Li B",
    "cl_so4_hco3": "Cl SO4 HCO3",
}
_FORBIDDEN = {
    "TAS": ["SiO2", "Na2O + K2O"],
    "K2O_SiO2": ["SiO2", "K2O"],
    "miyashiro": ["SiO2", "FeOT/MgO"],
    "shand": ["A/CNK", "A/NK"],
    "shervais": ["Ti/1000", "V"],
    "R1R2": ["R1", "R2"],
    "cr_y": ["Cr", "Y"],
    "sr_y": ["Y", "Sr/Y"],
    "la_yb": ["YbN", "(La/Yb)N"],
    "cl_so4_hco3": ["Cl", "SO4", "HCO3", "CO3"],
    "cl_li_b": ["Cl", "Li", "B"],
    "na_k_mg": ["Na", "K", "Mg", "sqrt(Mg)"],
}
_HELP = {
    "title": ("text", "Diagram title."),
    "grid": ("boolean", "Draw the grid."),
    "abbrev": ("boolean", "Abbreviate field names."),
    "legend": ("boolean", "Show the group legend."),
    "groupby": (
        "column",
        "Color samples by this column; missing or blank groups join Others.",
    ),
    "marker": ("marker", "Matplotlib sample marker."),
    "ms": ("number", "Marker size in points."),
    "linestyle": ("linestyle", "Line joining samples; empty for no line."),
    "show": ("boolean", "Call plt.show() after plotting."),
    "verts": ("texts", "Left, top and right vertex labels."),
    "vertsize": ("number", "Label size in points."),
    "triangle": ("boolean", "Draw the triangle and its labels."),
    "factors": ("numbers", "Three positive multipliers, in column order."),
    "fmt_plt": ("line_properties", "Matplotlib properties for the samples."),
    "fmt_str": (
        "text",
        "Matplotlib format string instead of marker, linestyle and fmt_plt.",
    ),
    "I&B71": ("boolean", "Draw the Irvine and Baragar boundary."),
    "closure": ("boolean", "Normalize major oxides to 100 wt% where possible."),
    "scheme": ("choice", "Source or rock type of the fields."),
    "kind": ("choice", "Diagram variant."),
    "iron": (
        "iron",
        "Use measured FeO and Fe2O3 if null; otherwise split total "
        "iron with a named equation or a nonnegative Fe2O3/FeO weight ratio, "
        "scalar or per row.",
    ),
    "minor_as_zero": ("boolean", "Treat missing TiO2, MnO and P2O5 as zero."),
    "is_line": ("boolean", "Draw the I–S reference line at A/CNK = 1.1."),
    "apatite": ("boolean", "Correct calcium for apatite using P2O5."),
    "basalt_range": ("boolean", "Keep only 12 < CaO + MgO < 20 wt%."),
    "quartz_rich": ("boolean", "Keep only quartz-rich compositions."),
    "granitic": (
        "boolean",
        "Keep only compositions meeting the granite-system filter.",
    ),
    "minima": ("choices", "Experimental systems to show; null hides them."),
    "normalization": (
        "reference",
        "Named chondrite or a mapping of positive La and Yb in ppm. "
        "Fields stay at N74.",
    ),
    "labels": ("boolean", "Draw explanatory labels."),
    "facies": ("boolean", "Draw Back facies boundaries."),
    "trace_units": ("choice", "Units of Li and B; Cl remains in mg/L."),
    "ncols": ("integer", "Number of panels per row."),
    "labelsize": ("number", "Panel label size in points."),
    "scale": (
        "scale",
        "Use one scale, one per sample or a positive upper bound in "
        "meq/L covering every sample.",
    ),
    "label": ("column", "Column for panel names; otherwise use the index."),
    "temperatures": (
        "numbers",
        "Temperature marks in degrees Celsius; null removes them.",
    ),
    "isotherms": ("boolean", "Draw both isotherm families at each temperature mark."),
    "x_col": ("column", "Horizontal variable."),
    "y_col": ("column", "Vertical variable."),
    "y_cols": (
        "columns",
        "Vertical variables; null selects present major oxides other than x.",
    ),
    "columns": ("columns", "Three components in left, top and right order."),
    "fe2_fraction": (
        "number",
        "Fraction of FeOT as FeO when calculating a missing Mg# "
        "column from MgO and FeOT.",
    ),
    "legend_loc": ("text", "Location of the shared legend."),
    "legend_bbox_to_anchor": (
        "numbers",
        "Anchor of the shared legend in figure coordinates.",
    ),
    "legend_ncol": ("integer", "Legend columns; automatic up to four if null."),
}


def _when(key: str, *values: Any) -> _Record:
    return {key: {"in": list(values)}}


def _rule(
    names: Sequence[str],
    role: str = "required",
    absent: str = "error",
    missing: str = "sample_not_plotted",
    **extra: Any,
) -> _Record:
    return {
        "role": role,
        **({"all_of": list(names)} if names else {}),
        "if_column_missing": absent,
        "if_value_missing": missing,
        **extra,
    }


def _norm_rules() -> List[_Record]:
    minor = norms._MINOR_OXIDES
    return [
        _rule(norms._MAIN_OXIDES),
        _rule(["FeO", "Fe2O3"], when=_when("opt.iron", None)),
        _rule(
            [],
            one_of=[["FeOT"], ["FeO", "Fe2O3"]],
            when={"opt.iron": {"not_in": [None]}},
        ),
        _rule(minor, when=_when("opt.minor_as_zero", False)),
        _rule(minor, "optional", "zero", "zero", when=_when("opt.minor_as_zero", True)),
    ]


def _columns(key: str, module: Any, family: str) -> List[_Record]:
    if family == "normative":
        return _norm_rules()
    if key == "spider":
        return [
            _rule(
                [],
                absent="element_left_out",
                missing="gap",
                from_argument="elements",
                at_least=1,
            ),
            *[
                _rule(
                    [oxide],
                    "optional",
                    "no_estimate",
                    "no_estimate",
                    estimates=name,
                    when={
                        **_when("opt.calc_from_oxides", True),
                        **_when("opt.as_reported", False),
                        "arg.elements": {"contains": [name]},
                    },
                )
                for name, (oxide, _) in module._OXIDE_FACTORS.items()
            ],
        ]
    if key == "ternary":
        return [_rule([], from_argument="columns", at_least=3)]
    if key == "scatter":
        return [_rule([], from_argument=n, at_least=1) for n in ("x_col", "y_col")]
    if key == "harker":
        return [
            _rule(
                [],
                from_argument="x_col",
                at_least=1,
                when={"arg.x_col": {"not_in": ["Mg#", "#Mg"]}},
            ),
            _rule(
                [], one_of=[["Mg#"], ["MgO", "FeOT"]], when=_when("arg.x_col", "Mg#")
            ),
            _rule(
                [],
                one_of=[["#Mg"], ["Mg#"], ["MgO", "FeOT"]],
                when=_when("arg.x_col", "#Mg"),
            ),
            _rule(
                [],
                from_argument="y_cols",
                at_least=1,
                when={"arg.y_cols": {"not_in": [None]}},
            ),
            _rule(
                [],
                one_of=[[n] for n in parameters.getnames_major()],
                exclude_argument="x_col",
                when=_when("arg.y_cols", None),
            ),
        ]
    if key in ("piper", "stiff"):
        rules = [
            _rule(water.MAJOR_IONS),
            _rule(water.OPTIONAL_IONS, "optional", "used_without", "used_without"),
        ]
        if key == "stiff":
            rules.append(
                _rule(
                    ["Sample"],
                    "optional",
                    "index",
                    "index",
                    when=_when("fmt.label", None),
                )
            )
        return rules
    rules = []
    if key in ("pearce_granite", "winchester_floyd", "pearce_cann", "wood"):
        for kind, spec in module._KINDS.items():
            if key == "pearce_granite":
                names = spec["x"] + spec["y"]
            elif key == "winchester_floyd":
                names = module._COLUMNS[spec["x"]] + module._COLUMNS[spec["y"]]
            else:
                names = [x for x in spec["elements"] if x != "Ti"]
            rules.append(_rule(names, when=_when("arg.kind", kind)))
    else:
        names = (
            _COLUMNS[key].split()
            if key in _COLUMNS
            else getattr(module, "_OXIDES", getattr(module, "_ELEMENTS", ()))
        )
        rules.append(_rule(names))
    if key in ("shervais", "pearce_cann"):
        rules.append(_rule([], one_of=[["Ti"], ["TiO2"]]))
    if key == "pearce_cann":
        rules.extend(
            [
                _rule(["CaO", "MgO"], when=_when("opt.basalt_range", True)),
                _rule(
                    ["CaO", "MgO"],
                    "optional",
                    "not_checked",
                    "range_warning",
                    when=_when("opt.basalt_range", False),
                ),
            ]
        )
    if key == "shand":
        rules.append(_rule(["P2O5"], when=_when("opt.apatite", True)))
    if key == "mullen":
        rules.append(_rule(["SiO2"], "optional", "not_checked", "not_checked"))
    if key == "cl_so4_hco3":
        rules.extend(
            [
                _rule(["CO3"], "optional", "used_without", "used_without"),
                _rule(["pH"], "optional", "not_checked", "not_checked"),
            ]
        )
    if key in ("TAS", "K2O_SiO2", "miyashiro", "R1R2", "winchester_floyd"):
        for rule in rules.copy():
            used = rule["all_of"]
            if "SiO2" not in used:
                continue
            when = {**rule.get("when", {}), **_when("opt.closure", True)}
            for cols, absent, missing in [
                (_CLOSURE_REQUIRED, "not_normalized", "not_normalized"),
                (_CLOSURE_OPTIONAL, "approximate", "approximate"),
            ]:
                extra = [x for x in cols if x not in used]
                if extra:
                    rules.append(
                        _rule(extra, "normalization", absent, missing, when=when)
                    )
    return rules


def _choices(values: Sequence[Any]) -> List[_Record]:
    return [
        {"value": v, "title": meta._CHOICE_LABELS.get(v, str(v).replace("-", " – "))}
        for v in values
    ]


_CHOICES = {
    "minima": GRANITE_MINIMA,
    "normalization": _CHONDRITES,
    "trace_units": _TRACE_UNITS,
    "iron": norms._LEMAITRE,
    "scale": ["common", "sample"],
}


def _option(key: str, module: Any, name: str, default: Any) -> _Record:
    if key == "spider":
        item = next(x.copy() for x in meta._SPIDER_OPTIONS if x["name"] == name)
        if name == "elements":
            item["choices"] = [e for e in parameters.getvalues_SM89() if e != "Source"]
        if name == "mode":
            labels = {c["value"]: c["title"] for c in item["choices"]}
            item["choices"] = [{"value": v, "title": labels[v]} for v in _MODES]
    elif name in (
        "units",
        "censored",
        "report",
        "dropna",
        "tolerance",
        "drop_unbalanced",
    ):
        item = next(x.copy() for x in meta._WATER_OPTIONS if x["name"] == name)
        if name == "units":
            item["unit_of"] = [*water.MAJOR_IONS, *water.OPTIONAL_IONS]
            item["choices"] = _choices(water._UNITS)
        if name == "censored":
            item["choices"] = _choices(water._CENSORED)
    else:
        kind, summary = _HELP[name]
        item = dict(name=name, type=kind, summary=summary)
    item["default"] = default
    if default is None and not item.get("required") and name != "kind":
        item["nullable"] = True
    if name in ("scheme", "kind"):
        item["choices"] = _choices(
            list(module._KINDS if name == "kind" else module._SCHEMES)
        )
    if key == "TAS" and name == "scheme":
        item["choices"][0]["title"] = "Volcanic rocks, Le Maitre et al. (1989)"
    if key == "cl_so4_hco3" and name == "verts":
        item["default_by"] = [
            dict(
                when={"table.columns": {"contains": ["CO3"]}},
                value=[*module._ANION_VERTS[:2], "HCO$_3$ + CO$_3$"],
            )
        ]
    if name == "groupby":
        if key in _FORBIDDEN:
            item["forbidden"] = _FORBIDDEN[key]
        if key in ("meschede", "harris", "cabanis", "mullen", "tkp"):
            item["forbidden"] = getattr(
                module, "_ELEMENTS", getattr(module, "_OXIDES", ())
            )
        if key in ("wood", "pearce_cann", "pearce_granite", "winchester_floyd"):
            item["forbidden_by"] = []
            for variant, d in module._KINDS.items():
                if key == "pearce_granite":
                    names = module._axis_names(variant)
                elif key == "winchester_floyd":
                    names = [d["x"], d["y"]]
                else:
                    names = d["elements"]
                item["forbidden_by"].append(
                    dict(when=_when("arg.kind", variant), value=names)
                )
    if name.startswith("legend"):
        item["when"] = {"fmt.groupby": {"not_in": [None]}}
    item.update(meta._FIELD_RULES.get(name, {}))
    item.update(meta._PLOT_RULES.get((key, name), {}))
    if key == "winchester_floyd" and name == "closure":
        item["when"] = _when("arg.kind", *[k for k in module._KINDS if "SiO2" in k])
    if name == "y_cols":
        item.update(min_items=1, suggested=parameters.getnames_major())
    if name in _CHOICES:
        item["choices"] = _choices(list(_CHOICES[name]))
    if name == "quartz_rich":
        item["summary"] = f"Keep samples above {module._MIN_QUARTZ}% normative quartz."
    if name == "granitic":
        item["summary"] = (
            f"Keep samples above {module._MIN_GRANITIC} wt% normative ab + or + Q."
        )
    return item


def _entry(key: str) -> _Record:
    family, title, summary, use, avoid = meta._DIAGRAMS[key]
    function = getattr(geochem.plt, key)
    module = inspect.getmodule(inspect.unwrap(function))
    sig = inspect.signature(function)
    args = []
    for name, p in sig.parameters.items():
        if name in ("data", "ax", "fmt", "opt"):
            continue
        required = p.default is inspect.Parameter.empty
        arg = _option(key, module, name, None if required else p.default)
        if required:
            arg.update(required=True)
            arg.pop("nullable", None)
        args.append(arg)
    variants = meta._DEFAULTS[key]
    selector = (
        "opt.scheme"
        if key == "TAS"
        else ("arg.scheme" if "scheme" in sig.parameters else "arg.kind")
    )
    formats = {}
    opts = {}
    titles = {}
    for variant, (heading, fmt, opt) in variants.items():
        formats.update(fmt)
        opts.update(opt)
        titles[variant] = heading
    formats["title"] = next(iter(titles.values()))
    fmt = [_option(key, module, n, v) for n, v in formats.items()]
    if len(titles) > 1:
        if any(a.get("required") and a["name"] == "kind" for a in args):
            fmt[-1]["default"] = None
        fmt[-1]["default_by"] = [
            dict(when=_when(selector, v), value=t) for v, t in titles.items()
        ]
    table = "waters" if family == "waters" else ("any" if key in _GENERAL else "rocks")
    text = (
        "parsed"
        if table == "waters"
        else ("categories" if key in ("scatter", "harker") else "error")
    )
    return dict(
        id=key,
        function="geochem.plt." + key,
        family=family,
        title=title,
        summary=summary,
        scope=dict(use_for=use, avoid=avoid),
        table=table,
        text_values=text,
        columns=_columns(key, module, family),
        arguments=args,
        fmt=fmt,
        opt=[_option(key, module, n, v) for n, v in opts.items()],
        returns=sig.return_annotation.__name__,
        accepts_ax="ax" in sig.parameters,
        references=meta._REFERENCE_RULES.get(key, []),
        **(
            {"ax_projection_by": [dict(when=_when("arg.kind", "3D"), value="3d")]}
            if key == "yoder_tilley"
            else {}
        ),
    )


def _components() -> _Record:
    rocks = []
    for n in dict.fromkeys(parameters.getnames_all()):
        if n in (*parameters.getnames_major(), "FeO", "Fe2O3"):
            kind, unit = "major_oxide", "wt%"
        elif n in ("X", "Z", "Mg#"):
            kind, unit = "variable", None
        elif n in ("H2O", "HCl", "HF", "CO2", "SO2", "SO3", "SO4", "Cr2O3"):
            kind, unit = "volatile" if n != "Cr2O3" else "oxide", None
        else:
            kind, unit = "element", "ppm"
        rocks.append(dict(name=n, kind=kind, unit=unit))
    waters = [dict(name=n, kind="ion", unit="mg/L") for n in _WATER_NAMES]
    waters.append(dict(name="pH", kind="variable", unit=None))
    return dict(rocks=rocks, waters=waters)


def catalog() -> _Record:
    """Describe high-level DataFrame diagrams without creating a figure.

    Returns:
        A fresh JSON-compatible dictionary (schema 1.0). Conditions refer to
        arg, fmt or opt keys. Required arguments with no default have a null
        placeholder; resolve conditional defaults after selecting the variant.
    """
    diagrams = [_entry(k) for k in meta._DIAGRAMS]
    labels = {"general": "General plots", "waters": "Water analyses"}
    families = [
        dict(id=f, title=labels.get(f, f.title()))
        for f in dict.fromkeys(d["family"] for d in diagrams)
    ]
    result = dict(
        schema_version="1.0",
        geochem_version=geochem.__version__,
        families=families,
        components=_components(),
        element_lists={
            "trace": parameters.getnames_trace(),
            "REE": parameters.getnames_REE(),
        },
        preprocessing=meta._PREPROCESSING,
        diagrams=diagrams,
        references=meta._REFERENCES,
    )
    return json.loads(json.dumps(result, allow_nan=False))
