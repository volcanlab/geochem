# geochem Guide

Reference of the diagrams, their options, and the data of [`geochem`](../README.md). See the
main [README](../README.md) to install the package, and the
[notebook index](00%20Index.ipynb) for a tutorial of each diagram, with figures.

- [Examples](#examples)
- [Available Diagrams](#available-diagrams)
  - [Major-oxide classification and series](#major-oxide-classification-and-series)
  - [Altered volcanic rocks, tectonic discrimination and adakites](#altered-volcanic-rocks-tectonic-discrimination-and-adakites)
  - [Normative diagrams and projections](#normative-diagrams-and-projections)
  - [Water analyses](#water-analyses)
  - [General-purpose plots and ternary building blocks](#general-purpose-plots-and-ternary-building-blocks)
  - [Spider Diagram Options](#spider-diagram-options)
- [Data Model](#data-model)
- [High-Level And Low-Level Workflows](#high-level-and-low-level-workflows)
- [Documentation](#documentation)
  - [Example Data and Licenses](#example-data-and-licenses)
- [Package Structure](#package-structure)

## Examples

These examples read [data_example.csv](data/data_example.csv), and those of waters,
[colca_water_example.csv](data/colca_water_example.csv). Save them in your working
directory, or change the path.

```python
import pandas as pd
import geochem as gc

df = pd.read_csv("data_example.csv")
gc.preproc(df)

df.head()
```

For the CIPW norm:

```python
# The example data report total iron only (FeOT), so the oxidation state must be
# chosen: a Fe2O3/FeO ratio, one ratio for each sample, "lemaitre_volcanic" or
# "lemaitre_plutonic"
norm = gc.cipw(df, iron="lemaitre_volcanic")
norm = gc.cipw(df, iron=0.15, units="cation")

# Leave "iron" out only if your data have measured FeO and Fe2O3
# norm = gc.cipw(measured_df)
```

For plotting:

```python
import pandas as pd
import geochem.plt as gc

df = pd.read_csv("data_example.csv")
gc.preproc(df)

gc.TAS(df, fmt={"groupby": "Source"})
gc.AFM(df, fmt={"groupby": "Source"})

# TAS fields of Cox et al. (1979): "cox_volcanic" or "cox_plutonic"
gc.TAS(df, opt={"scheme": "cox_volcanic"})

# Any three components (left, top, right), with a factor for each one
gc.ternary(df, ["Zr", "Sr", "Y"], opt={"factors": (1, 0.5, 3)})

# Tectonic setting of granites: "Nb-Y", "Ta-Yb", "Rb-(Y+Nb)" or "Rb-(Yb+Ta)"
gc.pearce_granite(df, "Rb-(Y+Nb)")

# Altered volcanic rocks: "Zr/TiO2-Nb/Y", "SiO2-Nb/Y" or "SiO2-Zr/TiO2"
gc.winchester_floyd(df, "Zr/TiO2-Nb/Y")

# Tectonic setting of basalts: "Ti-Zr-Y", "Ti-Zr-Sr" or "Ti-Zr". The option plots
# only the samples with 12 < CaO + MgO < 20 wt%
gc.pearce_cann(df, "Ti-Zr-Y", opt={"basalt_range": True})

# Tectonic setting with Th, Hf/3 and Ta; "Th-Zr-Nb" uses Zr/117 and Nb/16 instead
gc.wood(df, "Th-Hf-Ta")

# Tectonic setting of basalts with Zr/4, 2Nb and Y
gc.meschede(df)

# Tectonic setting of basalts with Ti and V. Ti is taken from TiO2 if necessary
gc.shervais(df)

# Tectonic setting of basalts with La/10, Y/15 and Nb/8
gc.cabanis(df)

# Tectonic setting of basalts and basaltic andesites (45-54 wt% SiO2) with MnO*10, TiO2
# and P2O5*10
gc.mullen(df)

# Tectonic setting of basalts with Cr and Y
gc.cr_y(df)

# Tectonic setting of granites with Hf, Rb/30 and Ta*3
gc.harris(df)

# Adakites. La and Yb are normalized by default to the chondrite of Nakamura (1974);
# the fields do not change with this option. "SM89", "MS95" or a dictionary with other
# values can be used
gc.la_yb(df, opt={"normalization": "N74"})
gc.sr_y(df)

# Normative An-Ab-Or of rocks with more than 10 % of normative quartz. The example
# data report total iron only, so "iron" is necessary, as in cipw
gc.barker(df, opt={"iron": "lemaitre_volcanic", "quartz_rich": True})

# CMAS projection from olivine: "CS-MS-A" (wt%) or "Ne-Di-Qz" (moles). It also needs
# the oxidation state of iron; 0 takes all of it as FeO
gc.cmas(df, "CS-MS-A", opt={"iron": "lemaitre_volcanic"})

# Basalt tetrahedron of Yoder and Tilley (1962): "3D", or "2D" for three triangles. The
# second function returns the coordinates and the type (alkali basalt, olivine
# tholeiite, quartz tholeiite...)
gc.yoder_tilley(df, "3D", opt={"iron": "lemaitre_volcanic"})
types = gc.yoder_tilley_norm(df, opt={"iron": "lemaitre_volcanic"})["Type"]

# Granite system Q-Ab-Or (wt%), only the rocks with more than 80 % of ab + or + Q
gc.qz_ab_or(df, opt={"iron": "lemaitre_volcanic", "granitic": True})

# Normative classification of Streckeisen and Le Maitre (1979): ANOR and Q' (or F')
gc.streckeisen_lemaitre(df, opt={"iron": "lemaitre_volcanic"})

# Water analyses, with Ca, Mg, Na, K, Cl, SO4 and HCO3 in mg/L
waters = pd.read_csv("colca_water_example.csv")
gc.piper(waters, fmt={"groupby": "Group"})
gc.stiff(waters.head(6), fmt={"groupby": "Group"})
balance = gc.ion_balance(waters)

# Thermal waters: main anions, and equilibrium with the rock. The third diagram,
# gc.cl_li_b, needs Cl, Li and B
gc.cl_so4_hco3(waters, fmt={"groupby": "Group"})
gc.na_k_mg(waters, fmt={"groupby": "Group"})
temperatures = gc.geothermometers(waters)
index = gc.maturity_index(waters)

# Spider diagram: norm is "chondrite", "mantle", "nmorb" or "oib"
gc.spider(df, elements=gc.getnames_trace(), norm="oib")

# The same, without any adjustment of the data (see "Spider Diagram Options")
gc.spider(df, elements=gc.getnames_trace(), norm="oib", opt={"as_reported": True})
```

See [Available Diagrams](#available-diagrams) for the full list, column
requirements and examples in the notebooks.

## Available Diagrams

### Discover diagrams and collect diagnostics

**Since 0.9.2**. `catalog()` creates no figure and needs no table.
Use the installed library as the source of options; do not assume the development API
is present just because the version string matches.

```python
import json
import pandas as pd
import geochem.plt as gc

book = gc.catalog()
serialized = json.dumps(book, allow_nan=False)
tas = next(d for d in book["diagrams"] if d["id"] == "TAS")
df = pd.DataFrame({"SiO2": [51, 60], "Na2O": [3, 4], "K2O": [1, None]})
with gc.collect_messages() as records:
    ax = gc.TAS(df, fmt={"show": False})
for record in records:
    if record["code"] == "samples":
        data = record["data"]
        print(len(data["plotted"]), data["excluded"])
```

Schema `1.0` is independent of `geochem_version`. Breaking changes increment the major
number; additions increment the minor number. Each call returns a new tree. `families`,
`components` (separate rock and water units), `element_lists`, `preprocessing`, `diagrams`
and `references` provide the menu and its supporting data. A null unit or DOI means it
is not documented here. Scope notes are guidance, not automatic validity checks.

| Entry | How to read it |
|---|---|
| `id`, `function`, `family`, `table` | Stable identifier, qualified name, family id and input domain (`rocks`, `waters`, `any`). |
| `arguments`, `fmt`, `opt` | Resolve `required` arguments first. Null does not supply a default for a required `kind`. `choices` gives value/title pairs or element names. `custom` describes additional input forms. |
| `columns` | Apply active rules together. Supply `all_of`, one complete alternative in `one_of`, or columns `from_argument`. Respect `at_least` and omit `exclude_argument` from alternatives. `normalization` is not mandatory. Read `if_column_missing` separately from `if_value_missing`. An oxide with `estimates` can supply a requested spider element when calculation is enabled. |
| `when`, `requires` | All conditions must hold. Resolve `arg.*`, `fmt.*`, `opt.*` and `table.columns`. `in` and `not_in` test membership; `contains` requires every listed item. Outside `when` omit the option; outside `requires` do not activate it. `ignored` denotes compatibility keys. |
| Defaults and constraints | Override `default` with matching `default_by` values; interpolate `default_template` for scatter titles. Apply `forbidden` or `forbidden_by` to grouping. `min` and `max` are inclusive, `above` exclusive; for lists these refer to items. `min_items` and `max_items` limit length. No UI bounds are implied. |
| `text_values` | `parsed` uses the water reader, `categories` may draw strings as labels, `error` needs numeric concentrations. `preproc` changes its table in place; it is not run by the diagrams. |
| `returns`, `accepts_ax`, `references` | Matplotlib result, support for a supplied axis, and sources by role and condition. `yoder_tilley` needs an axis matching its dimension. |

`collect_messages()` yields a list. Each record has `code`, `level`, `function`, `text` and
`data`. Use codes, not English messages: e.g. `unknown_option`, `impossible_values`,
`missing_value`, `single_oxide` (FeOT from only FeO or Fe2O3), `group_missing` (assigned to
Others), `charge_balance`. The ordinary
text is still printed; `report=False` can silence output without disabling collection.
Nested contexts collect independently. Exceptions propagate; earlier notices survive.
`data.action` distinguishes `excluded` from `plotted` for range, balance and missing-value
notices (null if not applicable). With `dropna=False`, `plotted` means passed to the
plotter, possibly as a gap. Only `samples` counts finite points. `nonfinite_coordinate`
identifies infinite coordinates, including ratios computed outside the library.
`adjustments` and `no_adjustments` are separate informational spider codes.

For AFM, `effective.linestyle` is the resolved Matplotlib line style: `fmt_str`
takes precedence over `fmt_plt` (`linestyle` or `ls`) and `linestyle`. For Stiff,
`label=None` uses `Sample`, falling back to the index. `ax_projection_by` specifies
the required projection when reusing an axis (3D Yoder–Tilley).

For each successful table diagram, `samples` partitions `total` into `plotted` positions
and `excluded` records (`position`, original `index`, `columns`, `reasons`). Positions are
zero-based; labels need not be unique. Count positions, not warnings or Matplotlib artists.
Harker reports each `panel` separately. A spider area counts contributing rows. `outside_axes`
is a subset of plotted positions outside the final numeric x/y limits of Cartesian panels,
not a test of marker overlap or a prediction of later zooms. A gap in a line is not a point.

The functions below are available from `geochem.plt`. Where a row lists a
sample plot and a template, the template draws the frame, fields or reference
lines without sample data and needs no DataFrame columns.

- `data`: a DataFrame with the numeric columns listed below, or arrays in the
  order documented by the function. Some functions take raw components; others
  take values already calculated for the axes. Spider plots accept a NumPy
  array with one column per element.
- `fmt`: a dictionary of formatting overrides, such as `title`, `show` and,
  where supported, `groupby` (the name of a DataFrame column used to color
  samples). The samples without a group (a missing value or a blank text) are plotted in
  the group `Others`, in gray and at the end of the legend, and a message counts them. If
  the column already has a group `Others`, they are added to it. Up to 0.9.1.6, the samples
  with a missing group are not plotted, and blank text is one more group. A group can have any name: those that start with `_` are in the legend too,
  although Matplotlib hides these labels. The label of their artists has a space before
  (`" _A"`), so that they are also in a new `ax.legend()`.
- `opt`: a dictionary of processing overrides, such as `dropna` and, where
  supported, `closure`. Options specific to a diagram are listed below.
- The diagrams ignore the keys of `fmt` and `opt` that they do not know, with a warning.
- `scatter` and `harker` plot a column of text as categories. If the text has numbers
  (`"1"`, `"<5"`), or the column is a geochemical component, a warning recommends `preproc`.
- `ax`: an existing Matplotlib `Axes` to draw on. Most functions create one
  if omitted; `harker` creates and returns a `Figure` instead.

X–Y axes are listed as **x, y**, and the vertices of single ternary plots as
**left, top, right**. Ternary proportions are calculated from the three plotted
components after applying any factors; this is separate from normalizing the
whole analysis. `FeOT` is total iron expressed as FeO.

**Major-oxide closure** (`opt['closure']`, where supported) means normalization
to 100 wt%. It requires `SiO2`, `Al2O3`, `FeOT`, `MgO`, `CaO`, `Na2O` and `K2O`.
The correct normalization uses all ten major oxides: `TiO2`, `MnO` and `P2O5` are used
where available; omitting any prints a warning because the resulting positions
are a first approximation (especially for basalts rich in Ti or P). If a
required closure column is absent, the plot uses unnormalized values, provided
its axis columns are present. If the required columns exist but a sample lacks
one of their values (for example, `FeOT` is empty because the table has no iron), that
sample cannot be normalized: it is plotted with its original values if it has those of
the axes, and a warning says how many samples and which oxides they lack. Up to 0.9.1.6
these samples are not plotted. A negative
oxide is a missing one ([details](#negative-and-infinite-values)).
Closure does not apply to array inputs.

### Major-oxide classification and series

| Diagram | Function(s) | Axes or vertices | DataFrame columns | Variants and options | Notebook |
|---|---|---|---|---|---|
| TAS (Le Maitre et al., 1989; Cox et al., 1979; plutonic adaptation by Wilson, 1989) | `TAS`, `tas_diagram` | SiO2, Na2O + K2O (both wt%) | `SiO2`, `Na2O`, `K2O`; major-oxide closure by default | `opt['scheme']` in `TAS`, `scheme` in the template: `lemaitre` (default), `cox_volcanic`, `cox_plutonic`; `fmt['abbrev']` applies only to `lemaitre`. | [Le Maitre](08%20TAS%20diagram.ipynb), [Cox](20%20TAS%20Cox%20diagram.ipynb) |
| AFM (Irvine and Baragar, 1971, boundary) | `AFM` | Na2O + K2O, FeOT, MgO (from wt%) | `Na2O`, `K2O`, `FeOT`, `MgO` | `opt['I&B71']` toggles the boundary (on by default); whole-analysis closure is not needed and `opt['closure']` has no effect. `fmt` also accepts `verts`, `fmt_plt` and `fmt_str`. Omit `data` to draw only the diagram. | [AFM](10%20AFM%20diagram.ipynb) |
| K2O–SiO2 (Peccerillo and Taylor, 1976; Le Maitre et al., 1989; Rickwood, 1989) | `K2O_SiO2`, `k2o_diagram` | SiO2, K2O (both wt%) | `SiO2`, `K2O`; major-oxide closure by default | `scheme`: `peccerillo` (default), `lemaitre`, `rickwood` (shaded boundary bands). | [K2O–SiO2](16%20K2O-SiO2%20diagram.ipynb) |
| FeO*/MgO–SiO2 (Miyashiro, 1974) | `miyashiro`, `miyashiro_diagram` | SiO2 (wt%), FeOT/MgO (weight ratio) | `SiO2`, `FeOT`, `MgO`; major-oxide closure by default | Closure changes SiO2 but not the ratio. | [Miyashiro](18%20Miyashiro%20diagram.ipynb) |
| Jensen cation plot (Jensen, 1976; Jensen and Pyke, 1982, revised komatiite boundary) | `jensen`, `jensen_diagram` | Al, Fe(total) + Ti, Mg (cation %) | `Al2O3`, `FeOT`, `TiO2`, `MgO` (wt%) | Converts oxides to cation proportions. | [Jensen](22%20Jensen%20diagram.ipynb) |
| Alumina saturation (Shand, 1927; Maniar and Piccoli, 1989) | `shand`, `shand_diagram` | A/CNK = Al2O3/(CaO + Na2O + K2O), A/NK = Al2O3/(Na2O + K2O) (molar ratios) | `Al2O3`, `CaO`, `Na2O`, `K2O` (wt%); `P2O5` (wt%) for the apatite correction | `opt['apatite']` subtracts 10/3 mol of CaO per mol of P2O5 in A/CNK; `fmt['is_line']` draws A/CNK = 1.1. Both are off by default. | [Shand](24%20Shand%20diagram.ipynb) |
| R1–R2 (De la Roche et al., 1980) | `R1R2`, `R1R2_diagram` | R1 = 4Si − 11(Na + K) − 2(Fe + Ti), R2 = 6Ca + 2Mg + Al (millications per 100 g) | `SiO2`, `Al2O3`, `FeOT`, `MgO`, `CaO`, `Na2O`, `K2O`, `TiO2` (wt%) | `scheme`: `volcanic` (default) or `plutonic`; `opt['closure']` is off by default. `TiO2` is always required for R1. | [R1–R2](26%20R1-R2%20diagram.ipynb) |

### Altered volcanic rocks, tectonic discrimination and adakites

In the Winchester–Floyd rows, Zr/TiO2 means Zr (ppm) / (10,000 × TiO2 (wt%)).
In the Pearce–Cann and Shervais rows, Ti is in ppm: the functions use positive
`Ti` where available and can calculate it as 5995 × `TiO2` (wt%).

| Diagram | Function(s) | Axes or vertices | DataFrame columns | Variants and options | Notebook |
|---|---|---|---|---|---|
| Altered volcanic rocks (Winchester and Floyd, 1977) | `winchester_floyd`, `winchester_floyd_diagram` | Nb/Y, Zr/TiO2 (log ratios) | `Nb`, `Y`, `Zr` (ppm), `TiO2` (wt%) | `kind='Zr/TiO2-Nb/Y'`; no closure. | [Winchester–Floyd](32%20Winchester-Floyd%20diagrams.ipynb) |
| Altered volcanic rocks (Winchester and Floyd, 1977) | `winchester_floyd`, `winchester_floyd_diagram` | Nb/Y (log ratio), SiO2 (wt%) | `Nb`, `Y` (ppm), `SiO2` (wt%); major-oxide closure by default | `kind='SiO2-Nb/Y'`; closure applies only to SiO2. | [Winchester–Floyd](32%20Winchester-Floyd%20diagrams.ipynb) |
| Altered volcanic rocks (Winchester and Floyd, 1977) | `winchester_floyd`, `winchester_floyd_diagram` | Zr/TiO2 (log ratio), SiO2 (wt%) | `Zr` (ppm), `TiO2`, `SiO2` (wt%); major-oxide closure by default | `kind='SiO2-Zr/TiO2'`; closure applies only to SiO2. | [Winchester–Floyd](32%20Winchester-Floyd%20diagrams.ipynb) |
| Granite tectonic setting (Pearce et al., 1984) | `pearce_granite`, `pearce_granite_diagram` | Y, Nb (log ppm) | `Y`, `Nb` (ppm) | `kind='Nb-Y'` | [Pearce granites](30%20Pearce%20granite%20diagrams.ipynb) |
| Granite tectonic setting (Pearce et al., 1984) | `pearce_granite`, `pearce_granite_diagram` | Yb, Ta (log ppm) | `Yb`, `Ta` (ppm) | `kind='Ta-Yb'` | [Pearce granites](30%20Pearce%20granite%20diagrams.ipynb) |
| Granite tectonic setting (Pearce et al., 1984) | `pearce_granite`, `pearce_granite_diagram` | Y + Nb, Rb (log ppm) | `Y`, `Nb`, `Rb` (ppm) | `kind='Rb-(Y+Nb)'` | [Pearce granites](30%20Pearce%20granite%20diagrams.ipynb) |
| Granite tectonic setting (Pearce et al., 1984) | `pearce_granite`, `pearce_granite_diagram` | Yb + Ta, Rb (log ppm) | `Yb`, `Ta`, `Rb` (ppm) | `kind='Rb-(Yb+Ta)'` | [Pearce granites](30%20Pearce%20granite%20diagrams.ipynb) |
| Basalt tectonic setting (Pearce and Cann, 1973) | `pearce_cann`, `pearce_cann_diagram` | Zr, Ti/100, 3 × Y (from ppm) | `Zr`, `Y` (ppm); `Ti` (ppm) or `TiO2` (wt%) | `kind='Ti-Zr-Y'`; optional basalt filter below. | [Pearce–Cann](34%20Pearce-Cann%20diagrams.ipynb) |
| Basalt tectonic setting (Pearce and Cann, 1973) | `pearce_cann`, `pearce_cann_diagram` | Zr, Ti/100, Sr/2 (from ppm) | `Zr`, `Sr` (ppm); `Ti` (ppm) or `TiO2` (wt%) | `kind='Ti-Zr-Sr'`; optional basalt filter below. | [Pearce–Cann](34%20Pearce-Cann%20diagrams.ipynb) |
| Basalt tectonic setting (Pearce and Cann, 1973) | `pearce_cann`, `pearce_cann_diagram` | Zr, Ti (both ppm) | `Zr` (ppm); `Ti` (ppm) or `TiO2` (wt%) | `kind='Ti-Zr'`; optional basalt filter below. | [Pearce–Cann](34%20Pearce-Cann%20diagrams.ipynb) |
| Volcanic-rock tectonic setting (Wood, 1980) | `wood`, `wood_diagram` | Th, Hf/3, Ta (from ppm) | `Th`, `Hf`, `Ta` (ppm) | `kind='Th-Hf-Ta'` (default) | [Wood](50%20Wood%20Th-Hf-Ta%20diagram.ipynb) |
| Volcanic-rock tectonic setting (Wood, 1980) | `wood`, `wood_diagram` | Th, Zr/117, Nb/16 (from ppm) | `Th`, `Zr`, `Nb` (ppm) | `kind='Th-Zr-Nb'`, for analyses without reliable Hf and Ta. | [Wood](50%20Wood%20Th-Hf-Ta%20diagram.ipynb) |
| Basalt tectonic setting (Meschede, 1986) | `meschede`, `meschede_diagram` | Zr/4, 2 × Nb, Y (from ppm) | `Zr`, `Nb`, `Y` (ppm) | Does not filter by CaO + MgO. | [Meschede](52%20Meschede%20Zr-Nb-Y%20diagram.ipynb) |
| Ti–V (Shervais, 1982) | `shervais`, `shervais_diagram` | Ti (ppm)/1000, V (ppm) | `V` (ppm); `Ti` (ppm) or `TiO2` (wt%) | Includes constant Ti/V lines at 10, 20, 50 and 100. | [Shervais](54%20Shervais%20Ti-V%20diagram.ipynb) |
| Basalt tectonic setting (Cabanis and Lecolle, 1989) | `cabanis`, `cabanis_diagram` | La/10, Y/15, Nb/8 (from ppm) | `La`, `Y`, `Nb` (ppm) | — | [Cabanis–Lecolle](56%20Cabanis-Lecolle%20La-Y-Nb%20diagram.ipynb) |
| Basalt and basaltic andesite tectonic setting (Mullen, 1983) | `mullen`, `mullen_diagram` | 10 × MnO, TiO2, 10 × P2O5 (from wt%) | `MnO`, `TiO2`, `P2O5` (wt%); optional `SiO2` (wt%) | If `SiO2` is supplied, reports but does not exclude samples outside 45–54 wt%. | [Mullen](58%20Mullen%20MnO-TiO2-P2O5%20diagram.ipynb) |
| Cr–Y (Pearce, 1982) | `cr_y`, `cr_y_diagram` | Y, Cr (log ppm) | `Y`, `Cr` (ppm) | — | [Pearce Cr–Y](60%20Pearce%20Cr-Y%20diagram.ipynb) |
| Granite tectonic setting (Harris et al., 1986) | `harris`, `harris_diagram` | Hf, Rb/30, 3 × Ta (from ppm) | `Hf`, `Rb`, `Ta` (ppm) | Distinguishes syn-collisional from late and post-collisional granites. | [Harris](62%20Harris%20Hf-Rb-Ta%20diagram.ipynb) |
| Oceanic vs. continental basalts (Pearce et al., 1975) | `tkp`, `tkp_diagram` | K2O, TiO2, P2O5 (from wt%) | `K2O`, `TiO2`, `P2O5` (wt%) | Not recommended for altered, fractionated or alkaline basalts. | [TiO2–K2O–P2O5](64%20Pearce%20TiO2-K2O-P2O5%20diagram.ipynb) |
| TAKTIP, continental rift vs. plateau volcanics (Chandrasekharam and Parthasarthy, 1978; Rickwood, 1989) | `taktip`, `taktip_diagram` | TiO2/P2O5, K2O/(Na2O + K2O) (weight ratios, not multiplied by 100) | `TiO2`, `P2O5`, `K2O`, `Na2O` (wt%) | For comparison of continental suites, not general tectonic classification. | [TAKTIP](66%20TAKTIP%20diagram.ipynb) |
| Adakites and classical arc rocks (Martin, 1986) | `la_yb`, `la_yb_diagram` | YbN, LaN/YbN (dimensionless; N denotes chondrite normalization) | `La`, `Yb` (ppm) | `opt['normalization']`: `N74` (default: La = 0.329 ppm, Yb = 0.220 ppm), `SM89`, `MS95` or a reference dictionary in ppm; the fields do not change. | [Adakites](36%20Adakite%20diagrams.ipynb) |
| Adakites and classical arc rocks (Defant and Drummond, 1990; redrawn by Martin, 1999) | `sr_y`, `sr_y_diagram` | Y (ppm), Sr/Y (ratio) | `Sr`, `Y` (ppm) | — | [Adakites](36%20Adakite%20diagrams.ipynb) |

The optional Pearce–Cann basalt filter, `opt['basalt_range']=True`, also requires
`CaO` and `MgO` (wt%) and plots only samples with 12 < CaO + MgO < 20 wt%,
without closure.

### Normative diagrams and projections

**Norm/projection oxides** means `SiO2`, `Al2O3`, `MgO`, `CaO`, `Na2O`, `K2O`,
`TiO2`, `MnO`, `P2O5` and iron, all in wt%. By default, `opt['iron']=None`
requires measured `FeO` and `Fe2O3`. To use `FeOT` (or recompute the split from
both measured oxides), set `opt['iron']` to a Fe2O3/FeO weight ratio, a sequence
of ratios, `lemaitre_volcanic` or `lemaitre_plutonic`. Set
`opt['minor_as_zero']=True` to take missing `TiO2`, `MnO` and `P2O5` as zero.

| Diagram | Function(s) | Axes or vertices | DataFrame columns | Variants and options | Notebook |
|---|---|---|---|---|---|
| Normative An–Ab–Or (Barker, 1979, after O'Connor, 1965) | `barker`, `barker_diagram` | Ab, An, Or (molar % of normative feldspars) | Norm/projection oxides | `opt['quartz_rich']=True` keeps only samples with >10% normative quartz in the cation norm. | [Barker](42%20Barker%20An-Ab-Or%20diagram.ipynb) |
| CMAS projection from olivine (O'Hara, 1968) | `cmas`, `cmas_diagram` | CaSiO3, Al2O3, MgSiO3 (projected wt%) | Norm/projection oxides | `kind='CS-MS-A'` (default). | [CMAS](44%20CMAS%20projection.ipynb) |
| CMAS projection from olivine (O'Hara, 1968) | `cmas`, `cmas_diagram` | CaAl2O4 (Ne equivalent), diopside, SiO2 (projected molar proportions) | Norm/projection oxides | `kind='Ne-Di-Qz'`. | [CMAS](44%20CMAS%20projection.ipynb) |
| Normative basalt tetrahedron (Yoder and Tilley, 1962) | `yoder_tilley`, `yoder_tilley_diagram` | Ne = ne + lc + kp + 0.542(ab + an), Di = di, Ol = ol + 0.701 hy, Qz = Q + 0.458(ab + an) + 0.299 hy (from norm wt%) | Norm/projection oxides | `kind='3D'` (default); supply a 3D `ax` if reusing an axis. | [Yoder–Tilley](46%20Yoder-Tilley%20tetrahedron.ipynb) |
| Unfolded basalt tetrahedron (Thompson, 1984, after Yoder and Tilley, 1962) | `yoder_tilley`, `yoder_tilley_diagram` | Ne–Ol–Di, Ol–Di–Hy and Di–Hy–Q (proportions from norm wt%; Ne = ne + lc + kp) | Norm/projection oxides | `kind='2D'`; samples are assigned to one of the three triangles. | [Yoder–Tilley](46%20Yoder-Tilley%20tetrahedron.ipynb) |
| Normative Q–Ab–Or (granite system; Tuttle and Bowen, 1958, and others) | `qz_ab_or`, `qz_ab_or_diagram` | Ab, Q, Or (from norm wt%) | Norm/projection oxides | `fmt['minima']`: `H2O`, `dry` (both drawn by default), `An`, `F` or `None` for no reference points. `opt['granitic']=True` requires ab + or + Q >80 wt% of the norm. | [Q–Ab–Or](48%20Q-Ab-Or%20diagrams.ipynb) |
| Normative Q'(F')–ANOR (Streckeisen and Le Maitre, 1979) | `streckeisen_lemaitre`, `streckeisen_lemaitre_diagram` | ANOR = 100 An/(Or + An); Q' = 100 Q/(Q + Or + Ab + An) above zero, or −F' below, where F' = 100 (Ne + Lc + Kp)/(Ne + Lc + Kp + Or + Ab + An) (cation-norm proportions, %) | Norm/projection oxides | `fmt['grid']` is off by default. | [Q'(F')–ANOR](48%20Q-Ab-Or%20diagrams.ipynb) |

### Water analyses

In `piper` and `stiff`, the columns are the ions `Ca`, `Mg`, `Na`, `K`, `Cl`, `SO4` and
`HCO3`, and `CO3` if it was measured, in mg/L by default, or in meq/L with
`opt={"units": "meq/L"}`. The arrays go in this order.

The three ternary diagrams use mass, always in mg/L (practically mg/kg in dilute waters).
Their arrays go in the order of the name of the function, such as `[Na, K, Mg]`, and not in
that of the vertices.

| Diagram | Function(s) | Axes or vertices | DataFrame columns | Variants and options | Notebook |
|---|---|---|---|---|---|
| Piper (Piper, 1944) | `piper`, `piper_diagram` | Ca, Mg, Na + K; HCO3 + CO3, SO4, Cl (% of the meq of the cations and of the anions), and their projection on a diamond | The ions above | `fmt['facies']=True` draws the limits of the hydrochemical facies of Back (1966); `fmt['grid']` is on by default. | [Piper](68%20Piper%20diagram.ipynb) |
| Stiff (Stiff, 1951; order of the ions of Hem, 1985) | `stiff`, `stiff_sample`, `stiff_diagram` | Na + K, Ca, Mg (left) and Cl, HCO3 + CO3, SO4 (right), in meq/L | The ions above | `stiff` returns a figure with a panel for each sample. `fmt['scale']`: `common` (default), `sample` (one scale for each panel) or a number. `fmt['label']` is the column with the names. `stiff_sample` draws one sample on an `ax`. | [Stiff](70%20Stiff%20diagram.ipynb) |
| Cl-SO4-HCO3 (Giggenbach, 1991) | `cl_so4_hco3`, `cl_so4_hco3_diagram` | SO4, Cl, HCO3 (mass) | `Cl`, `SO4`, `HCO3`; `CO3` if it was measured | `fmt['labels']=False` removes the names of the types of water, which are only qualitative: there are no limits. `CO3` is added as the HCO3 with the same carbon. | [Cl-SO4-HCO3](72%20Cl-SO4-HCO3%20diagram.ipynb) |
| Cl-Li-B (Giggenbach, 1991) | `cl_li_b`, `cl_li_b_diagram` | Li, Cl/100, B/4 (mass) | `Cl`, `Li`, `B` | `opt['trace_units']`: units of Li and B, `mg/L` (default) or `ug/L`. Without fields. | [Cl-Li-B](74%20Cl-Li-B%20diagram.ipynb) |
| Na-K-Mg (Giggenbach, 1988) | `na_k_mg`, `na_k_mg_diagram` | K/100, Na/1000, square root of Mg (mg/kg) | `Na`, `K`, `Mg` | Calculated full-equilibrium and MI = 2.0 curves. `fmt['temperatures']`: marks in °C (`None` for no marks); `fmt['isotherms']` (since 0.9.1): both isotherm families at those temperatures (`False` by default); `fmt['labels']`: names of the zones. | [Na-K-Mg](76%20Na-K-Mg%20diagram.ipynb) |

`piper` and `stiff` have the same `opt` for the data. `opt['report']=False` hides the
sample report, but the warning about negative or infinite concentrations still appears. The ternary diagrams have only `censored`, `dropna` and `report`. The functions of
the last table are in `geochem` and in `geochem.plt`, and have these options as arguments:

| Option | Default | What it does |
|---|---|---|
| `units` | `mg/L` | Units of the table: `mg/L` or `meq/L`. Wrong units cannot be detected. |
| `censored` | `half` | `half` takes the text `<x` as x/2, as `preproc`; `missing` takes it as missing. |
| `tolerance` | `5` | A warning counts the samples with a charge balance error over this value (%). `None` skips it. |
| `drop_unbalanced` | `False` | Leaves out these samples. Only in the diagrams. |

- **A missing ion is not zero.** Samples without one of the ions used, or with an unreadable
  text, are not plotted, and a message counts them. Negative and infinite values are missing.
  If `CO3` exists but is missing in a sample, the sample is plotted without it, with a
  warning.
- `HCO3` can be the total alkalinity expressed as HCO3 only if HCO3 and CO3 are practically
  the only species that contribute to it: not with a pH over about 9.5, or with much borate,
  silicate, sulfide or organic acids (Hem, 1985). If you give the alkalinity, do not give
  `CO3`, which would be counted twice. The `HCO3` of `yellowstone_water_example.csv` is an alkalinity.
- This is valid in equivalents (`piper`, `stiff`, `ion_balance`). In `cl_so4_hco3`, which uses
  mass, the alkalinity is only an approximation for waters with negligible CO3, because it
  counts each CO3 twice. With CO3, give bicarbonate and carbonate, measured or calculated by
  speciation. If the table has a column of pH, a warning counts the samples over 9 without CO3.
- `preproc` is not necessary. It converts `Ca`, `Mg`, `Na`, `K`, `Cl`, `SO4` and `Li`, but not
  `HCO3`, `CO3` and `B`, which these functions read in any case.
- `na_k_mg` does not plot the samples with a zero in Na, K or Mg, and they have no maturity
  index: Mg = 0 is usually a value below the detection limit, and it would seem a water in
  equilibrium. Write `<limit` if you know it.
- The Na-K-Mg diagram and the geothermometers are for waters with a pH near neutral, and this
  is not checked. In brines, divide mg/L by the density (kg/L). The geothermometers follow
  Giggenbach (1988, eqs. 24 and 25, p. 2761); MI follows eq. 28 (p. 2761), with MI = 2.0
  as a rough guideline (p. 2763). Use `fmt={"isotherms": True}` to show both families of
  isotherms (Fig. 9, p. 2758) at the temperatures marked on the full-equilibrium curve.

| Function | Returns |
|---|---|
| `water_meq` | The ions in meq/L. |
| `ion_balance` | Sums of cations and anions (meq/L) and charge balance error (%). `extra` adds other ions, such as `["Li", "F", "NO3", "NH4"]`. No sample is removed. |
| `piper_coordinates` | Percentages, and positions in the axes of `piper_diagram`. |
| `piper_facies` | Dominant ions and hydrochemical facies of Back (1966). |
| `geothermometers` | K-Na and K-Mg temperatures (°C) of Giggenbach (1988). |
| `maturity_index` | Maturity index: about 2.66 if both temperatures agree; under 2.0, the K-Na temperature is not reliable. |
| `na_k_mg_equilibrium` | Points of the full equilibrium curve at the temperatures given. |

### General-purpose plots and ternary building blocks

| Diagram | Function(s) | Axes or vertices | DataFrame columns | Variants and options | Notebook |
|---|---|---|---|---|---|
| Harker variation diagrams | `harker` | `x_col` (default SiO2, wt%), one panel per `y_cols` entry (default: other available major oxides, wt%) | `x_col` and selected `y_cols`; at least one y variable | Returns a figure; grouped plots use a shared legend (`legend_loc`, `legend_bbox_to_anchor`, `legend_ncol` in `fmt`). | [Harker](12%20Harker%20diagram.ipynb) |
| Generic X–Y scatter plot | `scatter` | `x_col`, `y_col` (defaults `X`, `Y`; units depend on the data) | `x_col`, `y_col` | `fmt['grid']` and `opt['report']` are on by default. | [Harker and scatter](12%20Harker%20diagram.ipynb) |
| Normalized spider plot (Sun and McDonough, 1989, reference values) | `spider` | Ordered `elements`; sample/reference on a log scale (dimensionless, with concentrations in matching units, typically ppm) | Selected `elements` with reference values; only usable columns are normalized | `norm`: `chondrite` (default), `mantle`, `nmorb`, `oib`. `fmt['mode']`: `samples` (default), `area` (minimum to maximum of each group) or `both`. By default, ignores zeros, omits empty elements and joins gaps with dashed lines; `opt['as_reported']=True` turns those options off. Negative and infinite values are always missing. See [the options](#spider-diagram-options). | [Spider](14%20Spider%20diagram.ipynb), [OIB](38%20OIB%20spider%20diagram.ipynb) |
| Spider plot of prepared values | `spiderplot` | Ordered `elements`; supplied values on a log scale (e.g., ppm or normalized ratios) | Selected `elements` to plot | No normalization. Same [options](#spider-diagram-options) as `spider`. Several calls can share an `ax`. | [Spider](14%20Spider%20diagram.ipynb) |
| Generic ternary | `ternary` | Three user-selected components in compatible units (e.g., all wt% or all ppm), closed to their sum | The three named `columns` | `opt['factors']` multiplies the vertices before closure (default `(1, 1, 1)`); `fmt['verts']` sets labels; `fmt['triangle']=False` overlays on existing axes. | [Ternary](28%20Ternary%20diagram.ipynb) |
| Empty ternary frame | `triangle` | Three user-labeled vertices | None (no sample data) | `fmt['verts']` defaults to `('X', 'Y', 'Z')`; `None` hides labels. | [Ternary](28%20Ternary%20diagram.ipynb) |
| Points on a ternary plot | `tridata` | `x`, `y`, `z` in compatible units, plotted as proportions | None (three arrays) | Draws points without a frame; `fmt['fmt_str']` or `fmt['fmt_plt']` styles them. Missing values are gaps, including negative and infinite values (with a warning). | [AFM](10%20AFM%20diagram.ipynb) |
| Ternary boundary lines | `triangle_boundary` | Triplets of vertex proportions in `points` (after any factors) | None (two or more triplets) | Repeat the first triplet to close a field; a new triangle is created if no `ax` is given. | [Ternary](28%20Ternary%20diagram.ipynb) |
| Ternary constant-component lines | `triangle_lineplot` | `icomp` selects the opposite vertex (0, 1 or 2); `perc` specifies fractions (0–1) | None (fractions or an array of fractions) | `dl` sets resolution; `returnline=True` returns coordinates instead of drawing, with a row of NaN between two lines. | [Ternary](28%20Ternary%20diagram.ipynb) |

### Spider Diagram Options

`fmt['mode']` selects what `spider` and `spiderplot` draw:

| `fmt['mode']` | What it draws |
|---|---|
| `'samples'` (default) | A line with markers for each sample. |
| `'area'` | The area from the **minimum to the maximum** value of each element: one for each group of `fmt['groupby']`, or one for all the samples. |
| `'both'` | The area with a light fill, and a thin line of a darker tone for each sample. |
| `{'Quizapu': 'area'}` | A mode for some groups of `fmt['groupby']`. The groups that are not named use `'samples'`. It needs a DataFrame, and cannot be used with `fmt['fmt_plt']`. |

The area is **not a statistical interval**: one anomalous sample makes it wider. Where no
sample of the group has a value, the area continues paler and with dashed edges, or is left
open, according to `bridge_gaps` and `max_gap`.

```python
gc.spider(df, elements, fmt={"mode": "area", "groupby": "Source"})
gc.spider(df, elements, fmt={"mode": "both", "groupby": "Source"})
gc.spider(df, elements, fmt={"mode": {"Quizapu": "area"}, "groupby": "Source"})
```

`fmt['colors']` is a dictionary with the colors of some groups of `fmt['groupby']`. The
other groups keep the automatic color. Any color of Matplotlib is valid:

- **One color**: the lines of `'samples'` have exactly that color. The fill of an area is
  light, and its edges and the thin lines of `'both'` have a darker tone.
- **`{'area': ..., 'line': ...}`**: one color for the area with its edges, and another one
  for the lines of the samples. If one of them is missing, it is automatic.

```python
gc.spider(df, elements, fmt={
    "groupby": "Source",
    "mode": {"Quizapu": "area", "Mondaca": "both"},
    "colors": {
        "Quizapu": "gray",
        "Hornitos": "tab:red",
        "Mondaca": {"area": "gold", "line": "darkorange"},
    },
})
```

`spider` and `spiderplot` can adjust the data before plotting. They **print every
adjustment that they make**, and a note under the axes explains the areas, the dashed lines
and the hollow markers.

Prepare the table with `gc.preproc(df)` first. These functions do not convert text: a
value such as `<3` raises a `ValueError` that identifies it, and a column named `TiO2 `
(with a space) is not used. `preproc` replaces `<x` with `x/2`, half of the detection
limit, and removes the spaces. Any other text, also numbers with commas such as `52,3`,
becomes missing, and `preproc` prints which ones. If such a text is in `FeO`, `Fe2O3` or
`FeOT` and `FeOT` would have to be calculated without it, `preproc` raises a `ValueError`
and does not change the table; `n.d.`, `-` and similar texts only mean that there is no
value. If only one of `FeO` and `Fe2O3` has a value, also because the table does not have the
other column, `FeOT` is calculated from it, and a warning counts these samples: it is correct
only if that oxide is the total iron. A negative or infinite value, such as the code -9999,
becomes missing, with a warning. The options below do not undo these changes.

Each adjustment has its own key in `opt`:

| Option | Default | What it does |
|---|---|---|
| `drop_nonpositive` | `True` | Takes zeros as missing: a logarithmic axis cannot show them. |
| `drop_empty` | `True` | Leaves out of the axis the elements without any valid value. Their neighbors become contiguous. |
| `bridge_gaps` | `True` | Joins the values at both sides of a gap with a **dashed** line (dotted if the line of the user is not solid). Solid lines join only contiguous elements with a value. |
| `max_gap` | `None` | Maximum number of consecutive missing elements that `bridge_gaps` joins. `None` joins all the gaps; `2` leaves open those of three or more elements; `0` leaves all of them open. Elements left out by `drop_empty` do not count. |
| `calc_from_oxides` | `False` | Calculates K, Ti and P (ppm) from `K2O`, `TiO2` and `P2O5` (wt%), only where there is no valid measured value (a zero discarded by `drop_nonpositive` is not valid), and draws them with **hollow** markers. The factors are 8302, 5995 and 4364. These estimates can be unrealistic. In `spiderplot`, use it only with data in ppm. |
| `dropna` | `False` | Plots only the samples with a value for every element left on the axis. |
| `as_reported` | `False` | Turns off all the options above, even if they are given: the values of the table are plotted without changes, except the negative and infinite ones. |
| `report` | `True` | Prints what was done. Negative and infinite values are reported even when `False`. |

Negative and infinite values are always taken as missing. `fmt['note']=False` removes the note under
the axes, also that of a previous call on the same `ax`.

```python
elements = gc.getnames_trace()
gc.spider(df, elements, opt={"as_reported": True})       # no adjustments
gc.spider(df, elements, opt={"bridge_gaps": False})      # leave the gaps open
gc.spider(df, elements, opt={"max_gap": 2})              # join only the short gaps
gc.spider(df, elements, opt={"calc_from_oxides": True})  # estimate K, Ti and P
```

## Data Model

For DataFrame workflows:

- each row is a sample;
- each geochemical component is a column;
- standard names in DataFrames should follow the symbols defined in `geochem.parameters`;
- metadata columns such as `Sample`, `Source`, `Type`, or `Description` can be
  kept alongside the geochemical data.

### Negative and infinite values

Since 0.9.1, the functions **treat negative and infinite concentrations as missing
(NaN) and print a warning** with the columns and the samples. If you use 0.9.0, the
rules differ by function; see the [changelog](../CHANGELOG.md#091). Then the rules of the
missing values apply: for example, a sample with P2O5 = -0.01 is normalized to 100 wt%
without P2O5, and a sample without a valid K2O is not plotted in `TAS`.

- `preproc` writes the NaN in the table, as its other changes. The other functions do not
  change the data (`calculate_FeOT` only changes `FeOT`).
- It is for oxides, elements, volatiles, ions and `Mg#`. Other columns are not changed,
  because they can be really negative: `LOI` (the iron takes oxygen), Eh, isotopic ratios,
  balances, or R1. `X` and `Z` are not changed either, nor `Y` together with `X`, since they
  can be coordinates; without `X`, `Y` is yttrium.
- `scatter` and `harker` use the names of the variables to decide. The three components of
  `ternary` and `tridata`, and the columns of `closure` and `geochem.coda`, cannot be
  negative whatever their names. A negative `LOI` can be real, but it is not a component of
  the composition: since 0.9.1.5, `closure` leaves it out of the sum, with a warning, and
  `coda` always leaves out `LOI`, also a positive one. In 0.9.1 a negative `LOI` raises a
  `ValueError` in both.
- Since 0.9.1.5, in the functions with a `report` option, this warning still appears, once
  per call, with `report=False` (in the plots, `opt={"report": False}`); the other messages
  controlled by `report` remain hidden.

Useful column-name helpers:

```python
import geochem as gc

gc.getnames_major()
gc.getnames_trace()
gc.getnames_REE()
gc.getnames_all()
```

`preproc` converts the columns with the names of `getnames_all()`. Since 0.9.2, they include
fluorine, `F`.

## High-Level And Low-Level Workflows

The package is intended to support both quick analysis and custom figure
construction.

High-level functions do common tasks in one call:

```python
import geochem.plt as gc

gc.preproc(df)
gc.TAS(df)
gc.AFM(df)
gc.spider(df, elements=gc.getnames_trace())
gc.harker(df)
gc.harker(df, x_col="MgO")   # MgO on the common x-axis
gc.harker(df, x_col="Mg#")   # since 0.9.1.6: Mg# from MgO and FeOT, all iron as Fe2+
```

Low-level functions expose the pieces needed for custom work:

```python
import matplotlib.pyplot as plt
import geochem.plt as gc

fig, ax = plt.subplots()
gc.tas_diagram(ax=ax)

major = df[gc.getnames_major()].copy()
major = gc.closure(major)
major["alkalis"] = major["Na2O"] + major["K2O"]

ax.plot(major["SiO2"], major["alkalis"], marker="o", linestyle="")
```

NumPy-style inputs are also supported by many functions:

```python
import numpy as np
import geochem as gc

arr = np.array([[10, 40], [20, 30]])
gc.closure(arr, total=100)
```

`closure` leaves missing values out of the sum, so the other components of those samples
are overestimated: a warning says how many samples are affected. Negative and infinite
values are missing, with a warning. A negative `LOI` is also left out of the sum and is NaN
in the result, but a positive one is in the sum: select only the components to normalize all
the samples in the same way. Text and repeated columns raise a `ValueError`.
Select complete analyses, without `FeO` and `Fe2O3` if you use `FeOT`.

The functions of `geochem.coda` (`closure`, `clr`, `alr`, `centrec`, `pertur`, `power`,
`geom`) work with compositions, in arrays, or in a DataFrame or a Series with only the
components:

```python
from geochem import coda

oxides = df[["SiO2", "Al2O3", "MgO", "CaO"]]
coda.clr(oxides)                 # DataFrame with the same samples and columns
coda.alr(oxides, "SiO2")         # ln(x / SiO2), without the column SiO2
```

Zeros raise a `ValueError` where a logarithm is needed; samples with missing values, also
the negative ones, give NaN (in `alr`, only the log-ratios that use the missing value).

Since 0.9.1.5, `LOI` is always left out of the composition, whatever its value is, with a
warning: its column is NaN in the result, and the others are calculated as if it did not
exist. It cannot be the denominator of `alr`. In 0.9.1, a positive `LOI` is one more
component, and a negative one raises a `ValueError`. Arrays do not have names: remove `LOI`
from them before, in any version.

## Documentation

The tutorial notebooks are in this folder. The [notebook index](00%20Index.ipynb) shows
all of them with example plots. Start with [loading data](04%20load%20data.ipynb),
[preprocessing](06%20preprocessing.ipynb) or the [CIPW norm](40%20CIPW%20norm.ipynb).
See [Available Diagrams](#available-diagrams) for plotting tutorials.

### Example Data and Licenses

The example datasets are in [`data/`](data/). `data_example.csv` and
`datos_ejemplo.xlsx` have the same table of Andean volcanic rocks. They were corrected
in place according to Table 2 of Ruprecht et al. (2012,
[doi:10.1093/petrology/egs002](https://doi.org/10.1093/petrology/egs002)): the trace elements
of ten rows were one column to the left, and four values of U were missing.
[data/DATA_SOURCES.md](data/DATA_SOURCES.md) lists the sources, the corrections and the rows
that have not been checked. The previous versions are in the Git history.
The Gard, Hasterok and Halpin (2019) compilation, v1.1.0
([doi:10.5281/zenodo.3359791](https://doi.org/10.5281/zenodo.3359791)), is published
under CC BY 4.0. `adakite_example.csv`, `taktip_basalt_example.csv` and
27 rows of `basalt_example.csv` come from [GEOROC](https://georoc.eu/georoc/cite.asp)
via that compilation and are distributed under
[CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/), with credit to
GEOROC, Gard et al. and the original studies. The other basalt rows come from
Gard et al. and Stracke et al. (2022) and remain under CC BY 4.0. See
[DATA_SOURCES.md](data/DATA_SOURCES.md#basalt_examplecsv)
for the row identifiers and corrections.
`plutonic_example.csv` also has one row (`kg-30`) shared with GEOROC;
that row is distributed under CC BY-SA 4.0 with the same attribution practice.
Its other rows and the `granite_example.csv`, `granite_hf_example.csv`
and `greenstone_example.csv` tables come from Gard et al. (2019).
`colca_water_example.csv` is Table 2 of Tyc et al. (2022,
[doi:10.1016/j.jvolgeores.2022.107513](https://doi.org/10.1016/j.jvolgeores.2022.107513)),
under CC BY 4.0, and `yellowstone_water_example.csv`, a selection of the data release of
McCleskey et al. (2022, [doi:10.5066/P92XKJU7](https://doi.org/10.5066/P92XKJU7)), under
CC0 1.0. See [DATA_SOURCES.md](data/DATA_SOURCES.md#colca_water_examplecsv) for the changes.

[`lascar_water_example.csv`](data/lascar_water_example.csv) contains 15 spring analyses from
Wechsler Pizarro (2024; no reuse license declared). [`new_zealand_wells_example.csv`](data/new_zealand_wells_example.csv)
contains 10 well analyses from Ibrahim (2017; CC BY 4.0), including nine wells in New Zealand
and one in Lebanon. See [data provenance and the Broadlands 11 comparison](data/DATA_SOURCES.md#new_zealand_wells_examplecsv).

Sources and licenses of the diagram boundaries and example data are listed in
[data/THIRD_PARTY.md](data/THIRD_PARTY.md).
The MIT License covers the code, not the example data.

## Package Structure

```text
geochem/
  parameters.py      Standard names and reference values
  preproc.py         DataFrame preprocessing pipeline
  utils.py           Closure, FeOT and cation utilities
  norms.py           CIPW norm and division of total iron
  water.py           Units, charge balance, Piper facies and geothermometers of waters
  plt/               Plotting functions and diagrams
  coda/              Compositional data analysis utilities
docs/                Tutorial notebooks and this guide
  data/              Example data, with their sources and licenses
skills/              Agent Skill to use geochem with AI assistants
```
