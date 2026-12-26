# geochem

[![PyPI](https://img.shields.io/pypi/v/geochem)](https://pypi.org/project/geochem/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25668593.svg)](https://doi.org/10.5281/zenodo.25668593)

`geochem` is a small Python package for exploring, preprocessing, plotting, and
analyzing geochemical data. It is designed for notebook-based work with
volcanic and igneous geochemical datasets, while still exposing reusable
functions for custom figures and workflows.

The package works primarily with `pandas.DataFrame` objects where rows are
samples and columns are geochemical components named with conventional symbols
such as `SiO2`, `FeOT`, `MgO`, `La`, `Rb`, and `Sr`. Many plotting and numerical
functions also accept NumPy arrays or sequences of arrays for users who prefer a
lower-level workflow.

## Main Features

**Looking for a diagram?** The [notebook index](https://github.com/volcanlab/geochem/blob/main/docs/00%20Index.ipynb) lists every
tutorial with a short description and an example of each plot.

- Standard geochemical component lists for major oxides, trace elements, and
  rare earth elements.
- Preprocessing helpers for common geochemical datasets:
  - strip whitespace from column names;
  - convert geochemical values to numeric data;
  - parse values such as `<0.5` as half the detection limit;
  - calculate `FeOT` from `FeO` and `Fe2O3`.
- Closure normalization for DataFrames and NumPy arrays.
- Molar proportions and cation percentages from oxides in wt%.
- CIPW norm in wt% or cation %, with several options to divide total iron into FeO
  and Fe2O3 (a fixed ratio, or the equations of Le Maitre, 1976).
- [Matplotlib-based geochemical diagrams](#available-diagrams).
- Low-level plotting helpers for building customized figures.
- Compositional data analysis utilities in `geochem.coda`.

## Use geochem With an AI Assistant

The folder [`skills/geochem`](https://github.com/volcanlab/geochem/tree/main/skills/geochem)
is an [Agent Skill](https://agentskills.io): instructions that teach an AI assistant
(Claude Code, Codex, Gemini CLI, and others) to choose, plot and customize the diagrams
of `geochem`. It is not included in the PyPI package. See
[skills/README.md](https://github.com/volcanlab/geochem/blob/main/skills/README.md) to
install and update it.

## Installation

`geochem` requires Python 3.9 or newer. To install the released package from PyPI:

```bash
pip install geochem
```

To read or write `.xlsx` files with pandas, install the optional Excel extra:

```bash
pip install "geochem[excel]"
```

To install the latest code from GitHub instead:

```bash
python -m pip install git+https://github.com/volcanlab/geochem.git
```

If you use conda, activate your environment before running the install command.
With [uv](https://docs.astral.sh/uv/), run `uv add geochem` in your project.

## Development With uv

To work on `geochem` itself, clone the repository and create its environment
with uv:

```bash
git clone https://github.com/volcanlab/geochem.git
cd geochem
uv sync --extra dev
```

This installs the package in editable mode in `.venv/`. To open the tutorial
notebooks:

```bash
uv run --with jupyter --with openpyxl jupyter lab
```

## Quick Start

Download [data_example.csv](https://github.com/volcanlab/geochem/blob/main/docs/data_example.csv) and save it
in your working directory before running this example.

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

# Spider diagram: norm is "chondrite", "mantle", "nmorb" or "oib"
gc.spider(df, elements=gc.getnames_trace(), norm="oib")

# The same, without any adjustment of the data (see "Spider Diagram Options")
gc.spider(df, elements=gc.getnames_trace(), norm="oib", opt={"as_reported": True})
```

See [Available Diagrams](#available-diagrams) for the full list, column
requirements and examples in the notebooks.

## Available Diagrams

The functions below are available from `geochem.plt`. Where a row lists a
sample plot and a template, the template draws the frame, fields or reference
lines without sample data and needs no DataFrame columns.

- `data`: a DataFrame with the numeric columns listed below, or arrays in the
  order documented by the function. Some functions take raw components; others
  take values already calculated for the axes. Spider plots accept a NumPy
  array with one column per element.
- `fmt`: a dictionary of formatting overrides, such as `title`, `show` and,
  where supported, `groupby` (the name of a DataFrame column used to color
  samples).
- `opt`: a dictionary of processing overrides, such as `dropna` and, where
  supported, `closure`. Options specific to a diagram are listed below.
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
one of their values, that sample cannot be normalized and is not plotted.
Closure does not apply to array inputs.

### Major-oxide classification and series

| Diagram | Function(s) | Axes or vertices | DataFrame columns | Variants and options | Notebook |
|---|---|---|---|---|---|
| TAS (Le Maitre et al., 1989; Cox et al., 1979; plutonic adaptation by Wilson, 1989) | `TAS`, `tas_diagram` | SiO2, Na2O + K2O (both wt%) | `SiO2`, `Na2O`, `K2O`; major-oxide closure by default | `opt['scheme']` in `TAS`, `scheme` in the template: `lemaitre` (default), `cox_volcanic`, `cox_plutonic`; `fmt['abbrev']` applies only to `lemaitre`. | [Le Maitre](https://github.com/volcanlab/geochem/blob/main/docs/08%20TAS%20diagram.ipynb), [Cox](https://github.com/volcanlab/geochem/blob/main/docs/20%20TAS%20Cox%20diagram.ipynb) |
| AFM (Irvine and Baragar, 1971, boundary) | `AFM` | Na2O + K2O, FeOT, MgO (from wt%) | `Na2O`, `K2O`, `FeOT`, `MgO` | `opt['I&B71']` toggles the boundary (on by default); whole-analysis closure is not needed and `opt['closure']` has no effect. Omit `data` to draw only the diagram. | [AFM](https://github.com/volcanlab/geochem/blob/main/docs/10%20AFM%20diagram.ipynb) |
| K2O–SiO2 (Peccerillo and Taylor, 1976; Le Maitre et al., 1989; Rickwood, 1989) | `K2O_SiO2`, `k2o_diagram` | SiO2, K2O (both wt%) | `SiO2`, `K2O`; major-oxide closure by default | `scheme`: `peccerillo` (default), `lemaitre`, `rickwood` (shaded boundary bands). | [K2O–SiO2](https://github.com/volcanlab/geochem/blob/main/docs/16%20K2O-SiO2%20diagram.ipynb) |
| FeO*/MgO–SiO2 (Miyashiro, 1974) | `miyashiro`, `miyashiro_diagram` | SiO2 (wt%), FeOT/MgO (weight ratio) | `SiO2`, `FeOT`, `MgO`; major-oxide closure by default | Closure changes SiO2 but not the ratio. | [Miyashiro](https://github.com/volcanlab/geochem/blob/main/docs/18%20Miyashiro%20diagram.ipynb) |
| Jensen cation plot (Jensen, 1976; Jensen and Pyke, 1982, revised komatiite boundary) | `jensen`, `jensen_diagram` | Al, Fe(total) + Ti, Mg (cation %) | `Al2O3`, `FeOT`, `TiO2`, `MgO` (wt%) | Converts oxides to cation proportions. | [Jensen](https://github.com/volcanlab/geochem/blob/main/docs/22%20Jensen%20diagram.ipynb) |
| Alumina saturation (Shand, 1927; Maniar and Piccoli, 1989) | `shand`, `shand_diagram` | A/CNK = Al2O3/(CaO + Na2O + K2O), A/NK = Al2O3/(Na2O + K2O) (molar ratios) | `Al2O3`, `CaO`, `Na2O`, `K2O` (wt%); `P2O5` (wt%) for the apatite correction | `opt['apatite']` subtracts 10/3 mol of CaO per mol of P2O5 in A/CNK; `fmt['is_line']` draws A/CNK = 1.1. Both are off by default. | [Shand](https://github.com/volcanlab/geochem/blob/main/docs/24%20Shand%20diagram.ipynb) |
| R1–R2 (De la Roche et al., 1980) | `R1R2`, `R1R2_diagram` | R1 = 4Si − 11(Na + K) − 2(Fe + Ti), R2 = 6Ca + 2Mg + Al (millications per 100 g) | `SiO2`, `Al2O3`, `FeOT`, `MgO`, `CaO`, `Na2O`, `K2O`, `TiO2` (wt%) | `scheme`: `volcanic` (default) or `plutonic`; `opt['closure']` is off by default. `TiO2` is always required for R1. | [R1–R2](https://github.com/volcanlab/geochem/blob/main/docs/26%20R1-R2%20diagram.ipynb) |

### Altered volcanic rocks, tectonic discrimination and adakites

In the Winchester–Floyd rows, Zr/TiO2 means Zr (ppm) / (10,000 × TiO2 (wt%)).
In the Pearce–Cann and Shervais rows, Ti is in ppm: the functions use positive
`Ti` where available and can calculate it as 5995 × `TiO2` (wt%).

| Diagram | Function(s) | Axes or vertices | DataFrame columns | Variants and options | Notebook |
|---|---|---|---|---|---|
| Altered volcanic rocks (Winchester and Floyd, 1977) | `winchester_floyd`, `winchester_floyd_diagram` | Nb/Y, Zr/TiO2 (log ratios) | `Nb`, `Y`, `Zr` (ppm), `TiO2` (wt%) | `kind='Zr/TiO2-Nb/Y'`; no closure. | [Winchester–Floyd](https://github.com/volcanlab/geochem/blob/main/docs/32%20Winchester-Floyd%20diagrams.ipynb) |
| Altered volcanic rocks (Winchester and Floyd, 1977) | `winchester_floyd`, `winchester_floyd_diagram` | Nb/Y (log ratio), SiO2 (wt%) | `Nb`, `Y` (ppm), `SiO2` (wt%); major-oxide closure by default | `kind='SiO2-Nb/Y'`; closure applies only to SiO2. | [Winchester–Floyd](https://github.com/volcanlab/geochem/blob/main/docs/32%20Winchester-Floyd%20diagrams.ipynb) |
| Altered volcanic rocks (Winchester and Floyd, 1977) | `winchester_floyd`, `winchester_floyd_diagram` | Zr/TiO2 (log ratio), SiO2 (wt%) | `Zr` (ppm), `TiO2`, `SiO2` (wt%); major-oxide closure by default | `kind='SiO2-Zr/TiO2'`; closure applies only to SiO2. | [Winchester–Floyd](https://github.com/volcanlab/geochem/blob/main/docs/32%20Winchester-Floyd%20diagrams.ipynb) |
| Granite tectonic setting (Pearce et al., 1984) | `pearce_granite`, `pearce_granite_diagram` | Y, Nb (log ppm) | `Y`, `Nb` (ppm) | `kind='Nb-Y'` | [Pearce granites](https://github.com/volcanlab/geochem/blob/main/docs/30%20Pearce%20granite%20diagrams.ipynb) |
| Granite tectonic setting (Pearce et al., 1984) | `pearce_granite`, `pearce_granite_diagram` | Yb, Ta (log ppm) | `Yb`, `Ta` (ppm) | `kind='Ta-Yb'` | [Pearce granites](https://github.com/volcanlab/geochem/blob/main/docs/30%20Pearce%20granite%20diagrams.ipynb) |
| Granite tectonic setting (Pearce et al., 1984) | `pearce_granite`, `pearce_granite_diagram` | Y + Nb, Rb (log ppm) | `Y`, `Nb`, `Rb` (ppm) | `kind='Rb-(Y+Nb)'` | [Pearce granites](https://github.com/volcanlab/geochem/blob/main/docs/30%20Pearce%20granite%20diagrams.ipynb) |
| Granite tectonic setting (Pearce et al., 1984) | `pearce_granite`, `pearce_granite_diagram` | Yb + Ta, Rb (log ppm) | `Yb`, `Ta`, `Rb` (ppm) | `kind='Rb-(Yb+Ta)'` | [Pearce granites](https://github.com/volcanlab/geochem/blob/main/docs/30%20Pearce%20granite%20diagrams.ipynb) |
| Basalt tectonic setting (Pearce and Cann, 1973) | `pearce_cann`, `pearce_cann_diagram` | Zr, Ti/100, 3 × Y (from ppm) | `Zr`, `Y` (ppm); `Ti` (ppm) or `TiO2` (wt%) | `kind='Ti-Zr-Y'`; optional basalt filter below. | [Pearce–Cann](https://github.com/volcanlab/geochem/blob/main/docs/34%20Pearce-Cann%20diagrams.ipynb) |
| Basalt tectonic setting (Pearce and Cann, 1973) | `pearce_cann`, `pearce_cann_diagram` | Zr, Ti/100, Sr/2 (from ppm) | `Zr`, `Sr` (ppm); `Ti` (ppm) or `TiO2` (wt%) | `kind='Ti-Zr-Sr'`; optional basalt filter below. | [Pearce–Cann](https://github.com/volcanlab/geochem/blob/main/docs/34%20Pearce-Cann%20diagrams.ipynb) |
| Basalt tectonic setting (Pearce and Cann, 1973) | `pearce_cann`, `pearce_cann_diagram` | Zr, Ti (both ppm) | `Zr` (ppm); `Ti` (ppm) or `TiO2` (wt%) | `kind='Ti-Zr'`; optional basalt filter below. | [Pearce–Cann](https://github.com/volcanlab/geochem/blob/main/docs/34%20Pearce-Cann%20diagrams.ipynb) |
| Volcanic-rock tectonic setting (Wood, 1980) | `wood`, `wood_diagram` | Th, Hf/3, Ta (from ppm) | `Th`, `Hf`, `Ta` (ppm) | `kind='Th-Hf-Ta'` (default) | [Wood](https://github.com/volcanlab/geochem/blob/main/docs/50%20Wood%20Th-Hf-Ta%20diagram.ipynb) |
| Volcanic-rock tectonic setting (Wood, 1980) | `wood`, `wood_diagram` | Th, Zr/117, Nb/16 (from ppm) | `Th`, `Zr`, `Nb` (ppm) | `kind='Th-Zr-Nb'`, for analyses without reliable Hf and Ta. | [Wood](https://github.com/volcanlab/geochem/blob/main/docs/50%20Wood%20Th-Hf-Ta%20diagram.ipynb) |
| Basalt tectonic setting (Meschede, 1986) | `meschede`, `meschede_diagram` | Zr/4, 2 × Nb, Y (from ppm) | `Zr`, `Nb`, `Y` (ppm) | Does not filter by CaO + MgO. | [Meschede](https://github.com/volcanlab/geochem/blob/main/docs/52%20Meschede%20Zr-Nb-Y%20diagram.ipynb) |
| Ti–V (Shervais, 1982) | `shervais`, `shervais_diagram` | Ti (ppm)/1000, V (ppm) | `V` (ppm); `Ti` (ppm) or `TiO2` (wt%) | Includes constant Ti/V lines at 10, 20, 50 and 100. | [Shervais](https://github.com/volcanlab/geochem/blob/main/docs/54%20Shervais%20Ti-V%20diagram.ipynb) |
| Basalt tectonic setting (Cabanis and Lecolle, 1989) | `cabanis`, `cabanis_diagram` | La/10, Y/15, Nb/8 (from ppm) | `La`, `Y`, `Nb` (ppm) | — | [Cabanis–Lecolle](https://github.com/volcanlab/geochem/blob/main/docs/56%20Cabanis-Lecolle%20La-Y-Nb%20diagram.ipynb) |
| Basalt and basaltic andesite tectonic setting (Mullen, 1983) | `mullen`, `mullen_diagram` | 10 × MnO, TiO2, 10 × P2O5 (from wt%) | `MnO`, `TiO2`, `P2O5` (wt%); optional `SiO2` (wt%) | If `SiO2` is supplied, reports but does not exclude samples outside 45–54 wt%. | [Mullen](https://github.com/volcanlab/geochem/blob/main/docs/58%20Mullen%20MnO-TiO2-P2O5%20diagram.ipynb) |
| Cr–Y (Pearce, 1982) | `cr_y`, `cr_y_diagram` | Y, Cr (log ppm) | `Y`, `Cr` (ppm) | — | [Pearce Cr–Y](https://github.com/volcanlab/geochem/blob/main/docs/60%20Pearce%20Cr-Y%20diagram.ipynb) |
| Granite tectonic setting (Harris et al., 1986) | `harris`, `harris_diagram` | Hf, Rb/30, 3 × Ta (from ppm) | `Hf`, `Rb`, `Ta` (ppm) | Distinguishes syn-collisional from late and post-collisional granites. | [Harris](https://github.com/volcanlab/geochem/blob/main/docs/62%20Harris%20Hf-Rb-Ta%20diagram.ipynb) |
| Oceanic vs. continental basalts (Pearce et al., 1975) | `tkp`, `tkp_diagram` | K2O, TiO2, P2O5 (from wt%) | `K2O`, `TiO2`, `P2O5` (wt%) | Not recommended for altered, fractionated or alkaline basalts. | [TiO2–K2O–P2O5](https://github.com/volcanlab/geochem/blob/main/docs/64%20Pearce%20TiO2-K2O-P2O5%20diagram.ipynb) |
| TAKTIP, continental rift vs. plateau volcanics (Chandrasekharam and Parthasarthy, 1978; Rickwood, 1989) | `taktip`, `taktip_diagram` | TiO2/P2O5, K2O/(Na2O + K2O) (weight ratios, not multiplied by 100) | `TiO2`, `P2O5`, `K2O`, `Na2O` (wt%) | For comparison of continental suites, not general tectonic classification. | [TAKTIP](https://github.com/volcanlab/geochem/blob/main/docs/66%20TAKTIP%20diagram.ipynb) |
| Adakites and classical arc rocks (Martin, 1986) | `la_yb`, `la_yb_diagram` | YbN, LaN/YbN (dimensionless; N denotes chondrite normalization) | `La`, `Yb` (ppm) | `opt['normalization']`: `N74` (default: La = 0.329 ppm, Yb = 0.220 ppm), `SM89`, `MS95` or a reference dictionary in ppm; the fields do not change. | [Adakites](https://github.com/volcanlab/geochem/blob/main/docs/36%20Adakite%20diagrams.ipynb) |
| Adakites and classical arc rocks (Defant and Drummond, 1990; redrawn by Martin, 1999) | `sr_y`, `sr_y_diagram` | Y (ppm), Sr/Y (ratio) | `Sr`, `Y` (ppm) | — | [Adakites](https://github.com/volcanlab/geochem/blob/main/docs/36%20Adakite%20diagrams.ipynb) |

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
| Normative An–Ab–Or (Barker, 1979, after O'Connor, 1965) | `barker`, `barker_diagram` | Ab, An, Or (molar % of normative feldspars) | Norm/projection oxides | `opt['quartz_rich']=True` keeps only samples with >10% normative quartz in the cation norm. | [Barker](https://github.com/volcanlab/geochem/blob/main/docs/42%20Barker%20An-Ab-Or%20diagram.ipynb) |
| CMAS projection from olivine (O'Hara, 1968) | `cmas`, `cmas_diagram` | CaSiO3, Al2O3, MgSiO3 (projected wt%) | Norm/projection oxides | `kind='CS-MS-A'` (default). | [CMAS](https://github.com/volcanlab/geochem/blob/main/docs/44%20CMAS%20projection.ipynb) |
| CMAS projection from olivine (O'Hara, 1968) | `cmas`, `cmas_diagram` | CaAl2O4 (Ne equivalent), diopside, SiO2 (projected molar proportions) | Norm/projection oxides | `kind='Ne-Di-Qz'`. | [CMAS](https://github.com/volcanlab/geochem/blob/main/docs/44%20CMAS%20projection.ipynb) |
| Normative basalt tetrahedron (Yoder and Tilley, 1962) | `yoder_tilley`, `yoder_tilley_diagram` | Ne = ne + lc + kp + 0.542(ab + an), Di = di, Ol = ol + 0.701 hy, Qz = Q + 0.458(ab + an) + 0.299 hy (from norm wt%) | Norm/projection oxides | `kind='3D'` (default); supply a 3D `ax` if reusing an axis. | [Yoder–Tilley](https://github.com/volcanlab/geochem/blob/main/docs/46%20Yoder-Tilley%20tetrahedron.ipynb) |
| Unfolded basalt tetrahedron (Thompson, 1984, after Yoder and Tilley, 1962) | `yoder_tilley`, `yoder_tilley_diagram` | Ne–Ol–Di, Ol–Di–Hy and Di–Hy–Q (proportions from norm wt%; Ne = ne + lc + kp) | Norm/projection oxides | `kind='2D'`; samples are assigned to one of the three triangles. | [Yoder–Tilley](https://github.com/volcanlab/geochem/blob/main/docs/46%20Yoder-Tilley%20tetrahedron.ipynb) |
| Normative Q–Ab–Or (granite system; Tuttle and Bowen, 1958, and others) | `qz_ab_or`, `qz_ab_or_diagram` | Ab, Q, Or (from norm wt%) | Norm/projection oxides | `fmt['minima']`: `H2O`, `dry` (both drawn by default), `An`, `F` or `None` for no reference points. `opt['granitic']=True` requires ab + or + Q >80 wt% of the norm. | [Q–Ab–Or](https://github.com/volcanlab/geochem/blob/main/docs/48%20Q-Ab-Or%20diagrams.ipynb) |
| Normative Q'(F')–ANOR (Streckeisen and Le Maitre, 1979) | `streckeisen_lemaitre`, `streckeisen_lemaitre_diagram` | ANOR = 100 An/(Or + An); Q' = 100 Q/(Q + Or + Ab + An) above zero, or −F' below, where F' = 100 (Ne + Lc + Kp)/(Ne + Lc + Kp + Or + Ab + An) (cation-norm proportions, %) | Norm/projection oxides | `fmt['grid']` is off by default. | [Q'(F')–ANOR](https://github.com/volcanlab/geochem/blob/main/docs/48%20Q-Ab-Or%20diagrams.ipynb) |

### General-purpose plots and ternary building blocks

| Diagram | Function(s) | Axes or vertices | DataFrame columns | Variants and options | Notebook |
|---|---|---|---|---|---|
| Harker variation diagrams | `harker` | `x_col` (default SiO2, wt%), one panel per `y_cols` entry (default: other available major oxides, wt%) | `x_col` and selected `y_cols`; at least one y variable | Returns a figure; grouped plots use a shared legend (`legend_loc`, `legend_bbox_to_anchor`, `legend_ncol` in `fmt`). | [Harker](https://github.com/volcanlab/geochem/blob/main/docs/12%20Harker%20diagram.ipynb) |
| Generic X–Y scatter plot | `scatter` | `x_col`, `y_col` (defaults `X`, `Y`; units depend on the data) | `x_col`, `y_col` | `fmt['grid']` and `opt['report']` are on by default. | [Harker and scatter](https://github.com/volcanlab/geochem/blob/main/docs/12%20Harker%20diagram.ipynb) |
| Normalized spider plot (Sun and McDonough, 1989, reference values) | `spider` | Ordered `elements`; sample/reference on a log scale (dimensionless, with concentrations in matching units, typically ppm) | Selected `elements` with reference values; only usable columns are normalized | `norm`: `chondrite` (default), `mantle`, `nmorb`, `oib`. `fmt['mode']`: `samples` (default), `area` (minimum to maximum of each group) or `both`. By default, ignores zero and negative values, omits empty elements and joins gaps with dashed lines; `opt['as_reported']=True` turns all of this off. See [the options](#spider-diagram-options). | [Spider](https://github.com/volcanlab/geochem/blob/main/docs/14%20Spider%20diagram.ipynb), [OIB](https://github.com/volcanlab/geochem/blob/main/docs/38%20OIB%20spider%20diagram.ipynb) |
| Spider plot of prepared values | `spiderplot` | Ordered `elements`; supplied values on a log scale (e.g., ppm or normalized ratios) | Selected `elements` to plot | No normalization. Same [options](#spider-diagram-options) as `spider`. Several calls can share an `ax`. | [Spider](https://github.com/volcanlab/geochem/blob/main/docs/14%20Spider%20diagram.ipynb) |
| Generic ternary | `ternary` | Three user-selected components in compatible units (e.g., all wt% or all ppm), closed to their sum | The three named `columns` | `opt['factors']` multiplies the vertices before closure (default `(1, 1, 1)`); `fmt['verts']` sets labels; `fmt['triangle']=False` overlays on existing axes. | [Ternary](https://github.com/volcanlab/geochem/blob/main/docs/28%20Ternary%20diagram.ipynb) |
| Empty ternary frame | `triangle` | Three user-labeled vertices | None (no sample data) | `fmt['verts']` defaults to `('X', 'Y', 'Z')`; `None` hides labels. | [Ternary](https://github.com/volcanlab/geochem/blob/main/docs/28%20Ternary%20diagram.ipynb) |
| Points on a ternary plot | `tridata` | `x`, `y`, `z` in compatible units, plotted as proportions | None (three arrays) | Draws points without a frame; `fmt['fmt_str']` or `fmt['fmt_plt']` styles them. | [AFM](https://github.com/volcanlab/geochem/blob/main/docs/10%20AFM%20diagram.ipynb) |
| Ternary boundary lines | `triangle_boundary` | Triplets of vertex proportions in `points` (after any factors) | None (two or more triplets) | Repeat the first triplet to close a field; a new triangle is created if no `ax` is given. | [Ternary](https://github.com/volcanlab/geochem/blob/main/docs/28%20Ternary%20diagram.ipynb) |
| Ternary constant-component lines | `triangle_lineplot` | `icomp` selects the opposite vertex (0, 1 or 2); `perc` specifies fractions (0–1) | None (fractions or an array of fractions) | `dl` sets resolution; `returnline=True` returns coordinates instead of drawing. | [Ternary](https://github.com/volcanlab/geochem/blob/main/docs/28%20Ternary%20diagram.ipynb) |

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
limit, and removes the spaces. The options below do not undo these changes.

Each adjustment has its own key in `opt`:

| Option | Default | What it does |
|---|---|---|
| `drop_nonpositive` | `True` | Takes zero and negative values as missing: a logarithmic axis cannot show them. |
| `drop_empty` | `True` | Leaves out of the axis the elements without any valid value. Their neighbors become contiguous. |
| `bridge_gaps` | `True` | Joins the values at both sides of a gap with a **dashed** line (dotted if the line of the user is not solid). Solid lines join only contiguous elements with a value. |
| `max_gap` | `None` | Maximum number of consecutive missing elements that `bridge_gaps` joins. `None` joins all the gaps; `2` leaves open those of three or more elements; `0` leaves all of them open. Elements left out by `drop_empty` do not count. |
| `calc_from_oxides` | `False` | Calculates K, Ti and P (ppm) from `K2O`, `TiO2` and `P2O5` (wt%), only where there is no valid measured value (a zero discarded by `drop_nonpositive` is not valid), and draws them with **hollow** markers. The factors are 8302, 5995 and 4364. These estimates can be unrealistic. In `spiderplot`, use it only with data in ppm. |
| `dropna` | `False` | Plots only the samples with a value for every element left on the axis. |
| `as_reported` | `False` | Turns off all the options above, even if they are given: the values of the table are plotted without changes, except the infinite ones. |
| `report` | `True` | Prints what was done. |

Infinite values are always taken as missing. `fmt['note']=False` removes the note under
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

Useful column-name helpers:

```python
import geochem as gc

gc.getnames_major()
gc.getnames_trace()
gc.getnames_REE()
gc.getnames_all()
```

## High-Level And Low-Level Workflows

The package is intended to support both quick analysis and custom figure
construction.

High-level functions do common tasks in one call:

```python
gc.preproc(df)
gc.TAS(df)
gc.AFM(df)
gc.spider(df, elements=gc.getnames_trace())
gc.harker(df)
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

## Documentation

Tutorial notebooks live in `docs/`. The [notebook index](https://github.com/volcanlab/geochem/blob/main/docs/00%20Index.ipynb) shows
all of them with example plots. Start with [loading data](https://github.com/volcanlab/geochem/blob/main/docs/04%20load%20data.ipynb),
[preprocessing](https://github.com/volcanlab/geochem/blob/main/docs/06%20preprocessing.ipynb) or the [CIPW norm](https://github.com/volcanlab/geochem/blob/main/docs/40%20CIPW%20norm.ipynb).
See [Available Diagrams](#available-diagrams) for plotting tutorials.
The notebooks are being revised to replace local `sys.path` hacks with normal
package installation.

Example datasets are also included in `docs/`. `docs/data_example.csv` and
`docs/datos_ejemplo.xlsx` have the same table of Andean volcanic rocks. They were corrected
in place according to Table 2 of Ruprecht et al. (2012,
[doi:10.1093/petrology/egs002](https://doi.org/10.1093/petrology/egs002)): the trace elements
of ten rows were one column to the left, and four values of U were missing.
[docs/DATA_SOURCES.md](https://github.com/volcanlab/geochem/blob/main/docs/DATA_SOURCES.md) lists the sources, the corrections and the rows
that have not been checked. The previous versions are in the Git history.
The Gard, Hasterok and Halpin (2019) compilation, v1.1.0
([doi:10.5281/zenodo.3359791](https://doi.org/10.5281/zenodo.3359791)), is published
under CC BY 4.0. `docs/adakite_example.csv`, `docs/taktip_basalt_example.csv` and
27 rows of `docs/basalt_example.csv` come from [GEOROC](https://georoc.eu/georoc/cite.asp)
via that compilation and are distributed under
[CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/), with credit to
GEOROC, Gard et al. and the original studies. The other basalt rows come from
Gard et al. and Stracke et al. (2022) and remain under CC BY 4.0. See
[DATA_SOURCES.md](https://github.com/volcanlab/geochem/blob/main/docs/DATA_SOURCES.md#basalt_examplecsv)
for the row identifiers and corrections.
`docs/plutonic_example.csv` also has one row (`kg-30`) shared with GEOROC;
that row is distributed under CC BY-SA 4.0 with the same attribution practice.
Its other rows and the `docs/granite_example.csv`, `docs/granite_hf_example.csv`
and `docs/greenstone_example.csv` tables come from Gard et al. (2019).
Sources and licenses of the diagram boundaries and example data are listed in
[docs/THIRD_PARTY.md](https://github.com/volcanlab/geochem/blob/main/docs/THIRD_PARTY.md).
The MIT License covers the code, not the example data.

## Package Structure

```text
geochem/
  parameters.py      Standard names and reference values
  preproc.py         DataFrame preprocessing pipeline
  utils.py           Closure, FeOT and cation utilities
  norms.py           CIPW norm and division of total iron
  plt/               Plotting functions and diagrams
  coda/              Compositional data analysis utilities
docs/                Tutorial notebooks and example data
```

## Citation

If you use this software, cite the version you used. For version 0.8.0:

> Palma, J. L. (2026). *geochem* (Version 0.8.0) [Software]. Zenodo.
> [doi:10.5281/zenodo.25668594](https://doi.org/10.5281/zenodo.25668594)

Machine-readable citation metadata are in `CITATION.cff`. The DOI above identifies
version 0.8.0; [10.5281/zenodo.25668593](https://doi.org/10.5281/zenodo.25668593)
always points to the latest version.

## Author

José Luis Palma, PhD.   
Department of Earth Sciences. 
University of Concepción. Chile.  
jose at udec.cl.
