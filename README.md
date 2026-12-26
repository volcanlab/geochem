# geochem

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
- Matplotlib-based geochemical diagrams:
  - TAS diagram, with the fields of Le Maitre et al. (1989) or Cox et al. (1979),
    the latter for volcanic or plutonic rocks;
  - AFM ternary diagram;
  - generic ternary diagram of any three components, with optional factors;
  - K2O-SiO2 diagram;
  - FeO*/MgO-SiO2 diagram (Miyashiro, 1974);
  - Al-(Fe+Ti)-Mg cation plot (Jensen, 1976);
  - Shand diagram of alumina saturation (A/CNK-A/NK);
  - R1-R2 diagram (De la Roche et al., 1980) for volcanic or plutonic rocks;
  - tectonic setting of granites (Pearce et al., 1984): Nb-Y, Ta-Yb, Rb-(Y+Nb) and
    Rb-(Yb+Ta);
  - classification of altered volcanic rocks (Winchester and Floyd, 1977):
    Zr/TiO2-Nb/Y, SiO2-Nb/Y and SiO2-Zr/TiO2;
  - tectonic setting of basalts (Pearce and Cann, 1973): Ti-Zr-Y, Ti-Zr-Sr and
    Ti-Zr;
  - tectonic setting of volcanic rocks (Wood, 1980): Th-Hf-Ta, or Th-Zr-Nb if there are
    no reliable analyses of Hf and Ta;
  - tectonic setting of basalts (Meschede, 1986): Zr/4-2Nb-Y;
  - tectonic setting of basalts (Shervais, 1982): Ti-V;
  - tectonic setting of basalts (Cabanis and Lecolle, 1989): La/10-Y/15-Nb/8;
  - tectonic setting of basalts and basaltic andesites (Mullen, 1983):
    MnO*10-TiO2-P2O5*10;
  - tectonic setting of basalts (Pearce, 1982): Cr-Y;
  - tectonic setting of granites, with two fields of collisional granites (Harris et
    al., 1986): Hf-Rb/30-Ta*3;
  - oceanic vs. continental basalts (Pearce et al., 1975): TiO2-K2O-P2O5
    (`tkp_diagram` and `tkp`); not recommended for altered, fractionated or alkaline
    basalts;
  - continental rift vs. plateau volcanic rocks (Chandrasekharam and Parthasarthy,
    1978; Rickwood, 1989, fig. 7): TAKTIP, K2O/(Na2O+K2O) vs. TiO2/P2O5
    (`taktip_diagram` and `taktip`);
  - adakites and classical arc rocks: (La/Yb)N-YbN (Martin, 1986) and Sr/Y-Y (Defant
    and Drummond, 1990);
  - normative An-Ab-Or diagram of granitoids (Barker, 1979, after O'Connor, 1965);
  - CMAS projections from olivine (O'Hara, 1968), onto CS-MS-A or Ne-Di-Qz;
  - normative basalt tetrahedron Ne-Di-Ol-Qz (Yoder and Tilley, 1962), in 3D or as the
    three triangles of Thompson (1984), with the type of each basalt;
  - normative Q-Ab-Or diagram (granite system), with the experimental minima of Tuttle
    and Bowen (1958) and others;
  - normative Q'(F')-ANOR classification (Streckeisen and Le Maitre, 1979);
  - spider diagrams, normalized to the C1 chondrite, primitive mantle, N-MORB or OIB
    of Sun and McDonough (1989);
  - Harker diagrams;
  - generic scatter plots.
- Low-level plotting helpers for building customized figures.
- Compositional data analysis utilities in `geochem.coda`.

## Installation

The simplest installation method is:

```bash
python -m pip install git+https://github.com/volcanlab/geochem.git
```

If you are using conda, activate your environment first:

```bash
conda activate my_env
python -m pip install git+https://github.com/volcanlab/geochem.git
```

With [uv](https://docs.astral.sh/uv/), you can instead add `geochem` to your own
project:

```bash
uv init        # only if the folder is not a uv project yet
uv add git+https://github.com/volcanlab/geochem.git
```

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

# Adakites. La and Yb are normalized to the chondrite of Nakamura (1974), as the
# fields are; "SM89", "MS95" or a dictionary with other values can be used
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

Tutorial notebooks live in `docs/`. They demonstrate loading data,
preprocessing, TAS diagrams (Le Maitre and Cox), AFM diagrams, generic ternary
diagrams, K2O-SiO2 diagrams, FeO*/MgO-SiO2 (Miyashiro) diagrams, Jensen cation
plots, Shand (A/CNK-A/NK) diagrams, R1-R2 (De la Roche) diagrams, granite
diagrams of Pearce et al. (1984), diagrams of Winchester and Floyd (1977), basalt
diagrams of Pearce and Cann (1973), the Th-Hf-Ta diagram of Wood (1980), the
Zr-Nb-Y diagram of Meschede (1986), the Ti-V diagram of Shervais (1982), the
La-Y-Nb diagram of Cabanis and Lecolle (1989), the MnO-TiO2-P2O5 diagram of
Mullen (1983), the Cr-Y diagram of Pearce (1982), the
Hf-Rb-Ta diagram of Harris et al. (1986), the
[TiO2-K2O-P2O5 diagram of Pearce et al. (1975)](docs/64%20Pearce%20TiO2-K2O-P2O5%20diagram.ipynb),
the [TAKTIP diagram](docs/66%20TAKTIP%20diagram.ipynb), adakite
diagrams ((La/Yb)N-YbN and Sr/Y-Y), spider
diagrams (with a separate notebook for the OIB normalization), the CIPW norm, the
normative An-Ab-Or diagram of Barker (1979), CMAS projections, the basalt tetrahedron of
Yoder and Tilley (1962), the normative Q-Ab-Or and Q'(F')-ANOR diagrams, and custom
plotting workflows.
The notebooks are being revised to replace local `sys.path` hacks with normal
package installation.

Example datasets are also included in `docs/`. `docs/plutonic_example.csv`,
`docs/granite_example.csv`, `docs/granite_hf_example.csv` and
`docs/adakite_example.csv` are selections from the
compilation of Gard et al. (2019,
[doi:10.5281/zenodo.3359791](https://doi.org/10.5281/zenodo.3359791)), distributed
under CC BY 4.0. `docs/basalt_example_v2.csv` has basalts from that compilation and from
Stracke et al. (2022, [doi:10.5880/digis.e.2024.008](https://doi.org/10.5880/digis.e.2024.008)),
also under CC BY 4.0. It corrects errors of `docs/basalt_example.csv`, described in the
notebook of the Pearce and Cann diagrams. `docs/taktip_basalt_example.csv` is a separate
CC BY 4.0 selection from Gard et al. (2019) with Afar rift and Columbia River flood
basalts; see the TAKTIP notebook for sample selection and original study references.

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

## Author

José Luis Palma, PhD.   
Department of Earth Sciences. 
University of Concepción. Chile.  
jose at udec.cl. 
