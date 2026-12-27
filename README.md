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

- Preprocessing of geochemical tables: column names, text to numbers, values such as
  `<0.5` (half of the detection limit), and `FeOT` from `FeO` and `Fe2O3`.
- Closure to 100 wt%, molar proportions and cation percentages.
- CIPW norm, with several options to divide total iron into FeO and Fe2O3.
- [Geochemical diagrams](#diagrams) made with Matplotlib, and low-level functions to
  build custom figures.
- Compositional data analysis in `geochem.coda`.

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

## Quick Start

Download [data_example.csv](https://github.com/volcanlab/geochem/blob/main/docs/data/data_example.csv) and save it
in your working directory before running this example.

```python
import pandas as pd
import geochem
import geochem.plt as gc

df = pd.read_csv("data_example.csv")
gc.preproc(df)

# Classification and magmatic series, with a color for each volcano
gc.TAS(df, fmt={"groupby": "Source"})
gc.AFM(df, fmt={"groupby": "Source"})

# Trace elements normalized to the primitive mantle
gc.spider(df, elements=gc.getnames_trace(), norm="mantle", fmt={"groupby": "Source"})

# CIPW norm. These data have total iron only, so choose how to divide it
norm = geochem.cipw(df, iron="lemaitre_volcanic")
```

The functions print messages about the samples that they do not plot and the
adjustments that they make. The guide has [more examples](https://github.com/volcanlab/geochem/blob/main/docs/README.md#examples).

## Diagrams

- **Classification and magmatic series**: TAS, AFM, K2O–SiO2, Miyashiro, Jensen, Shand
  and R1–R2.
- **Altered volcanic rocks**: Winchester–Floyd.
- **Tectonic setting and adakites**: Pearce, Pearce–Cann, Wood, Meschede, Shervais,
  Cabanis–Lecolle, Mullen, Harris, TAKTIP, La/Yb and Sr/Y, among others.
- **Normative diagrams and projections**: Barker, CMAS, Yoder–Tilley, Q–Ab–Or and
  Streckeisen–Le Maitre.
- **General plots**: Harker, X–Y, spider and ternary diagrams.

The [list of diagrams](https://github.com/volcanlab/geochem/blob/main/docs/README.md#available-diagrams)
has the functions, the columns that they need, their options and their references. The
[notebook index](https://github.com/volcanlab/geochem/blob/main/docs/00%20Index.ipynb) shows an example of each plot.

## Learn More

- [Guide](https://github.com/volcanlab/geochem/blob/main/docs/README.md): diagrams,
  [spider options](https://github.com/volcanlab/geochem/blob/main/docs/README.md#spider-diagram-options),
  [data model](https://github.com/volcanlab/geochem/blob/main/docs/README.md#data-model),
  [custom figures](https://github.com/volcanlab/geochem/blob/main/docs/README.md#high-level-and-low-level-workflows)
  and package structure.
- [Notebook index](https://github.com/volcanlab/geochem/blob/main/docs/00%20Index.ipynb): all the tutorials. Start with
  [loading data](https://github.com/volcanlab/geochem/blob/main/docs/04%20load%20data.ipynb),
  [preprocessing](https://github.com/volcanlab/geochem/blob/main/docs/06%20preprocessing.ipynb) or the
  [CIPW norm](https://github.com/volcanlab/geochem/blob/main/docs/40%20CIPW%20norm.ipynb).
- [Example data](https://github.com/volcanlab/geochem/tree/main/docs/data), with their
  [sources and corrections](https://github.com/volcanlab/geochem/blob/main/docs/data/DATA_SOURCES.md).
- [Agent Skill](https://github.com/volcanlab/geochem/tree/main/skills) for AI assistants.
- [Changelog](https://github.com/volcanlab/geochem/blob/main/CHANGELOG.md).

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

## Citation

If you use this software, cite the version you used. For version 0.8.1:

> Palma, J. L. (2026). *geochem* (Version 0.8.1) [Software]. Zenodo.
> [doi:10.5281/zenodo.25668593](https://doi.org/10.5281/zenodo.25668593)

Machine-readable citation metadata are in
[CITATION.cff](https://github.com/volcanlab/geochem/blob/main/CITATION.cff).
The DOI above represents all versions and always points to the latest one. Each version
also has its own DOI, listed on that Zenodo page; for example,
[10.5281/zenodo.25668594](https://doi.org/10.5281/zenodo.25668594) is version 0.8.0.

## Author

José Luis Palma, PhD.   
Department of Earth Sciences. 
University of Concepción. Chile.  
jose at udec.cl.

## License

The code has the [MIT License](https://github.com/volcanlab/geochem/blob/main/LICENSE). The example data
keep their own licenses: see
[Third-Party Sources](https://github.com/volcanlab/geochem/blob/main/docs/data/THIRD_PARTY.md).
