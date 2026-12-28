# geochem

[![PyPI](https://img.shields.io/pypi/v/geochem)](https://pypi.org/project/geochem/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25668593.svg)](https://doi.org/10.5281/zenodo.25668593)

`geochem` is a small Python package for exploring, preprocessing, plotting, and
analyzing geochemical data. It is designed for notebook-based work with
volcanic and igneous rocks, and with water analyses, while still exposing
reusable functions for custom figures and workflows.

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
- Water analyses: charge balance, facies, geothermometers and diagrams.

## Use geochem With an AI Assistant

The [Agent Skill](https://github.com/volcanlab/geochem/tree/main/skills/geochem) teaches
assistants to choose, plot and customize `geochem` diagrams. It is not included on PyPI.
Paste this into a local assistant with terminal and file access (e.g. OpenAI Codex CLI,
Claude Code or Gemini CLI):

> Install `geochem` from PyPI in my project with `python -m pip install geochem`
> in its virtual environment, or `uv add geochem` for a uv project. Copy
> the full `skills/geochem` folder from `main` at
> https://github.com/volcanlab/geochem into your documented project skill directory.
> Confirm the real environment and destination first; never guess paths or replace
> anything without asking. Import `geochem` to report its version, and verify that
> `geochem/SKILL.md` exists in the destination. If you can't run this locally, give me
> the commands instead and say what you couldn't verify.

ChatGPT and other web chats don't install into your local Python environment. See
[the skill guide](https://github.com/volcanlab/geochem/blob/main/skills/README.md)
for manual installation and options for web chats.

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
- **Water analyses**: Piper, Stiff, Cl–SO4–HCO3, Cl–Li–B and Na–K–Mg, with the K–Na
  and K–Mg geothermometers.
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

If you use this software, cite the version you used. For version 0.9.1.5:

> Palma, J. L. (2026). *geochem* (Version 0.9.1.5) [Software]. Zenodo.
> [doi:10.5281/zenodo.25723361](https://doi.org/10.5281/zenodo.25723361)

Machine-readable citation metadata are in
[CITATION.cff](https://github.com/volcanlab/geochem/blob/main/CITATION.cff).
The DOI above identifies version 0.9.1.5;
[10.5281/zenodo.25668593](https://doi.org/10.5281/zenodo.25668593) represents all
versions and always points to the latest one.

## Author

José Luis Palma, PhD.   
Department of Earth Sciences. 
University of Concepción. Chile.  
jose at udec.cl.

## License

The code has the [MIT License](https://github.com/volcanlab/geochem/blob/main/LICENSE). The example data
keep their own licenses: see
[Third-Party Sources](https://github.com/volcanlab/geochem/blob/main/docs/data/THIRD_PARTY.md).
