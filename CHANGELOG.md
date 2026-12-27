# Changelog

## 0.8.2

Corrections of `geochem.coda` and of the preprocessing. The diagrams and the CIPW norm do
not change. **If you used `coda.closure`, `coda.alr`, `coda.clr` or `coda.power` with a
DataFrame or a list of lists in a previous version, repeat the calculation: the results
were wrong.** The results with 2D NumPy arrays of two or more samples and positive values
were correct, and they are the same now.

### Fixed

- `coda.closure`, `alr` and `clr` joined all the samples of a DataFrame or a list of lists
  in one composition, and `power` used the total of the whole table, without an error.
  `centrec` and `pertur` failed. All of them now work sample by sample, and with a
  DataFrame they return a DataFrame with its index and its columns.
- `coda` accepted values that are not compositions and gave numbers that look valid: two
  negative values in `alr` or `pertur`, infinite values, missing values in `power` with
  `p=0`, masked values, and a `c2` of only one component in `pertur`.
- `coda` does not overflow with extreme values: `alr` and `clr` use differences of
  logarithms, and `closure`, `pertur` and `power` scale the values before.
- The documentation of `coda.pertur` said that the total is that of `c2`. It is that of
  each sample of `c1`, as before.
- `preproc` lost text such as `52,3`, `1,234`, `>5` or `n.d.` without saying it. It now
  prints, for each column, how many values become missing, with some examples. Numbers with
  commas are not converted, since they can be decimals or thousands.
- `preproc` took a value of iron that it could not read as zero: with `FeO` = 6 and
  `Fe2O3` = `3,2`, `FeOT` was 6. It now raises a `ValueError` before any change if `FeOT`
  would have to be calculated in such a sample. Texts without a measurement (`n.d.`, `-`,
  `<LOD`, empty) are still missing values, and samples with a valid `FeOT` keep it.
- `preproc` lost the integers of NumPy and the `Decimal` numbers in columns with mixed
  types, the text `<x` in categorical columns, and limits such as `<1e-3`.
- `preproc` converted dates to very large numbers, and booleans to 0 and 1. A cell that a
  spreadsheet changed to a date is now missing, and it is reported.
- `preproc` read the texts `1_000` as 1000, and `inf` or `1e400` as infinite. They are now
  missing, and they are reported.
- Two columns with the same component, such as `SiO2` and `SiO2 ` (with a space), gave an
  `AttributeError` after changing the names. They now raise a `ValueError` before any change.
- `calculate_FeOT`, also through `preproc_calculate_feot`, and the functions of
  `coda` with a list reject booleans and dates, which were read as numbers. Durations of
  NumPy (`timedelta64`), which NumPy counts as integers, are not numbers either.
- `preproc_strip_whitespace` does not use `inplace`, which pandas 3.1 deprecated.

### Changed

These changes can affect code that uses `geochem.coda`:

- The result has the same dimensions as the data. With one composition (1D), `clr` and
  `alr` return a 1D array, not one of shape (1, D). With a 2D array of one row, `closure`,
  `pertur`, `power`, `clr` and `alr` return one row, not a 1D array.
- Values that are not valid raise a `ValueError` that says where they are: negative or
  infinite values; samples whose total is zero; zeros in `clr`, `alr`, `geom`, `centrec`,
  and in `power` if `p` is not positive; values that are not numeric (text, also numbers
  written as text, dates, booleans); repeated components; and a `k` that is not positive.
  Before, they gave NaN, infinite or wrong numbers. Missing values still give NaN.
- With a Series, `closure`, `pertur`, `power`, `clr` and `alr` return a Series with its
  labels, not an array.
- `coda.geom` raises a `ValueError` with a table: it mixed all the components. Use
  `centrec`.
- `coda.pertur` matches the components by name if `c1` and `c2` have names (DataFrame or
  Series). As `c2`, a DataFrame must have only one row.
- `coda.alr` accepts the name of the denominator with a DataFrame or a Series:
  `alr(df, "SiO2")`.
- `coda.centrec` prints a warning if the samples have different totals. The center has the
  total of the first one, as before.
- `preproc` converts the columns of type `Float64` of pandas to NumPy `float64`.

## 0.8.1

The functions of the package do not change: this release updates the repository,
the documentation and the metadata.

### Added

- An [Agent Skill](https://github.com/volcanlab/geochem/tree/main/skills) in `skills/`,
  to use geochem with AI assistants. It is not included in the PyPI package.
- The Zenodo DOI in the README and in `CITATION.cff`.
- `docs/README.md`, a guide with the list of diagrams, the options of the spider
  diagrams, the data model, more examples, and the sources of the example data.

### Changed

- The example tables, `DATA_SOURCES.md` and `THIRD_PARTY.md` moved from `docs/` to
  `docs/data/`. Their data are the same. The notebooks read them from the new folder;
  update the path if your own code reads them from `docs/`.
- The main README is shorter. The details are now in `docs/README.md`.
- The Zenodo description states that the MIT License covers the source code only, and
  that the example data keep their own licenses.

### Removed

- The script `docs/digitize_boundaries.py`, with the author's measurements of some
  boundaries. The boundaries of the package do not change, and `THIRD_PARTY.md` still
  lists the figures used and their licenses.

## 0.8.0

This is the first tagged release. The notes summarize changes since the initial
package setup.

### Added

- CIPW norm and FeOT partitioning, plus molar and cation proportions.
- Rock classification and magmatic-series plots: K2O–SiO2, Miyashiro, Cox TAS
  fields for volcanic and plutonic rocks, Jensen, Shand, and R1–R2.
- Generic ternary plots and normative diagrams: Barker An–Ab–Or, CMAS olivine
  projections, Yoder–Tilley basalt tetrahedron, Q–Ab–Or and
  Streckeisen–Le Maitre classification.
- Tectonic discrimination and adakite diagrams, including Winchester–Floyd,
  Pearce, Pearce–Cann, Wood, Meschede, Shervais, Cabanis–Lecolle, Mullen,
  Cr–Y, Harris, and TAKTIP.
- OIB normalization, configurable gap bridging, group colors, and area modes
  for spider plots.
- Tutorial notebooks and an illustrated notebook index on GitHub.
- PyPI distribution metadata and a Trusted Publishing workflow, an optional
  Excel extra, and citation metadata for GitHub and Zenodo.

### Changed

- Major-oxide plots apply the 7 + 3 closure rule: require seven major oxides
  and include TiO2, MnO and P2O5 when available.
- Spider plots report data adjustments and can plot values as reported.
- Package metadata declares Python 3.9 or newer.

### Fixed

- Made plotting group colors stable and improved input validation.
- Corrected example volcanic-rock data and Mg numbers in the basalt example.
- Boundaries of the adakite, Winchester–Floyd and R1–R2 diagrams were digitized
  again from published figures; samples near a boundary can change field.
- Replaced the example analyses of the Jensen notebook with openly licensed data.
