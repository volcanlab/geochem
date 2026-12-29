# Changelog

## 0.9.2

### Added

- `geochem.plt.catalog()` describes the 35 high-level table diagrams, their input rules,
  references and options as independent JSON-compatible dictionaries (schema 1.0).
- `geochem.plt.collect_messages()` optionally records diagnostic codes and sample positions
  without redirecting output or changing plot return values. Harker reports each panel.

**Behavior change: the diagrams plot samples that they left out before.** The figures of tables
with samples without a group, or without some of the major oxides, can have more points.

### Changed

- Every diagram with `fmt["groupby"]`: the samples without a group (a missing value or a blank
  text) are plotted in the group `Others`, in gray and at the end of the legend, and one message
  counts them. If the column already has a group `Others`, they are added to it. The other groups
  keep their relative order, but their colors may change if the table had groups with blank names:
  those names no longer take a color from the palette. The table is not modified. In 0.9.1.6, samples
  with a missing group were not plotted, in `scatter` and `harker` without a message, and blank text
  was one more group. In `spider`, `Others` is also a valid key of `mode` and `colors`.
- `TAS`, `K2O_SiO2`, `miyashiro` and `winchester_floyd` (SiO2) with `closure`: a sample that cannot
  be normalized to 100 wt%, because it lacks Al2O3, FeOT, MgO, CaO, Na2O or K2O, is plotted with
  its original values if it has those of the axes. A warning says how many samples and which
  oxides they lack. It was not plotted in 0.9.1.6, so a table without iron gave an empty figure
  after `preproc`, which creates an empty `FeOT`. Samples with only zeros are still left out.
  `R1R2` does not change, since it needs all these oxides for its axes.

### Fixed

- `TAS` extends the Le Maitre axes when needed to show all plottable samples, without
  extending the classification fields or changing the limits when all samples fit.
- `spider` and `spiderplot` no longer recommend `as_reported=True` just because samples
  belong to `Others`.
- `preproc` converts fluorine (`F`), which is now in `getnames_all()`: `<x` becomes x/2, and
  negative values are missing, as in the other elements. `spider` could not plot a column `F` with
  text, and recommended `preproc`, which did not convert it.
- `calculate_FeOT`, also through `preproc`, warns too when the table does not have the column of
  one of the two iron oxides: `FeOT` was calculated from `FeO` or `Fe2O3` alone, without a message.
  It is too low if that oxide is not the total iron. The numbers do not change, and neither do the
  values of `FeOT` in the table, which are not counted. `collect_messages()` records it as
  `single_oxide`.
- Every diagram with `fmt["groupby"]`: the groups whose name starts with `_` are in the legend, with
  their name. Matplotlib leaves out these labels, so the samples were plotted without identifying
  them, and without a message. The table, the colors and the order do not change. The label of the
  artists of these groups has now a space before (`" _A"`), so that `ax.legend()` shows them too.
- `collect_messages()` with `spider` and `spiderplot`: the reasons of each excluded sample are the
  real ones (`impossible_values`, `zero_removed`), also of the oxide used to estimate an element, and
  not always `missing_value`.

## 0.9.1.6

### Added

- `harker(data, x_col="Mg#")` (or `"#Mg"`) calculates Mg# from `MgO` and `FeOT` when the
  table does not have it: 100 MgO / (MgO + FeO) in moles, with all the iron as Fe2+ by
  default (`opt={"fe2_fraction": 1.0}`). The table is not modified.

## 0.9.1.5

**Behavior change: the functions of `geochem.coda` always leave out the loss on ignition
(`LOI`). The results of tables with a positive `LOI` are different from those of 0.9.1.**

### Changed

- `geochem.coda` (`closure`, `clr`, `alr`, `centrec`, `pertur`, `power`, `geom`): a component
  labeled `LOI`, in a DataFrame or a Series, is not part of the composition, whatever its
  value is (positive, negative, zero or missing), so all the samples use the same components.
  `LOI` is NaN in the result, the others are calculated as if it did not exist, and there is
  one warning per call. In 0.9.1, a positive `LOI` was one more component: it changed the sums,
  the geometric means of `clr` and the totals; a negative one raised a `ValueError`. Now:
  - `alr` raises a `ValueError` if `LOI` is the denominator. Positions still count it;
  - a table with only `LOI`, or a sample whose other components are all zero, raises a
    `ValueError`;
  - arrays and lists do not have names: remove `LOI` from them before.

  `geochem.closure` is a different function: a positive `LOI` is still in its sum.

### Fixed

- Functions with a `report` option now print the warning about negative and infinite
  concentrations once per call, even with `report=False`. Other messages controlled by
  `report` stay quiet.
- `geochem.closure` does not raise a `ValueError` with a negative loss on ignition (`LOI`). It
  can be real, but it is not a component of the composition: it is left out of the sum, and
  one warning explains it. A positive `LOI` is used as before.
- `split_FeOT`, `cipw` and the diagrams that use them do not raise a `ValueError` if the
  Fe2O3/FeO ratio of a sample is negative or infinite: it is missing, with a warning. Only
  one ratio for all the samples must still be valid.

## 0.9.1

**Behavior change: negative and infinite concentrations now become missing values
(NaN), with a warning.** In 0.9.0 the rules varied by function. Check results if your
data contain negative values or sentinels such as `-9999`; values that can legitimately
be negative (such as Eh) are not concentrations.

### Added

- Láscar spring examples in all three thermal-water ternary tutorials, including a
  magnified Mg corner and calculated maturity indices in the Na-K-Mg tutorial.
- An example comparing published Mg values for Broadlands 11 (Ibrahim, 2017;
  Giggenbach, 1988), with the source data and units documented.
- `fmt={"isotherms": True}` optionally draws K-Na and K-Mg isotherms in `na_k_mg`
  and `na_k_mg_diagram`. The default figure is unchanged. The equations and maturity
  guideline are now cited directly to Giggenbach (1988).

### Changed

- A concentration (oxide, element, volatile or ion) cannot be negative or infinite. These
  values are taken as missing (NaN), and one warning says in which columns and samples:
  `Warning: negative values in K2O (1), P2O5 (2) taken as missing (NaN). Check the samples
  with index 3, 8.` Then the rules of the missing values apply. The functions change the
  data of the user only as they did before:
  - `preproc` and `preproc_make_numeric_columns` write NaN in the table. They kept the
    values. `X` and `Z` do not change, nor `Y` if there is `X`: they can be coordinates;
  - `calculate_FeOT`: with FeO = 6 and Fe2O3 = -9999, `FeOT` is 6, with the warning about
    using only one oxide, as if Fe2O3 were empty. It was NaN. A negative `FeOT`, which was
    not changed, is now calculated from the oxides, or is NaN;
  - diagrams that normalize to 100 wt% (`TAS`, `K2O_SiO2`, `miyashiro`, `winchester_floyd`,
    `R1R2`): a negative TiO2, MnO or P2O5, such as -0.01, does not leave out the sample. It
    is normalized without that oxide, with a warning (R1 always needs TiO2);
  - `closure`, and all the functions of `geochem.coda`, do not raise a `ValueError`: the
    value is missing. They still do it with a negative loss on ignition (`LOI`), which can
    be real but is not a component;
  - `molar_proportions` and `cation_percent` calculated with the negative values;
  - `cipw`, `split_FeOT`, and the diagrams that use them: `minor_as_zero` also takes as zero
    a negative TiO2, MnO or P2O5, and a negative `FeOT` is replaced by FeO + 0.8998 Fe2O3
    if both exist;
  - `scatter` and `harker` do not plot the negative values of components. Any other variable
    (`LOI`, Eh, isotopic ratios, `Rb/Sr`...) is plotted as before;
  - `spider` and `spiderplot`: negative values are always missing, also with `as_reported`
    or without `drop_nonpositive`, which now is only for zeros. `spider_norm` gives NaN;
  - `tridata` leaves a gap, and `ternary` and `jensen` with `dropna=False` too. `tridata`
    plotted these samples outside the triangle;
  - water analyses: a negative `CO3`, or another optional ion, does not leave out the
    sample. A negative Mg only affects T(K-Mg) in `geothermometers`.
- Infinite values were already missing in most of the functions, but without a message. Now
  they have the same warning.
- The other messages about samples that are not plotted count the negative values as
  missing, and only the zeros apart.

### Fixed

- In the arrays of `yoder_tilley`, an infinite value made zeros of all the values of its
  sample, and the message gave a wrong reason.
- `na_k_mg_diagram`: the names "Full equilibrium" and "Partial equilibrium" do not overlap
  the numbers of the temperatures.

## 0.9.0

Diagrams of water analyses. Corrections of `closure`, `AFM` and the ternary diagrams, and
new warnings. The diagrams of rocks do not change with complete analyses, without negative
values. **If you used `closure` with incomplete analyses, or with negative values, check
the results:** see *Fixed* and *Changed*.

### Added

Water analyses:

- `piper` and `piper_diagram`: diagram of Piper (1944) for water analyses, with the optional
  limits of the hydrochemical facies of Back (1966).
- `stiff`, `stiff_sample` and `stiff_diagram`: diagrams of Stiff (1951), for all the samples
  of a table with a common scale, or for one sample.
- `cl_so4_hco3`, `cl_li_b` and `na_k_mg`, with their templates (`*_diagram`): ternary
  diagrams of thermal waters of Giggenbach (1988, 1991). The names of the types of water of
  the first one are only qualitative, without limits, and can be removed; it warns about
  samples with a pH over 9 and no CO3, where an alkalinity is not the HCO3. `cl_li_b` accepts
  Li and B in ug/L (`opt={"trace_units": "ug/L"}`), and warns if they are larger than Cl. In
  `na_k_mg`, the curves of full equilibrium and of maturity index 2.0 are calculated, and the
  samples with Na, K or Mg equal to zero are not plotted.
- `geothermometers` (K-Na and K-Mg temperatures), `maturity_index` and `na_k_mg_equilibrium`,
  in `geochem` and `geochem.plt`.
- `water_meq`, `ion_balance`, `piper_coordinates` and `piper_facies`, in `geochem` and
  `geochem.plt`: conversion from mg/L to meq/L, charge balance error, and positions and
  facies of the Piper diagram. `parameters.getvalues_ions` has the molar masses and charges.
  A missing ion is never taken as zero, and no sample is removed for its balance unless it
  is requested.

Data and documentation, only in the repository:

- Two example tables of thermal waters: `colca_water_example.csv` (35 samples of Peru, Tyc
  et al., 2022, CC BY 4.0) and `yellowstone_water_example.csv` (121 samples of the U.S.
  Geological Survey, McCleskey et al., 2022, CC0 1.0). `DATA_SOURCES.md` describes their
  origin and changes.
- The notebooks 68 (Piper), 70 (Stiff), 72 (Cl-SO4-HCO3), 74 (Cl-Li-B) and 76 (Na-K-Mg).
- The Agent Skill explains all the functions of water analyses, and `skills/README.md` how to
  ask an AI assistant to install `geochem` and the skill.

### Fixed

- `closure` (in `geochem` and `geochem.plt`) gave wrong numbers without a message: it left
  out the missing values of a DataFrame, and accepted negative and infinite values,
  booleans, dates, a repeated column, and a `total` that is zero or negative. See *Changed*.
- The diagrams that normalize to 100 wt% (`TAS`, `K2O_SiO2`, `miyashiro`,
  `winchester_floyd`) added negative oxides to the sum. These samples are not plotted now,
  and a message counts them, as in `R1R2`.
- `TAS`, `K2O_SiO2` and `miyashiro` plotted samples with a negative oxide if the data were not
  normalized (`opt={"closure": False}`, or a missing column): in `TAS`, Na2O = 3 and K2O = -1
  gave a valid position. They are not plotted now, and a message counts them and names the
  oxides. With arrays, these functions and `shand` also leave out negative values.
- `molar_proportions`, `cation_percent` and `cipw` find the oxides of a table in which another
  column has `pd.NA` as its name.
- The functions of `geochem.coda` raised a `TypeError` if a component had `pd.NA` as its name.
  One is accepted, and repeated ones raise a `ValueError`, as with `NaN` and `None`.
- `calculate_FeOT` and `preproc_calculate_feot` raised a `TypeError` with pandas 1.x if a
  column of objects had `pd.NA`.
- `calculate_FeOT`, also through `preproc`, added negative and infinite values of `FeO` and
  `Fe2O3`: with a column `FeOT`, 6 and -9999 (a code of a missing value) gave -8991 without a
  message. `FeOT` is now NaN in these samples, and a warning says which ones. If `FeOT` itself
  is negative or infinite, it is not changed, and another warning says it.
- The horizontal axis of `TAS` said `%wt`; now `wt%`, as in the other diagrams.
- `AFM` ignored `marker`, `linestyle`, `ms` and `legend`, and also `fmt_str` with a
  DataFrame without groups. It failed with groups if `fmt_plt` had a `color`: now each group
  keeps its own color, and a message says it.
- `AFM` plotted samples with negative values, and with arrays it plotted infinite values in
  the vertex A. They are not plotted now, and a message counts them. It also reports the
  samples without a group, and those that it drops when the data are arrays.
- `AFM` gives each group the same color as the other diagrams, also if some group loses all
  its samples.
- `AFM`, `triangle`, `tridata` and `triangle_lineplot` do not modify the `fmt` and `opt` that
  they receive.
- `triangle(fmt={"verts": None})` draws the triangle without names, as documented. It raised
  a `TypeError`.
- `triangle_lineplot(returnline=True)` returned only the last line if `perc` had several
  values. It returns all of them, with a row of NaN between two lines. With one value, the
  result is the same as before.
- `triangle_lineplot` without `ax` draws all its lines in one figure, not one figure for each.
  It accepts any NumPy number in `perc`, and rejects values that are not fractions, an
  `icomp` that is not 0, 1 or 2, and a `dl` that is not between 0 and 0.5:
  a larger step gave only one point, an invisible line.
- `tridata` plotted samples with two or three negative values as if they were valid. Samples
  with infinite values, or with a sum that is not positive, are not plotted, and a message
  counts them. It accepts lists, `pd.NA` and masked values, and raises a `ValueError` with
  arrays of different lengths: one with a single value was repeated.
- `triangle_boundary` accepts the short names of Matplotlib in `fmt_plt`, such as `lw`.
- The ternary diagrams, and the other diagrams with a similar input, reject columns and arrays
  of booleans, dates or complex numbers, and do not plot the masked values of an array.
- `AFM` and `scatter` do not use `inplace`, which pandas 3.1 deprecated.

### Changed

- `closure` gives the same result with a DataFrame and with an array, and prints a message if
  the result is not a correct normalization:
  - missing values stay missing, and a warning says how many samples were normalized without
    some component. **With an array, a sample with a missing value was all NaN; now the
    other components have values, as with a DataFrame;**
  - samples with only zeros or missing values are still NaN, and a message counts them;
  - a warning says if iron is counted twice (`FeOT` together with `FeO` or `Fe2O3`);
  - negative or infinite values, text, booleans, dates, repeated columns, and a `total` that
    is not a positive number raise a `ValueError`. Text in a DataFrame raised a `TypeError`,
    and an array of numbers written as text was accepted;
  - the result is always `float64`, also with `Float64` columns of pandas.
- `calculate_FeOT`, also through `preproc`, prints a warning if `FeO` or `Fe2O3` is missing
  in some samples and `FeOT` is calculated only from the other one. It counts them, and does
  not change the values: they are correct if that oxide is the total iron, and too low if
  not. There is no warning if the table has only one of the two columns, or if the oxide
  is zero.
- All the diagrams, and their templates, print a warning if `fmt` or `opt` has a key that they
  do not know. The key is still ignored. `spider` and `spiderplot` only did it for `opt`; now
  also for `fmt`, and with `opt={"report": False}` too. `harker` prints it once, not in every
  panel.
- `scatter` and `harker` print a warning for each column with numbers written as text (`"1"`,
  `"<5"`), and for each geochemical component with any text: Matplotlib plots them as
  categories, in the order of the samples. The figure does not change; use `preproc()` before.
  Labels, such as those of `Sample` or `Source`, are not reported.
- The package requires Matplotlib 3.7 or newer. It was already necessary, but it was not
  declared: before 3.6, `import geochem.plt` failed, and with 3.6, `spider` failed in axes
  that are not a subplot.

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
