# Sources of the Example Data

This document describes the origin of the example tables that were corrected, the
corrections, and what was checked. The files were **corrected in place**, with the same
names, so that the versions with errors are not used by accident. The previous versions
are in the Git history: for example, `git show 85ed3e1:docs/data_example.csv` prints the
table before the corrections. Up to version 0.8.0 the tables were in `docs/`, so the
commands of this document use that path.

The other tables of this folder (`adakite_example.csv`, `granite_example.csv`,
`granite_hf_example.csv`, `plutonic_example.csv` and `taktip_basalt_example.csv`) were not
changed. The [guide](../README.md#example-data-and-licenses) and their notebooks describe them.
`greenstone_example.csv` is described in the notebook
[22 Jensen diagram](../22%20Jensen%20diagram.ipynb). The licenses of all the tables, and the
sources of the boundaries of the diagrams, are in [THIRD_PARTY.md](THIRD_PARTY.md).

## `data_example.csv` and `datos_ejemplo.xlsx`

The two files have the same table: 129 volcanic rocks of the Andes of Chile, with oxides in
wt% and trace elements in ppm. In some rows the Excel file has more decimals.

### Sources

| `Reference` in the file | Rows | Source of the values |
|---|---|---|
| `Ruprecht, 2012` | 57 | Ruprecht et al. (2012): major elements, Table 1; trace elements, Table 2 |
| `Hildreth,1992` | 22 | Samples of Hildreth and Drake (1992). Major elements: Table 4 of that article. **Trace elements: Table 2 of Ruprecht et al. (2012)** |
| `Higgins, 2015` | 25 | **Not checked** |
| `Winslow,2018` | 19 | **Not checked** |
| `Naranjo,2021` | 6 | **Not checked** |

The column `Reference` was not changed. In the rows `Hildreth,1992` it identifies the
samples, collected by Hildreth, and not the publication of their trace elements: Hildreth
and Drake (1992) do not have a table of trace elements.

### Corrections

All of them follow Table 2 of Ruprecht et al. (2012).

1. **Ten rows with values in the wrong columns.** They are the samples Q-2 (two analyses),
   Q-3, Q-3a, Q-5 (three), Q-10 (two; `Q-l0` in the files) and Q-21. Q-3 and Q-3a are the
   two analyses of Q-03 of the table. These samples have no Pb in the table. The empty cell
   had been lost, so every value from La to U was one column to the left in the order of
   the table: Pb, La, Ce, Th, Nd, Sm, Eu, Gd, Tb, Tm, Yb, Lu, Co, Cs, Hf, Sb, Ta, U.
   - The corrected columns are Pb (now empty), La, Ce, Th, Nd, Sm, Eu, Gd, Tb, Tm, Yb, Lu,
     Co, Cs, Hf, Ta and U. The files do not have Sb.
   - Gd of the second analysis of Q-10 is `<3`, as in the table. The files had 53, in the
     column of Eu. For this reason the column Gd is read as text: use `gc.preproc(df)`
     before any calculation or diagram. It replaces `<3` with half of the limit, 1.5 ppm,
     and removes the spaces from names such as `TiO2 `.
2. **Four values of U that were missing**, in samples of the peripheral cones:

   | Sample | U (ppm) |
   |---|---|
   | CLHE1 | 2.3 |
   | CLHE-TF-04 | 1.2 |
   | CLHW1 | 1.2 |
   | CLHW4 | 1.5 |

### What Was Checked

- **Trace elements**: the 79 rows of `Ruprecht, 2012` and `Hildreth,1992` were compared with
  Table 2 of Ruprecht et al. (2012). After the corrections there are no differences.
- **Major elements**: the 57 rows of `Ruprecht, 2012` agree with Table 1 of Ruprecht et al.
  (2012), and the 22 rows of `Hildreth,1992` with Table 4 of Hildreth and Drake (1992).
- **Not checked**: the 50 rows of `Higgins, 2015`, `Winslow,2018` and `Naranjo,2021` have
  **not** been compared with their sources.

## GEOROC-derived examples

`adakite_example.csv` (96 rows), `taktip_basalt_example.csv` (19 rows) and the
27 GEOROC-derived rows of `basalt_example.csv` are distributed under
[CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/), following the
current [GEOROC (Geochemistry of Rocks of the Oceans and Continents) terms](https://georoc.eu/georoc/cite.asp).
Credit GEOROC, Gard, Hasterok and Halpin (2019), v1.1.0, and the original studies
in `Reference` and `DOI`. `geochem` selected the rows and renamed columns; the
basalt corrections are described below. Gard's own compilation is published
under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); that does not
replace the share-alike terms applied here to GEOROC-derived selections.

## `basalt_example.csv`

The teaching table has 95 basalts with a published tectonic setting. Treat its
GEOROC-derived rows separately from the rest when redistributing:

| Rows | How to identify them | Attribution and license |
|---:|---|---|
| 27 | All rows of Hickey-Vargas et al. (2016) and Saadat and Stern (2011), identified by `Reference` and a `Gard:` `SampleID` | GEOROC via Gard et al. (2019); CC BY-SA 4.0 |
| 12 | Remaining `Gard:` IDs | Gard et al. (2019); CC BY 4.0 |
| 56 | `GFZ:` IDs | Stracke et al. (2022); CC BY 4.0 |

For Gard rows, DOI alone does not establish provenance: one DOI can occur both
with and without the `georoc` tag. The 27 rows above were checked by matching
local `SampleID` (without `Gard:`) to `sample_id` in Gard's v1.1.0 `sample.csv`,
then joining on `ref_id` to `reference.csv` (`data_source = georoc`). The columns
`Reference` and `DOI` attribute the original study of each sample. The notebook
[34 Pearce-Cann diagrams](../34%20Pearce-Cann%20diagrams.ipynb) describes the selection
and columns.

### Corrections

An earlier version had 99 rows. Both errors come from the compilation of Gard et al. (2019).

1. **Four rows were removed**: the samples `s 77`, `s 64`, `s 61` and `s 32` of Schuth et al.
   (2004). Their Nb was 673-798 ppm, higher than Zr, and other trace elements were also
   impossible, probably because the values were in the wrong columns.
2. **The Mg number was in the column `Mg` (ppm)** in 12 rows: nine of Schaen et al. (2016)
   and three of Schuth et al. (2004). The values are now in the new column `Mg_number`, and
   `Mg` is empty. The two studies calculate it differently: Schaen et al. with total iron,
   and Schuth et al. with FeO only, so do not compare them.

A comparison of the two versions shows no other differences. The previous version is in the
Git history: `git show ec55f20:docs/basalt_example.csv` prints it.

## `plutonic_example.csv`

One row is shared by the GEOROC and untagged entries in Gard v1.1.0: sample
`kg-30` (Dhuime et al., 2009, DOI `10.1093/petrology/egp010`). The two Gard sample
IDs (`245274` and `961762`) have the same `major_id` (`393275`), so the row is
conservatively distributed under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/)
with attribution to GEOROC, Gard et al., and Dhuime et al. The other 69 rows are
from Gard's [CC BY 4.0 compilation](https://doi.org/10.5281/zenodo.3359791).

## References

- Gard, M., Hasterok, D., and Halpin, J. A. (2019). Global whole-rock geochemical database
  compilation. *Earth System Science Data*, 11, 1553-1566. Data, version 1.1.0:
  [doi:10.5281/zenodo.3359791](https://doi.org/10.5281/zenodo.3359791).
- Hildreth, W., and Drake, R. E. (1992). Volcán Quizapu, Chilean Andes. *Bulletin of
  Volcanology*, 54, 93-125.
- Ruprecht, P., Bergantz, G. W., Cooper, K. M., and Hildreth, W. (2012). The crustal magma
  storage system of Volcán Quizapu, Chile, and the effects of magma mixing on magma
  diversity. *Journal of Petrology*, 53(4), 801-840.
  [doi:10.1093/petrology/egs002](https://doi.org/10.1093/petrology/egs002).
- Stracke, A., et al. (2022). [doi:10.5880/digis.e.2024.008](https://doi.org/10.5880/digis.e.2024.008).
