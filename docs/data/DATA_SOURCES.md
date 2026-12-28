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

## `colca_water_example.csv`

35 waters of springs and geysers of the central Colca River basin, southern Peru: all the
rows of Table 2 (p. 6) of Tyc et al. (2022), under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The article is also in
[Zenodo](https://zenodo.org/records/8094987). It is not a file of the authors: the table was
transcribed from the PDF, which is not included.

| Columns | Content |
|---|---|
| `Sample`, `Location` | Number, and place with the type of discharge |
| `Group` | Group of the water in section 5.1 of the article. **Added** |
| `Temperature`, `EC`, `pH` | °C, µS/cm, and pH measured in the laboratory |
| `Ca`, `Mg`, `Na`, `K`, `Li`, `HCO3`, `F`, `Cl`, `NO2`, `Br`, `NO3`, `SO4`, `TDS` | mg/L |
| `d18O`, `dD` | ‰ relative to V-SMOW |
| `WaterType` | Hydrochemical type given by the authors |

`n.d.` is "not determined" in the article. The values of 0.00 (Mg in eight samples, and
others) are printed in this way; they are probably below the detection limit, which is not in
the table.

Changes made for `geochem`:

1. Two typographical errors, spaces inside a number: Na of sample 8, `34. 5`, is 34.5, and Mg
   of sample 16, `41. 9`, is 41.9.
2. The names of the columns. `Location` is repeated in every row; in the article it is only in
   the first one of each place.
3. The column `Group`. The article describes samples 1-4, 10-14 and 25-33 as chloride-rich,
   15-18 and 22 as sulfate-rich, 19, 20, 23, 24 and 34 as bicarbonate-rich, and 5-9, 21 and
   35 as cold waters.
4. The typographic minus sign and dash are a hyphen: `-13.45`, `17-18`.

All the cells of the 35 rows were compared with the text of the PDF: there are no other
differences. With the major ions, the charge balance error is over 5 % in 8 samples, and the
maximum is 10.7 %. The article itself says that SO4 of Llahuar (samples 15 and 16) can be
overestimated.

## `yellowstone_water_example.csv`

121 thermal waters of Yellowstone National Park, USA, selected from the file `YNP_WQ.csv` of
the data release of McCleskey et al. (2022), version 2.0 (March 2025), of the U.S. Geological
Survey, under [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/). **No value was
changed**: they are the same texts of the source, also those below the detection limit
(`<0.001`) and the empty cells, which the source defines as "No Data". Only the names of
the columns are different.

The selection was made with code, in three steps:

1. `WaterType` is `thermal water`;
2. `Area` is one of these eight: Norris Geyser Basin, Upper Geyser Basin, Bechler, Mud Volcano
   Area, Secret Valley Hot Springs, Snake Hot Springs Area, Mammoth Hot Springs and Washburn
   Hot Springs. They were chosen because their waters are different;
3. the first sample of each `SampleSite` of an area, by `CollectionDate` and then by
   `SampleID`. The rows keep the order of the source.

| Columns | Column of the source, and units |
|---|---|
| `SampleID`, `SampleSite`, `Area`, `WaterType`, `CollectionDate` | The same names. Dates are month/day/year |
| `Latitude`, `Longitude` | `Latitude_NAD83`, `Longitude_NAD83` |
| `pH_field`, `pH_lab` | `pH_Field_StandardUnits`, `pH_Lab_StandardUnits` |
| `Temperature` | `WaterTemperature_DegreesCelsius` |
| `Ca`, `Mg`, `Na`, `K`, `Cl`, `SO4`, `F`, `NH4`, `Li`, `B` | `..._Dissolved_MilligramsPerLiter_...`, mg/L |
| `HCO3` | `Alkalinity_Dissolved_MilligramsPerLiter_HCO3`: **alkalinity expressed as HCO3**, not measured bicarbonate, mg/L |
| `ChargeBalance` | `ChargeBalance_Percent`, calculated by the authors, % |

`HCO3` is the alkalinity from a titration with sulfuric acid. It is a good approximation of
HCO3 + CO3, in equivalents, only if other species, such as OH, borate, silicate, sulfide or
organic acids, contribute little. This was not checked for each sample. In mass, as in the
Cl-SO4-HCO3 diagram, CO3 must also be negligible: eight samples with alkalinity have a pH
over 9.

`HCO3` is empty in 56 samples. It means that there are no data, and not that the water has no
bicarbonate. These samples have a pH under 4.5, so to take it as zero can be a reasonable
assumption, but it is an assumption of the user: the table does not have this value.

The two samples of Washburn Hot Springs have 316 and 679 mg/L of NH4. Their charge balance
error is about -72 % without NH4, and 2.1 and -0.7 % with it. It explains the imbalance, but
it does not prove that the analyses are correct.

## `lascar_water_example.csv`

Fifteen spring analyses from the Láscar geothermal area, northern Chile, from
[Wechsler Pizarro, C. (2024), Universidad de Concepción](https://repositorio.udec.cl/items/64160be8-e666-46ad-8f40-bdf7d49b739e).
The thesis is public, with no reuse license declared; these data are not covered by MIT.

`Sample` identifies each sample and `Location` is its valley (Hécar, Catarape, Talabre
or Sóncor). `Temperature` (°C) is the field measurement from **Table 1**. The chemical
concentrations, unitless `pH` and `EC` (µS/cm) are from **Appendix 1**, which labels the
concentrations **ppm**. For mass-based ppm, 1 ppm = 1 mg/kg, approximately 1 mg/L in
dilute water. When expressing more saline waters in mg/L, use the water density in
kg/L rather than assuming 1 kg/L. The annex lists B = 0 for LA01–LA04; the thesis text
identifies these values as below 0.06 mg/L, so the CSV records `<0.06` using the dilute-water
approximation.

## `new_zealand_wells_example.csv`

Ten wells from Table 2 (p. 277) of [Ibrahim, A. (2017)](https://doi.org/10.4236/jwarp.2017.93018),
*Journal of Water Resource and Protection*, 9, 271–288, under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Despite the file name, the table
includes Assammaqieh (Lebanon) alongside nine New Zealand wells. `Sample` and `Rock`
identify the well and geologic setting. The `Na`, `K`, `Ca` and `Mg` concentrations (mg/L)
are transcribed as published; labels and layout were adapted for the CSV. The identifier
`Rotokuaua` is retained as printed in Table 2. It probably refers to Rotokawa, but the
identification was not verified.

**Broadlands 11:** Ibrahim (2017, Table 2) and Giggenbach (1988, Table I, p. 2752)
report the same numerical Na and K values (675 and 130), but report Mg of 69.5 mg/L
and 0.011 mg/kg, respectively. Treating mg/L as approximately mg/kg for the comparison,
these give T(K-Mg) of 107 and 291 °C and MI of 1.47 and 2.66, respectively. Giggenbach
lists a measured well temperature of 260 °C. The CSV retains the Ibrahim result.

## References

- Giggenbach, W. F. (1988). Geothermal solute equilibria. Derivation of Na-K-Mg-Ca
  geoindicators. *Geochimica et Cosmochimica Acta*, 52, 2749–2765.
  [doi:10.1016/0016-7037(88)90143-3](https://doi.org/10.1016/0016-7037%2888%2990143-3).
- Ibrahim, A. (2017). Estimate of the aquifer temperature of Assammaqieh well in Akkar
  by geothermometric equations. *Journal of Water Resource and Protection*, 9, 271–288.
  [doi:10.4236/jwarp.2017.93018](https://doi.org/10.4236/jwarp.2017.93018).
- Wechsler Pizarro, C. (2024). *Geoquímica de las aguas termales y aplicación de sensores
  remotos para el análisis del área geotermal del volcán Láscar, región de Antofagasta,
  Chile*. [Universidad de Concepción](https://repositorio.udec.cl/items/64160be8-e666-46ad-8f40-bdf7d49b739e).

- Gard, M., Hasterok, D., and Halpin, J. A. (2019). Global whole-rock geochemical database
  compilation. *Earth System Science Data*, 11, 1553-1566. Data, version 1.1.0:
  [doi:10.5281/zenodo.3359791](https://doi.org/10.5281/zenodo.3359791).
- Hildreth, W., and Drake, R. E. (1992). Volcán Quizapu, Chilean Andes. *Bulletin of
  Volcanology*, 54, 93-125.
- McCleskey, R. B., Roth, D. A., Hurwitz, S., Bliznik, P. A., Peek, S. E., Hunt, A. G.,
  Repert, D. A., Nordstrom, D. K., Holloway, J. M., Ball, J. W., and Price, M. B. (2022).
  Water-Chemistry and Isotope Data for Selected Springs, Geysers, Streams, and Rivers in
  Yellowstone National Park, Wyoming (ver. 2.0, March 2025). *U.S. Geological Survey data
  release*. [doi:10.5066/P92XKJU7](https://doi.org/10.5066/P92XKJU7).
- Ruprecht, P., Bergantz, G. W., Cooper, K. M., and Hildreth, W. (2012). The crustal magma
  storage system of Volcán Quizapu, Chile, and the effects of magma mixing on magma
  diversity. *Journal of Petrology*, 53(4), 801-840.
  [doi:10.1093/petrology/egs002](https://doi.org/10.1093/petrology/egs002).
- Stracke, A., et al. (2022). [doi:10.5880/digis.e.2024.008](https://doi.org/10.5880/digis.e.2024.008).
- Tyc, A., Gaidzik, K., Ciesielczuk, J., Masías, P., Paulo, A., Postawa, A., and Żaba, J.
  (2022). Thermal springs and active fault network of the central Colca River basin, Western
  Cordillera, Peru. *Journal of Volcanology and Geothermal Research*, 424, 107513.
  [doi:10.1016/j.jvolgeores.2022.107513](https://doi.org/10.1016/j.jvolgeores.2022.107513).
