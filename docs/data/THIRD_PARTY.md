# Third-Party Sources

The code of `geochem` is distributed under the [MIT License](../../LICENSE). This document
lists the published material used for the boundaries of the diagrams, the reference values
and the example data, with the licenses that were found. It is a record of sources, not
legal advice. The MIT License does not apply to the example data of `docs/data/`, which keep the
terms given below. The package installed from PyPI does not include `docs/`.

No source code of other programs is included. In particular, no code or coordinates of
GCDkit (GPL), of the spreadsheets of K. Hollocher (Union College), or of Pingu are used in
the current version. Some comments mention them only because the results were compared.

## Boundaries Measured on Published Figures

The original articles give these boundaries only as drawings. Their positions were measured
for `geochem` by its author on the figures of the next table. The figures themselves are not
included. The modules of `geochem/plt/` have the resulting coordinates, and cite the figure.

For Altermann (1991) and Rollinson (1993), which are all rights reserved, and
for figures without a verified open license, the author's basis for reuse is
that only the numerical positions of scientific boundaries are used, with
attribution, as scientific facts rather than expressive features of the figures.
No source figure, graphical styling, or text is reproduced. For
tables without a verified open license the same judgment applies to individual
reported measurements and reference constants: only numeric values are reused,
with citation, not the source tables' layout, captions, or text. This is the
package author's judgment, not permission from the publishers or legal advice.

| Diagram | Original | Figure measured | License of the source of the figure |
|---|---|---|---|
| (La/Yb)N-YbN | Martin (1986) | Jing et al. (2026, fig. 11a) | CC BY 4.0 |
| Sr/Y-Y | Defant and Drummond (1990), Martin (1999) | Li et al. (2023, fig. 8A) | CC BY 4.0 |
| Zr/TiO2-Nb/Y | Winchester and Floyd (1977) | Dusel-Bacon et al. (2007, fig. B4) | U.S. Geological Survey report (public domain in the U.S.) |
| | | Altermann (1991, fig. 3A) | All rights reserved (Elsevier): only positions of lines were measured |
| SiO2-Nb/Y | Winchester and Floyd (1977) | Kraus et al. (2013, fig. 18) | CC BY 4.0, according to the website of the journal |
| | | Altermann (1991, fig. 2B) | As above |
| SiO2-Zr/TiO2 | Winchester and Floyd (1977) | Altermann (1991, fig. 2A) | As above |
| | | Bylina (2006, fig. 10B) | Open access; an explicit reuse license was not verified |
| R1-R2 | De la Roche et al. (1980) | Rollinson (1993, fig. 3.10) | All rights reserved: only positions of lines were measured |
| TAS of Cox et al. | Cox et al. (1979), Wilson (1989) | Rollinson (1993, fig. 3.3) | As above |
| Q'(F')-ANOR | Streckeisen and Le Maitre (1979) | Rollinson (1993, fig. 3.9) | As above |
| Hf-Rb-Ta (one curve) | Harris et al. (1986) | Rollinson (1993, fig. 5.27b) | As above |
| Ti-V (part of the fields) | Shervais (1982) | Rollinson (1993, fig. 5.10) | As above |
| Cr-Y | Pearce (1982) | Rollinson (1993) | As above |
| Th-Hf-Ta (transitional zones) | Wood (1980) | Rollinson (1993) | As above |
| Ti-Zr-Sr (one point) | Pearce and Cann (1973) | Rollinson (1993, fig. 5.3) | As above |

## Boundaries and Values Listed in Publications

The other diagrams use coordinates, equations or criteria that are printed in the
publications, mainly Rickwood (1989), Rollinson (1993), Le Maitre et al. (1989) and the
original articles. They are cited in the comments of each module of `geochem/plt/` and in
its notebook. The reference values of `geochem/parameters.py` include published
normalization values (Sun and McDonough, 1989) and oxide molecular weights
calculated from the IUPAC atomic weights of Prohaska et al. (2022). The latter
report is [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/);
no table or text is reproduced. The few analyses used to check calculations in
the notebooks are individual published numbers, with citation.

The Piper and Stiff diagrams are drawn from their geometric definition (Piper, 1944; Hem,
1985, p. 175), and the limits of the facies of `piper` are the percentages of Back (1966, fig.
5 and table 2). The last two are reports of the U.S. Geological Survey. The code and the
templates of other programs were not used.

The Cl-SO4-HCO3 and Cl-Li-B vertices follow Magaña (1999, pp. 172–174).
The equilibrium curve and optional isotherms of `na_k_mg` use Giggenbach (1988,
Fig. 9, p. 2758; eqs. 24 and 25, p. 2761). The maturity curve uses eq. 28 (p. 2761);
the MI = 2.0 boundary is a rough guide (p. 2763). `cl_so4_hco3` has the names of
the types of water seen in those figures and in Powell and Cumming (2010), in places chosen for
`geochem`; no limit was measured on a figure. The spreadsheets of Powell and Cumming (GPL-3)
were not used.

The projection `"Ne-Di-Qz"` of `cmas` is calculated from the formulas of the minerals. The
same projection exists in Pingu, a program of J. L. Palma (author of `geochem`) and
J. Cortés.

## Example Data

| File in `docs/data/` | Source | License |
|---|---|---|
| `adakite_example.csv`, `taktip_basalt_example.csv` | GEOROC selections via Gard et al. (2019), v1.1.0; columns renamed | [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/) |
| `basalt_example.csv` | 27 rows from GEOROC via Gard et al. (2019); 12 other Gard rows; 56 from Stracke et al. (2022) | CC BY-SA 4.0 for the 27 GEOROC rows; [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) for the other 68. See [DATA_SOURCES.md](DATA_SOURCES.md) for the row identifiers and changes |
| `plutonic_example.csv` | 70 selections from Gard et al. (2019), v1.1.0; sample `kg-30` shares a Gard major-oxide record with a GEOROC entry | CC BY-SA 4.0 for `kg-30` as a conservative choice; CC BY 4.0 for the other 69. See [DATA_SOURCES.md](DATA_SOURCES.md#plutonic_examplecsv) |
| `granite_example.csv`, `granite_hf_example.csv`, `greenstone_example.csv` | Selections from Gard et al. (2019), v1.1.0; columns renamed | See Gard's [CC BY 4.0 deposit](https://doi.org/10.5281/zenodo.3359791) |
| `colca_water_example.csv` | Table 2 of Tyc et al. (2022), transcribed; two typographical errors corrected, columns renamed and one column added. See [DATA_SOURCES.md](DATA_SOURCES.md#colca_water_examplecsv) | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) |
| `yellowstone_water_example.csv` | 121 samples selected from McCleskey et al. (2022), ver. 2.0, U.S. Geological Survey; columns renamed. See [DATA_SOURCES.md](DATA_SOURCES.md#yellowstone_water_examplecsv) | [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) |
| `lascar_water_example.csv` | [Wechsler Pizarro, C. (2024), Universidad de Concepción](https://repositorio.udec.cl/items/64160be8-e666-46ad-8f40-bdf7d49b739e), Appendix 1 for chemistry (ppm ≈ mg/L in dilute water; use density in more saline water), Table 1 for field temperature (°C); four B non-detects recorded as `<0.06`. See [DATA_SOURCES.md](DATA_SOURCES.md#lascar_water_examplecsv) | Public thesis; no reuse license declared. Not covered by MIT |
| `new_zealand_wells_example.csv` | Ibrahim, A. (2017), *J. Water Resour. Prot.*, 9, 271–288, [doi:10.4236/jwarp.2017.93018](https://doi.org/10.4236/jwarp.2017.93018), Table 2 (Na, K, Ca and Mg in mg/L as published). See [DATA_SOURCES.md](DATA_SOURCES.md#new_zealand_wells_examplecsv) | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) |
| `data_example.csv`, `datos_ejemplo.xlsx` | Analyses of five published studies of Andean volcanoes, transcribed in one table. See [DATA_SOURCES.md](DATA_SOURCES.md) | No open license was found for the original tables. The values are cited as published measurements |

For the GEOROC-derived rows, cite [GEOROC (Geochemistry of Rocks of the Oceans and Continents)](https://georoc.eu/georoc/cite.asp)
and Gard, Hasterok and Halpin (2019), v1.1.0. Applying CC BY-SA 4.0 to these
selections is a conservative choice consistent with GEOROC's current terms;
Gard's CC BY 4.0 license for its compilation is not a substitute for the terms
of an upstream source. The columns `Reference` and `DOI` cite the original
studies; include these citations when reusing the data. `greenstone_example.csv`
has samples of Sappin et al. (2018).

## References

- Altermann, W. (1991). New Permo-Carboniferous geochemical data from central Thailand:
  implication for a volcanic arc model. *Palaeogeography, Palaeoclimatology,
  Palaeoecology*, 87, 191-210. doi:10.1016/0031-0182(91)90135-E
- Back, W. (1966). Hydrochemical facies and ground-water flow patterns in northern part of
  Atlantic Coastal Plain. *U.S. Geological Survey Professional Paper* 498-A.
  doi:10.3133/pp498A
- Bylina, P. (2006). Low-grade metamorphism of Permian mafic rocks from the Gorzów
  Wielkopolski block (Fore Sudetic Monocline, NW Poland): age and mechanism. *Mineralogia
  Polonica*, 37(1). doi:10.2478/v10002-007-0004-y
- Dusel-Bacon, C., Aleinikoff, J. N., Premo, W. R., Paradis, S., and Lohr-Schmidt, I. (2007).
  Tectonic setting and metallogenesis of volcanogenic massive sulfide deposits in the
  Bonnifield Mining District, Northern Alaska Range. *U.S. Geological Survey Scientific
  Investigations Report* 2007-5289-B.
- Gard, M., Hasterok, D., and Halpin, J. A. (2019). Global whole-rock geochemical database
  compilation. *Earth System Science Data*, 11, 1553-1566. Data, version 1.1.0:
  doi:10.5281/zenodo.3359791
- Giggenbach, W. F. (1988). Geothermal solute equilibria. Derivation of Na-K-Mg-Ca
  geoindicators. *Geochimica et Cosmochimica Acta*, 52(12), 2749-2765.
  doi:10.1016/0016-7037(88)90143-3
- Hem, J. D. (1985). Study and interpretation of the chemical characteristics of natural
  water, 3rd ed. *U.S. Geological Survey Water-Supply Paper* 2254. doi:10.3133/wsp2254
- Jing, J., Liu, Q., Han, Y., Yao, J., Zhang, D., Sun, C., Zheng, J., and Zhao, G. (2026).
  Discovery of 2.45 Ga trondhjemitic gneiss in Eastern Hebei, North China Craton: A
  constraint on Precambrian crustal evolution. *EGUsphere* [preprint].
  doi:10.5194/egusphere-2025-5595
- Kraus, S., Kurbatov, A., and Yates, M. (2013). Geochemical signatures of tephras from
  Quaternary Antarctic Peninsula volcanoes. *Andean Geology*, 40(1), 1-40.
  doi:10.5027/andgeoV40n1-a01
- Li, J., Wang, C., Song, M., Wang, C., Li, S., Liu, X., and Cui, Q. (2023). Petrogenesis of
  the Laoshan Suite in the Jiaodong Peninsula (Eastern China): An oxidized low Ba-Sr
  A1-type granite. *Minerals*, 13, 1012. doi:10.3390/min13081012
- Liu, J., Liu, C., Deng, J., Luo, Z., He, G., and Liu, Q. (2023). Igneous records of
  Mongolia-Okhotsk Ocean subduction: evidence from granitoids in the Greater Khingan
  Mountains. *Minerals*, 13, 493. doi:10.3390/min13040493 (only to compare the adakite
  fields; CC BY 4.0)
- McCleskey, R. B., et al. (2022). Water-Chemistry and Isotope Data for Selected Springs,
  Geysers, Streams, and Rivers in Yellowstone National Park, Wyoming (ver. 2.0, March 2025).
  *U.S. Geological Survey data release*. doi:10.5066/P92XKJU7
- Magaña, M. I. (1999). Geochemical interpretation of thermal fluid discharge from wells and
  springs in Berlín geothermal field, El Salvador. *Geothermal Training Programme,
  Orkustofnun, Iceland, Reports 1999*, number 7.
- Mitrofan, H., Marin, C., Zugrăvescu, D., Chitea, F., Anghelache, M.-A., Beşuţiu, L., and
  Tudorache, A. (2010). Persistent pre-seismic signature detected by means of Na-K-Mg
  geothermometry records in a saline spring of Vrancea area (Romania). *Natural Hazards and
  Earth System Sciences*, 10(2), 217-225. doi:10.5194/nhess-10-217-2010
- Piper, A. M. (1944). A graphic procedure in the geochemical interpretation of
  water-analyses. *Transactions, American Geophysical Union*, 25, 914-928.
  doi:10.1029/TR025i006p00914
- Powell, T., and Cumming, W. (2010). Spreadsheets for geothermal water and gas geochemistry.
  *Proceedings, 35th Workshop on Geothermal Reservoir Engineering*, Stanford University,
  SGP-TR-188.
- Prohaska, T., et al. (2022). Standard atomic weights of the elements 2021 (IUPAC
  Technical Report). *Pure and Applied Chemistry*, 94, 573–600.
  [doi:10.1515/pac-2019-0603](https://doi.org/10.1515/pac-2019-0603)
- Rickwood, P. C. (1989). Boundary lines within petrologic diagrams which use oxides of major
  and minor elements. *Lithos*, 22, 247-263.
- Rollinson, H. R. (1993). *Using Geochemical Data: Evaluation, Presentation,
  Interpretation*. Longman, 352 p.
- Sappin, A.-A., Guilmette, C., Goutier, J., and Beaudoin, G. (2018). Geochemistry of
  Mesoarchean felsic to ultramafic volcanic rocks of the Lac Guyer area, La Grande
  Subprovince (Canada): evidence for plume-related magmatism in a rift setting.
  *Precambrian Research*, 316, 83-102. doi:10.1016/j.precamres.2018.07.009
- Stracke, A., Willig, M., Genske, F., Béguelin, P., and others (2022). Major and trace
  element concentrations and Sr, Nd, Hf, Pb isotope ratios of global mid ocean ridge and
  ocean island basalts. doi:10.5880/digis.e.2024.008
- Tyc, A., Gaidzik, K., Ciesielczuk, J., Masías, P., Paulo, A., Postawa, A., and Żaba, J.
  (2022). Thermal springs and active fault network of the central Colca River basin, Western
  Cordillera, Peru. *Journal of Volcanology and Geothermal Research*, 424, 107513.
  doi:10.1016/j.jvolgeores.2022.107513
- Yang, P., Sun, X., Liu, D., He, Z., and Li, Y. (2021). Hydrochemical characteristics of
  groundwater at the epicenter of the 2021 Biru M6.1 earthquake in central Tibet. *Water*,
  13(21), 3111. doi:10.3390/w13213111
