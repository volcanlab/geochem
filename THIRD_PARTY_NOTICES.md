# Third-party notices

The `geochem` code is licensed under the MIT License. The notices below identify
sources of numerical geochemical boundaries and reference values; the MIT
License does not change the terms of those sources. The example datasets are
not included in the wheel or source distribution.

## Approximate boundaries measured on figures

| Boundaries | Source of the measurements | Source terms |
|---|---|---|
| (La/Yb)N–YbN (Martin, 1986) | Jing et al. (2026), fig. 11a, [doi:10.5194/egusphere-2025-5595](https://doi.org/10.5194/egusphere-2025-5595) | CC BY 4.0 |
| Sr/Y–Y (Defant and Drummond, 1990; Martin, 1999) | Li et al. (2023), fig. 8A, [doi:10.3390/min13081012](https://doi.org/10.3390/min13081012) | CC BY 4.0 |
| Winchester–Floyd (1977) | Dusel-Bacon et al. (2007), USGS Scientific Investigations Report 2007-5289-B, fig. B4 | Public domain in the U.S. |
| Winchester–Floyd (1977) | Kraus et al. (2013), fig. 18, [doi:10.5027/andgeoV40n1-a01](https://doi.org/10.5027/andgeoV40n1-a01) | CC BY 4.0 (journal site) |
| Winchester–Floyd (1977) | Bylina (2006), fig. 10B, [doi:10.2478/v10002-007-0004-y](https://doi.org/10.2478/v10002-007-0004-y) | Open access; an explicit license was not verified |
| Winchester–Floyd (1977) | Altermann (1991), figs. 2A, 2B and 3A, [doi:10.1016/0031-0182(91)90135-E](https://doi.org/10.1016/0031-0182%2891%2990135-E) | All rights reserved |
| R1–R2, Cox TAS, Q′(F′)–ANOR, and parts of Hf–Rb–Ta, Ti–V, Cr–Y, Th–Hf–Ta and Ti–Zr–Sr | Rollinson (1993), *Using Geochemical Data: Evaluation, Presentation, Interpretation*, Longman | All rights reserved |

The CC BY entries use approximate numerical measurements, not the published
figures. The other measured boundaries likewise reuse cited numerical positions
only, not figures or text. This is the package author's judgment about reuse of
scientific values, not publisher permission or legal advice.

## Published boundaries and reference values

Other boundary coordinates, equations and criteria are cited in the plotting
modules, including Rickwood (1989, *Lithos* 22, 247–263), Rollinson (1993),
Le Maitre et al. (1989), and the original articles. Reference values include
Sun and McDonough (1989, *Geological Society, London, Special Publications* 42,
313–345), Nakamura (1974, *Geochimica et Cosmochimica Acta* 38, 757–775),
McDonough and Sun (1995, *Chemical Geology* 120, 223–253), and the molecular
weights of oxides and ions calculated from the IUPAC values of Prohaska et al. (2022,
[doi:10.1515/pac-2019-0603](https://doi.org/10.1515/pac-2019-0603); report
licensed CC BY-NC-ND 4.0; no table or text is reproduced). No open license is
claimed for tables without a verified license; only cited numerical values are
used.

The Piper and Stiff diagrams of water analyses are drawn from their geometric
definition (Piper, 1944, [doi:10.1029/TR025i006p00914](https://doi.org/10.1029/TR025i006p00914);
Hem, 1985, [doi:10.3133/wsp2254](https://doi.org/10.3133/wsp2254)). The limits of the
hydrochemical facies are the percentages of Back (1966,
[doi:10.3133/pp498A](https://doi.org/10.3133/pp498A)), a report of the U.S. Geological
Survey.

The curves of the Na–K–Mg diagram are calculated from the equations of Giggenbach (1988,
[doi:10.1016/0016-7037(88)90143-3](https://doi.org/10.1016/0016-7037%2888%2990143-3),
Fig. 9, p. 2758; eqs. 24, 25 and 28, p. 2761; discussion of MI on p. 2763).
The Cl–SO4–HCO3 and Cl–Li–B implementations draw no field boundaries.

## Example water data (repository only)

- `lascar_water_example.csv`: 15 spring analyses from
  [Wechsler Pizarro, C. (2024), Universidad de Concepción](https://repositorio.udec.cl/items/64160be8-e666-46ad-8f40-bdf7d49b739e).
  Concentrations are in ppm (Appendix 1); field `Temperature` (°C) is from Table 1.
  Mass-based ppm ≈ mg/L in dilute waters; use density for more saline waters.
  The thesis is public, with no reuse license declared. MIT does not cover these data.
  B reported as zero in LA01–LA04 is recorded as `<0.06` (thesis text: 0.06 mg/L).
- `new_zealand_wells_example.csv`: Na, K, Ca and Mg (mg/L) as published in Table 2 of
  Ibrahim, A. (2017), *Journal of Water Resource and Protection*, 9, 271–288,
  [doi:10.4236/jwarp.2017.93018](https://doi.org/10.4236/jwarp.2017.93018),
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Labels and layout were adapted.

See [Third-Party Sources](https://github.com/volcanlab/geochem/blob/main/docs/data/THIRD_PARTY.md)
for the detailed provenance and separate example-data terms.
