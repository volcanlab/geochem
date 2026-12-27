# Changelog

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
