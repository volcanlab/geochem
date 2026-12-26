# Tectonic setting and adakite diagrams

Contents: how to use them, basalts (`pearce_cann`, `wood`, `meschede`, `shervais`, `cabanis`,
`mullen`, `cr_y`, `tkp`, `taktip`), granites (`pearce_granite`, `harris`), adakites (`sr_y`,
`la_yb`), counting samples per field. All the functions are in `geochem.plt`.

```python
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import geochem as gc
import geochem.plt as gcplt

# Synthetic basalt trend (first value, last value); not real rocks
ends = {"SiO2": (47, 53), "TiO2": (1.2, 2.8), "Al2O3": (15, 14), "FeOT": (9.5, 12),
        "MnO": (0.17, 0.19), "MgO": (8.5, 5), "CaO": (11.5, 9), "Na2O": (2.3, 3.2),
        "K2O": (0.2, 1.2), "P2O5": (0.12, 0.5), "Rb": (3, 25), "Sr": (150, 450),
        "Y": (24, 32), "Zr": (75, 220), "Nb": (3, 30), "La": (4, 28), "Yb": (2.4, 2.6),
        "Hf": (2.1, 5), "Ta": (0.2, 1.9), "Th": (0.3, 2.8), "V": (260, 310),
        "Cr": (320, 90)}
t = np.linspace(0, 1, 12)
df = pd.DataFrame({name: a + (b - a) * t for name, (a, b) in ends.items()})
df["Suite"] = ["North", "South"] * 6
gc.preproc(df)
fmt = {"groupby": "Suite", "show": False}
```

## How to use these diagrams

- `fmt`: the x-y keys or the ternary keys of
  [diagrams-major.md](diagrams-major.md#common-formats-and-options). Unless an entry says
  otherwise, `opt` has only `dropna` (True).
- Elements in ppm and oxides in wt%. **The functions apply the factors of the vertices**
  (Ti/100, Y*3...): give the original concentrations, also in arrays.
- The analyses are not normalized to 100 wt%.
- Samples with an element that is missing, zero, or negative are not plotted, except where
  an entry says that zero is valid.
- **Titanium** (`pearce_cann`, `shervais`): from `Ti` (ppm) where it is positive, or from
  `TiO2` as Ti = 5995 TiO2 (wt%).
- The functions do not check the rock type: select the samples before.
- **A field is a guide, not a proof.** Use groups of samples, compare several diagrams,
  and add geological evidence. Crystal accumulation, alteration, and crustal contamination
  move the samples.

## Select the basalts first

Most tables also have andesites or rhyolites, which do not belong in the basalt diagrams. If the user
does not have a list of basalts, use a cut in SiO2 and alkalis, with the oxides normalized to 100 wt%:

```python
names = ["SiO2", "Al2O3", "FeOT", "MgO", "CaO", "Na2O", "K2O"]   # necessary to normalize
majors = df.reindex(columns=gc.getnames_major())
major = gc.closure(majors)
alkalis = major["Na2O"] + major["K2O"]
complete = majors[names].notna().all(axis=1)
# A mask of positions, so that a repeated index does not add or duplicate samples
mask = (complete & major["SiO2"].between(45, 52) & (alkalis < 5)).to_numpy()
basalts = df[mask].copy()
print(f"Preselected {len(basalts)} of {len(df)} samples; {int((~complete).sum())} have "
      "incomplete major oxides")
if len(basalts) < 10:
    print("WARNING: few samples. Do not interpret a tectonic setting with them")
```

**Plot `basalts`, not `df`,** in all the diagrams of the next section.

- **Say that it is a preselection, not a classification**, and give the limits. These are the SiO2 and
  alkalis of the basalt field in the TAS diagram, but nobody checked the mineralogy, the alteration, or the
  accumulation of crystals. It also leaves out alkaline basalts and basanites, with 5 wt% or more of
  alkalis: for a within-plate suite, use other limits, and explain them.
- Tell the user how many samples remain. The limit of 10 is only a reminder, without statistical meaning.
- Some diagrams have other limits: 12 < CaO + MgO < 20 wt% in `pearce_cann` and `meschede`, and 45-54 wt% SiO2
  in `mullen`.

# Basalts

## pearce_cann: Ti-Zr-Y, Ti-Zr-Sr, Ti-Zr

```text
pearce_cann(data, kind, fmt=None, opt=None, ax=None)
pearce_cann_diagram(kind, fmt=None, ax=None)
```

| `kind` (mandatory) | Axes or vertices | Columns | Arrays (ppm) |
|---|---|---|---|
| `"Ti-Zr-Y"` | Zr, Ti/100, Y*3 | `Zr`, `Y`, `Ti` or `TiO2` | `[Zr, Ti, Y]` |
| `"Ti-Zr-Sr"` | Zr, Ti/100, Sr/2 | `Zr`, `Sr`, `Ti` or `TiO2` | `[Zr, Ti, Sr]` |
| `"Ti-Zr"` | x = Zr, y = Ti | `Zr`, `Ti` or `TiO2` | `[Zr, Ti]` |

- **Fields:** IAT (island-arc tholeiites), CAB (calc-alkali basalts), MORB, WPB
  (within-plate basalts), and B (shared by MORB, IAT and CAB).
- **opt:** `basalt_range` (False): plot only the samples with 12 < CaO + MgO < 20 wt%, the
  range of the diagram; it needs `CaO` and `MgO`. `dropna` (True).
- **fmt:** ternary keys, or x-y keys in `"Ti-Zr"`.
- **Order of use:** first `"Ti-Zr-Y"`, the only one with a WPB field; then `"Ti-Zr"`;
  `"Ti-Zr-Sr"` only for fresh rocks. Pearce and Cann (1973).

```python
ax = gcplt.pearce_cann(basalts, "Ti-Zr-Y", fmt={**fmt}, opt={"basalt_range": True})
ax = gcplt.pearce_cann(basalts, "Ti-Zr", fmt={**fmt})
```

## wood: Th-Hf-Ta

```text
wood(data, kind='Th-Hf-Ta', fmt=None, opt=None, ax=None)
wood_diagram(kind='Th-Hf-Ta', fmt=None, ax=None)
```

- **Vertices:** Th, Hf/3, Ta; with `kind="Th-Zr-Nb"`: Th, Zr/117, Nb/16, for analyses without
  reliable Hf and Ta. **Arrays:** `[Th, Hf, Ta]` or `[Th, Zr, Nb]`.
- **Fields:** N-MORB; E-MORB and WPT (within-plate tholeiites) together; WPA (alkaline
  within-plate basalts); IAT (Hf/Th > 3) and CAB (Hf/Th < 3), of volcanic arcs.
- **Limits:** also used for intermediate and silicic lavas. Th can be mobile, and the three
  elements are too low in basalts for most XRF analyses. Wood (1980).

```python
ax = gcplt.wood(basalts, fmt={**fmt})
ax = gcplt.wood(basalts, "Th-Zr-Nb", fmt={**fmt})
```

## meschede: Zr-Nb-Y

```text
meschede(data, fmt=None, opt=None, ax=None)
meschede_diagram(fmt=None, ax=None)
```

- **Vertices:** Zr/4, 2Nb, Y. **Arrays:** `[Zr, Nb, Y]`.
- **Fields:** AI, within-plate alkali basalts; AII, within-plate alkali basalts and
  tholeiites; B, E-type MORB; C, within-plate tholeiites and arc basalts; D, N-type MORB and
  arc basalts. Only AI and B are unambiguous.
- **Limits:** basalts with 12 < CaO + MgO < 20 wt%; it is not checked. Meschede (1986).

```python
ax = gcplt.meschede(basalts, fmt={**fmt})
```

## shervais: Ti-V

```text
shervais(data, fmt=None, opt=None, ax=None)
shervais_diagram(fmt=None, ax=None)
```

- **Axes:** Ti (ppm)/1000, V (ppm). **Arrays:** `[Ti, V]`, both in ppm: the function divides
  Ti by 1000. In the template, plot Ti/1000 yourself.
- **Lines, exact:** Ti/V = 10, 20, 50, 100. From 10 to 20, arc tholeiites; from 20 to 50, MORB,
  continental flood basalts and part of the back-arc basalts; from 50 to 100, ocean-island
  and alkali basalts.
- **Limits:** the colored fields are approximate and overlap. Ti and V are immobile in most
  alteration, but not valid after the crystallization of magnetite. Shervais (1982).

```python
ax = gcplt.shervais(basalts, fmt={**fmt})
```

## cabanis: La-Y-Nb

```text
cabanis(data, fmt=None, opt=None, ax=None)
cabanis_diagram(fmt=None, ax=None)
```

- **Vertices:** La/10, Y/15, Nb/8. **Arrays:** `[La, Y, Nb]`.
- **Fields:** 1A calc-alkali basalts, 1C arc tholeiites, 1B overlap of both; 2A continental
  basalts, 2B back-arc basin basalts (less well defined); 3A alkali basalts from
  intercontinental rift, 3B and 3C enriched and weakly enriched E-type MORB, 3D N-type MORB.
  Cabanis and Lecolle (1989).

```python
ax = gcplt.cabanis(basalts, fmt={**fmt})
```

## mullen: MnO-TiO2-P2O5

```text
mullen(data, fmt=None, opt=None, ax=None)
mullen_diagram(fmt=None, ax=None)
```

- **Vertices:** MnO*10, TiO2, P2O5*10 (from wt%). **Arrays:** `[MnO, TiO2, P2O5]`.
- **Fields:** MORB; OIT and OIA, tholeiites and alkali basalts of ocean islands; IAT and CAB,
  of island arcs; Bon, boninites.
- **Limits:** only for 45-54 wt% SiO2. With a `SiO2` column, a message counts the samples
  outside, but **they are plotted**. The oxides need two or more accurate decimals.
  Mullen (1983).

```python
ax = gcplt.mullen(basalts[basalts["SiO2"].between(45, 54)], fmt={**fmt})
```

## cr_y: Cr-Y

```text
cr_y(data, fmt=None, opt=None, ax=None)
cr_y_diagram(fmt=None, ax=None)
```

- **Axes:** Y, Cr (ppm), logarithmic. **Arrays:** `[Y, Cr]`.
- **Fields:** VAB (volcanic-arc basalts), MORB, WPB. WPB overlaps the other two.
- **Limits:** approximate fields. Accumulated olivine, pyroxene or spinel raises Cr.
  Pearce (1982).

```python
ax = gcplt.cr_y(basalts, fmt={**fmt})
```

## tkp: TiO2-K2O-P2O5

```text
tkp(data, fmt=None, opt=None, ax=None)
tkp_diagram(fmt=None, ax=None)
```

- **Vertices:** K2O, TiO2, P2O5 (wt%), without factors. **Arrays:** `[K2O, TiO2, P2O5]`. Zero
  is valid in one or two of them.
- **Fields:** oceanic, and continental (non-oceanic) basalts.
- **Limits:** fresh basalts, neither alkaline nor fractionated. The authors only used samples
  with A < 20 % in the AFM diagram; it is not checked. Pearce et al. (1975).

```python
ax = gcplt.tkp(basalts, fmt={**fmt})
```

## taktip: rift or plateau, continental basalts

```text
taktip(data, fmt=None, opt=None, ax=None)
taktip_diagram(fmt=None, ax=None)
```

- **Axes:** TiO2/P2O5, K2O/(Na2O + K2O), weight ratios. **Arrays:** the four oxides
  `[TiO2, P2O5, K2O, Na2O]`, not the ratios.
- **Fields:** plateau volcanics above the line, rift volcanics below.
- **Limits:** to compare continental suites, not a general classification. It depends on K2O
  and Na2O, which can be mobile. Chandrasekharam and Parthasarthy (1978), Rickwood (1989).

```python
ax = gcplt.taktip(basalts, fmt={**fmt})
```

# Granites

## pearce_granite: Nb-Y, Ta-Yb, Rb-(Y+Nb), Rb-(Yb+Ta)

```text
pearce_granite(data, kind, fmt=None, opt=None, ax=None)
pearce_granite_diagram(kind, fmt=None, ax=None)
```

| `kind` (mandatory) | x, y (ppm, logarithmic) | Columns |
|---|---|---|
| `"Nb-Y"` | Y, Nb | `Y`, `Nb` |
| `"Ta-Yb"` | Yb, Ta | `Yb`, `Ta` |
| `"Rb-(Y+Nb)"` | Y + Nb, Rb | `Y`, `Nb`, `Rb` |
| `"Rb-(Yb+Ta)"` | Yb + Ta, Rb | `Yb`, `Ta`, `Rb` |

- **Arrays:** `[x, y]`, with the sum already calculated.
- **Fields:** VAG (volcanic arc), syn-COLG (syn-collisional), WPG (within plate), ORG (ocean
  ridge). In `"Nb-Y"`, VAG and syn-COLG share one field.
- **Limits:** plutonic rocks with more than 5 % of modal quartz. There is no field for
  post-collisional granites. Rb can be mobile. Pearce et al. (1984).

```python
granite = pd.DataFrame({"Suite": ["North", "South"] * 3, "Y": [18, 40, 22, 60, 15, 75],
                        "Nb": [9, 45, 11, 60, 8, 70], "Yb": [1.9, 4.2, 2.3, 6, 1.6, 7.5],
                        "Ta": [0.8, 3.5, 1, 4.5, 0.7, 5], "Hf": [4, 9, 4.5, 11, 3.8, 12],
                        "Rb": [90, 180, 120, 210, 85, 240]})     # synthetic
fig, axes = plt.subplots(2, 2, figsize=(11, 9), layout="constrained")
for ax, kind in zip(axes.flat, ["Nb-Y", "Ta-Yb", "Rb-(Y+Nb)", "Rb-(Yb+Ta)"]):
    gcplt.pearce_granite(granite, kind, ax=ax, fmt={**fmt, "legend": False})
axes[0, 0].legend(loc="lower left")
```

## harris: Hf-Rb-Ta

```text
harris(data, fmt=None, opt=None, ax=None)
harris_diagram(fmt=None, ax=None)
```

- **Vertices:** Hf, Rb/30, Ta*3. **Arrays:** `[Hf, Rb, Ta]`.
- **Fields:** volcanic arc, syn-collisional, late and post-collisional, within plate.
- **Limits:** intermediate and acid intrusive rocks. Rb can be mobile. Below Rb/30 = 7.2 %,
  the volcanic-arc and within-plate fields are not divided. Harris et al. (1986).

```python
ax = gcplt.harris(granite, fmt={**fmt})
```

# Adakites

## sr_y: Sr/Y-Y

```text
sr_y(data, fmt=None, opt=None, ax=None)
sr_y_diagram(fmt=None, ax=None)
```

- **Axes:** Y (ppm), Sr/Y. **Arrays:** `[Y, Sr/Y]`. **Columns:** `Sr`, `Y`.
- **Fields:** adakites and Archean TTG; classical arc rocks. They overlap. Defant and Drummond
  (1990), after Martin (1999).

```python
ax = gcplt.sr_y(df, fmt={**fmt})
```

## la_yb: (La/Yb)N-YbN

```text
la_yb(data, fmt=None, opt=None, ax=None)
la_yb_diagram(fmt=None, ax=None)
```

- **Axes:** YbN, (La/Yb)N. **Arrays:** `[YbN, (La/Yb)N]`, already normalized. **Columns:** `La`,
  `Yb` (ppm), normalized by the function.
- **opt:** `normalization` (`"N74"`), the chondrite: `"N74"` (Nakamura, 1974), `"SM89"` (Sun and
  McDonough, 1989), `"MS95"` (McDonough and Sun, 1995), or a dictionary in ppm. The fields
  correspond to `"N74"` and do not move: with another one, a sample can change of field.
- **Limits, both diagrams:** intermediate to felsic arc rocks (SiO2 of 56 wt% or more), not
  basalts as in this synthetic table. Approximate fields. A sample in the adakite field does
  not prove the melting of a subducted plate. Martin (1986).

```python
ax = gcplt.la_yb(df, fmt={**fmt})
ax = gcplt.la_yb(df, fmt={**fmt}, opt={"normalization": {"La": 0.329, "Yb": 0.220}})
```

# Count the samples of each field

The functions do not return the field of each sample. Six modules have the outlines of
their fields as data: `CABANIS_FIELDS`, `MULLEN_FIELDS` and `HARRIS_FIELDS` (ternary, after the
factors), `CR_Y_FIELDS` (use the logarithms), `SHERVAIS_FIELDS` (Ti/1000, V), and
`ADAKITE_FIELDS` (one dictionary for each diagram). They are not part of the public API, so they
can change in other versions. For the other diagrams, do not invent polygons.

```python
from matplotlib.path import Path
from geochem.plt.cabanis import CABANIS_FIELDS   # {field: ((left, top, right), ...)}

def cabanis_field(data):
    """Return the field of each sample, or 'not plotted' as in cabanis()."""
    values = data[["La", "Y", "Nb"]].astype(float)
    # The same samples as the diagram: without missing, infinite, zero or negative values
    valid = (np.isfinite(values) & (values > 0)).all(axis=1).to_numpy()
    field = np.full(len(data), "not plotted", dtype=object)
    field[valid] = "outside"
    x, y = gcplt.convert_abc_to_xy(*(values[valid] / [10, 15, 8]).to_numpy().T)
    for name, corners in CABANIS_FIELDS.items():
        outline = gcplt.convert_abc_to_xy(*np.array(corners, dtype=float).T)
        inside = Path(np.column_stack(outline)).contains_points(np.column_stack([x, y]))
        field[np.flatnonzero(valid)[inside]] = name
    return pd.Series(field, index=data.index)

# The same samples as in the diagram: count the preselected basalts
print(pd.crosstab(basalts["Suite"], cabanis_field(basalts)))
```

**Use the same samples as the diagram**: those of this file leave out missing, infinite, zero, and
negative values (`tkp` and `taktip` accept some zeros). Without this mask, a zero can be counted in a
field although it
is not in the figure. A sample on a line can go to either side. For fields that overlap (`CR_Y_FIELDS`,
`SHERVAIS_FIELDS`, `ADAKITE_FIELDS`), make one column for each field instead.
