# Major-element and rock-name diagrams

Contents: common formats, `TAS`, `K2O_SiO2`, `miyashiro`, `AFM`, `jensen`, `shand`, `R1R2`,
`winchester_floyd`. All the functions are in `geochem.plt`.

```python
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import geochem as gc
import geochem.plt as gcplt

# Synthetic basalt-rhyolite trend (first value, last value); not real rocks
ends = {"SiO2": (49, 72), "TiO2": (1.6, 0.3), "Al2O3": (16.5, 14), "FeOT": (10.5, 2.5),
        "MnO": (0.18, 0.06), "MgO": (8, 0.5), "CaO": (10, 1.8), "Na2O": (2.8, 4.2),
        "K2O": (0.7, 3.8), "P2O5": (0.3, 0.08),
        "Zr": (90, 230), "Nb": (6, 12), "Y": (22, 26)}
t = np.linspace(0, 1, 12)
df = pd.DataFrame({name: a + (b - a) * t for name, (a, b) in ends.items()})
df["Suite"] = ["North", "South"] * 6
gc.preproc(df)
fmt = {"groupby": "Suite", "show": False}
```

## Common formats and options

- **x-y keys of `fmt`** and their defaults: `title` (name and author of the diagram),
  `groupby` (None), `marker` (`"o"`), `linestyle` (`""`), `ms` (6), `legend` (True), `grid`,
  `show` (True). `grid` is on, except in `TAS`, `taktip` and `streckeisen_lemaitre`.
- **Ternary keys of `fmt`**: the same without `grid`, plus `vertsize` (12), the font size of
  the vertices.
- Templates only use `title` and `show` (False), and the keys named in each entry.
- **`opt["dropna"]`** (True): leave out the samples without the plotted values.
- **`opt["closure"]`**: normalize the major oxides to 100 wt%. The rules are in section 5 of
  SKILL.md. Arrays are never normalized.
- Infinite values are missing values. The axes grow if a sample plots outside, except in
  `TAS` with `"lemaitre"`. The boundaries do not grow.

## TAS: total alkalis against silica

```text
TAS(data=None, fmt=None, opt=None, ax=None)
tas_diagram(fmt=None, ax=None, scheme='lemaitre')
```

- **Axes:** SiO2, Na2O + K2O (wt%). **Arrays:** `[SiO2, Na2O + K2O]`.
- **Columns:** `SiO2`, `Na2O`, `K2O`; the other major oxides to normalize.
- **fmt:** x-y keys, plus `abbrev` (False): short field names, only in `"lemaitre"`.
- **opt:** `scheme` (`"lemaitre"`), `closure` (True), `dropna` (True). In the template, `scheme`
  is an argument.
- **Schemes:** `"lemaitre"`, volcanic rocks (Le Maitre et al., 1989); `"cox_volcanic"` (Cox et
  al., 1979); `"cox_plutonic"`, plutonic rocks (Wilson, 1989). The Cox fields are
  approximate, because they were digitized.
- **Limits:** fresh rocks. Alteration changes Na2O and K2O: use `winchester_floyd` instead.
  The dashed line in `"lemaitre"` separates alkaline (above) from subalkaline rocks.
- `TAS()` without data draws only the fields.

```python
ax = gcplt.TAS(df, fmt={**fmt, "abbrev": True})
ax = gcplt.TAS(df, fmt={**fmt}, opt={"scheme": "cox_volcanic"})
ax = gcplt.TAS([np.array([50.0, 60.0]), np.array([3.5, 6.0])], fmt={"show": False})
```

## K2O_SiO2: low-K to shoshonitic series

```text
K2O_SiO2(data, scheme='peccerillo', fmt=None, opt=None, ax=None)
k2o_diagram(scheme='peccerillo', fmt=None, ax=None)
```

- **Axes:** SiO2, K2O (wt%). **Arrays:** `[SiO2, K2O]`.
- **Columns:** `SiO2`, `K2O`; the other major oxides to normalize.
- **fmt:** x-y keys. **opt:** `closure` (True), `dropna` (True).
- **Schemes:** `"peccerillo"` (Peccerillo and Taylor, 1976); `"lemaitre"` (Le Maitre et al.,
  1989: low, medium and high K); `"rickwood"` (Rickwood, 1989: gray bands that enclose the
  boundaries of several authors).
- **Limits:** subalkaline volcanic rocks, fresh. The lines end at the last published point.

```python
ax = gcplt.K2O_SiO2(df, scheme="rickwood", fmt={**fmt})
```

## miyashiro: tholeiitic or calc-alkaline

```text
miyashiro(data, fmt=None, opt=None, ax=None)
miyashiro_diagram(fmt=None, ax=None)
```

- **Axes:** SiO2 (wt%), FeOT/MgO. **Arrays:** `[SiO2, FeOT/MgO]` (the ratio, not FeOT).
- **Columns:** `SiO2`, `FeOT`, `MgO`; the other major oxides to normalize SiO2.
- **fmt:** x-y keys. **opt:** `closure` (True), `dropna` (True).
- **Boundary:** SiO2 = 6.4 FeOT/MgO + 42.8 (Miyashiro, 1974). Tholeiitic above,
  calc-alkaline below.
- **Limits:** subalkaline rocks. Single analyses only where the line is solid
  (FeOT/MgO from 2 to 5). The slope of the trend of a suite is a better criterion.

```python
ax = gcplt.miyashiro(df, fmt={**fmt})
```

## AFM

```text
AFM(data=None, fmt=None, opt=None, ax=None)
```

- **Vertices:** A = Na2O + K2O (left), F = FeOT (top), M = MgO (right). **Arrays:** `[A, F, M]`.
- **Columns:** `Na2O`, `K2O`, `FeOT`, `MgO` (wt%). It is not necessary to normalize.
- **opt:** `I&B71` (True): boundary of Irvine and Baragar (1971), tholeiitic above and
  calc-alkaline below; `dropna` (True); `closure` has no effect.
- **fmt, different from the other diagrams:** `title` (`""`), `verts` (`("A", "F", "M")`),
  `vertsize` (12), `groupby`, `fmt_plt`, `fmt_str`, `show` (True). After 0.8.2, also `marker`
  (`"o"`), `linestyle` (`""`), `ms` (6), `legend` (True), and `verts` can be None.
  - `fmt_plt` is a dictionary for `ax.plot`. It replaces the default, so always give `marker` and
    `linestyle`: with only `{"ms": 8}` you get a line without markers. After 0.8.2, if you
    also give `marker`, `linestyle` or `ms`, it is added to them.
  - Do not put `color` in `fmt_plt` with `groupby`: each group has its color (TypeError in 0.8.2; a
    message later). To change the colors, use `style_groups` (SKILL.md, section 7).
  - `fmt_str`, such as `"r^"`, replaces `fmt_plt`. With groups, its color is not used.
- Samples with only zeros are not plotted. After 0.8.2, nor those with a negative value, with a message.
- **In version 0.8.2** (corrected later):
  - `marker`, `ms`, `linestyle` and `legend` are **ignored**, and also `fmt_str` with a DataFrame
    without groups: use `fmt_plt`. `ax.get_legend().remove()` removes the legend.
  - `AFM` adds its default keys to your `fmt` and `opt`: **pass new dictionaries**, `{**fmt}`.
  - Colors are assigned after dropping samples. If a group loses all of them, the other groups can
    have a color that is different from that of the other diagrams.
  - Negative values are plotted, and infinite values in arrays plot in the vertex A: remove them before.

```python
ax = gcplt.AFM(df, fmt={**fmt, "fmt_plt": {"marker": "s", "linestyle": "", "ms": 5}})
ax = gcplt.AFM(df, fmt={**fmt}, opt={"I&B71": False})
ax = gcplt.AFM(fmt={"show": False})       # without data: only the diagram
```

## jensen: cation plot

```text
jensen(data, fmt=None, opt=None, ax=None)
jensen_diagram(fmt=None, ax=None)
```

- **Vertices:** Al (left), Fe(total) + Ti (top), Mg (right), in cation %. **Arrays:** the
  cations `[Al, Fe + Ti, Mg]`, not the oxides.
- **Columns:** `Al2O3`, `FeOT`, `TiO2`, `MgO` (wt%), converted by the function.
- **fmt:** ternary keys (template: `vertsize`). **opt:** `dropna` (True).
- **Limits:** subalkaline volcanic rocks, including komatiites and altered rocks. Not for
  alkaline rocks. The limit of ultramafic komatiite is that of Jensen and Pyke (1982).
- Use a figure of 7 x 6 inches or larger: some field names are small.

```python
fig, ax = plt.subplots(figsize=(8, 6.5))
gcplt.jensen(df, fmt={**fmt}, ax=ax)
```

## shand: alumina saturation

```text
shand(data, fmt=None, opt=None, ax=None)
shand_diagram(fmt=None, ax=None)
```

- **Axes:** A/CNK = Al2O3/(CaO + Na2O + K2O), A/NK = Al2O3/(Na2O + K2O), molar.
  **Arrays:** `[A/CNK, A/NK]`.
- **Columns:** `Al2O3`, `CaO`, `Na2O`, `K2O` (wt%). It is not necessary to normalize.
- **fmt:** x-y keys, plus `is_line` (False): the line A/CNK = 1.1 between I-type and S-type
  granites (Chappell and White, 1974).
- **opt:** `apatite` (False): subtract the CaO of apatite, only in A/CNK. It needs `P2O5`;
  `dropna` (True).
- **Limits:** mainly granitoids. Fields of Shand (1927), as in Maniar and Piccoli (1989).

```python
ax = gcplt.shand(df, fmt={**fmt, "is_line": True}, opt={"apatite": True})
```

## R1R2: De la Roche

```text
R1R2(data, scheme='volcanic', fmt=None, opt=None, ax=None)
R1R2_diagram(scheme='volcanic', fmt=None, ax=None)
```

- **Axes:** R1 = 4Si - 11(Na + K) - 2(Fe + Ti), R2 = 6Ca + 2Mg + Al, in millications.
  **Arrays:** `[R1, R2]`.
- **Columns:** `SiO2`, `TiO2`, `Al2O3`, `FeOT`, `MgO`, `CaO`, `Na2O`, `K2O` (wt%), all mandatory.
- **fmt:** x-y keys. **opt:** `closure` (**False**), `dropna` (True). Use `closure` to compare
  samples with different volatile contents.
- **Schemes:** names of `"volcanic"` or `"plutonic"` rocks.
- **Limits:** approximate boundaries, digitized; no fields for R1 below 0.

```python
ax = gcplt.R1R2(df, scheme="plutonic", fmt={**fmt}, opt={"closure": True})
```

## winchester_floyd: altered volcanic rocks

```text
winchester_floyd(data, kind, fmt=None, opt=None, ax=None)
winchester_floyd_diagram(kind, fmt=None, ax=None)
```

| `kind` (mandatory) | x, y | Columns |
|---|---|---|
| `"Zr/TiO2-Nb/Y"` | Nb/Y (log), Zr/TiO2 (log) | `Zr`, `Nb`, `Y` (ppm), `TiO2` (wt%) |
| `"SiO2-Nb/Y"` | Nb/Y (log), SiO2 | `Nb`, `Y`, `SiO2` |
| `"SiO2-Zr/TiO2"` | Zr/TiO2 (log), SiO2 | `Zr`, `TiO2`, `SiO2` |

- **Arrays:** `[x, y]` with the values of the axes, where Zr/TiO2 is
  Zr (ppm) / (10000 TiO2 (wt%)).
- **fmt:** x-y keys. **opt:** `closure` (True, only for SiO2), `dropna` (True).
- **Limits:** the first one is the best for altered rocks, since SiO2 can be mobile. For
  fresh rocks prefer `TAS`. The boundaries are approximate. Samples with zero or negative
  values are not plotted. Do not mix it with the later version of Pearce, which uses Zr/Ti.

```python
fig, axes = plt.subplots(1, 3, figsize=(17, 5), layout="constrained")
for ax, kind in zip(axes, ["Zr/TiO2-Nb/Y", "SiO2-Nb/Y", "SiO2-Zr/TiO2"]):
    gcplt.winchester_floyd(df, kind, ax=ax, fmt={**fmt, "legend": False, "title": kind})
axes[0].legend()
```
