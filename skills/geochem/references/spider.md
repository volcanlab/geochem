# Spider and REE diagrams

Contents: functions, lists of elements, normalization, modes, colors, what is done to the
data, gaps, K Ti P from oxides, several calls on one axes, highlighting samples, own
normalization.

```python
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import geochem as gc
import geochem.plt as gcplt

# Synthetic trace-element trend (first value, last value); not real rocks
ends = {"K2O": (0.7, 2.5), "TiO2": (1.6, 0.7), "P2O5": (0.3, 0.15), "Rb": (15, 80),
        "Ba": (250, 650), "Th": (1.5, 8), "Nb": (6, 11), "La": (12, 27), "Ce": (27, 55),
        "Sr": (520, 300), "Nd": (16, 23), "Zr": (90, 180), "Sm": (3.8, 4.4),
        "Eu": (1.25, 1), "Gd": (3.9, 4.1), "Tb": (0.62, 0.65), "Y": (22, 24),
        "Yb": (2, 2.4), "Lu": (0.3, 0.37)}
t = np.linspace(0, 1, 12)
df = pd.DataFrame({name: a + (b - a) * t for name, (a, b) in ends.items()})
df["Suite"] = ["North", "South"] * 6
gc.preproc(df)
df["Sample"] = [f"S{i + 1}" for i in range(12)]
```

## Functions (in `geochem.plt`)

```text
spider(data, elements=None, norm='chondrite', fmt=None, opt=None, ax=None)
spiderplot(data, elements=None, fmt=None, opt=None, ax=None)
spider_norm(data, elements=None, values=None)
```

- `spider`: normalizes and plots. `spiderplot`: plots values that are ready, without
  normalizing. `spider_norm`: only calculates the normalized table.
- **Always give `elements`**: the names, in the order of the x-axis. The signature says `elements=None`, but
  without a list `spider` and `spiderplot` raise a ValueError, and `spider_norm` returns None.
- `data`: a DataFrame in ppm, or a 2D array (samples x elements).
- Text in the columns, such as `<3`, raises a ValueError: run `gc.preproc(df)` before.
- `spider` and `spiderplot` return the `Axes`, with a logarithmic y-axis.

```python
ree = [name for name in gc.getnames_REE() if name in df.columns]
fig, ax = plt.subplots(figsize=(9, 5), layout="constrained")
gcplt.spider(df, ree, norm="chondrite",
             fmt={"groupby": "Suite", "title": "REE", "show": False}, ax=ax)
```

## Elements and normalization

- `gc.getnames_trace()`: `Cs Rb Ba Th U Nb K La Ce Pb Pr Sr P Nd Zr Sm Eu Ti Dy Y Yb Lu`.
- `gc.getnames_REE()`: `La` to `Lu`, with `Pm`, which has no normalization value and is left out.
- You can use any list and order. Use only elements with data for a clean figure.
- `norm`, from Sun and McDonough (1989): `"chondrite"` (C1), `"mantle"` (primitive mantle),
  `"nmorb"` (N-type MORB), `"oib"` (average ocean island basalt).
- REE: usually chondrite. Multi-element: usually primitive mantle or N-MORB. The default is
  always `"chondrite"`: write `norm` explicitly, and name it in the caption.

## Modes: samples, areas, or both

| `fmt["mode"]` | Draws |
|---|---|
| `"samples"` (default) | one line with markers for each sample |
| `"area"` | the area from the minimum to the maximum of each element, for each group |
| `"both"` | the area, and a thin line for each sample |
| `{"North": "area"}` | a mode for some groups; the others use `"samples"` |

The area is **not a statistical interval**: one anomalous sample makes it wider. Say how many
samples each area has (the function prints it). Without `groupby` there is one area for all.

```python
elements = [name for name in gc.getnames_trace() if name in df.columns]
ax = gcplt.spider(df, elements, norm="mantle", fmt={
    "groupby": "Suite", "show": False,
    "mode": {"North": "area", "South": "both"},
    "colors": {"North": "gray", "South": {"area": "gold", "line": "darkorange"}},
})
```

## Format keys

| `fmt` | Default | Meaning |
|---|---|---|
| `title` | `""` | title |
| `groupby` | None | column for the colors and the areas. Since 0.9.2, samples without a group are in `Others`, a valid key of `mode` and `colors` |
| `mode` | `"samples"` | see above |
| `colors` | None | `{group: color}` or `{group: {"area": color, "line": color}}`. Needs `groupby` |
| `markers` | None | list of markers, one for each group, or for each sample without groups |
| `markersize` | None | size: 6, or 4 in `"both"` |
| `fmt_plt` | None | arguments of `ax.plot` for all the samples. It replaces `groupby` |
| `label` | None | label of the samples of `fmt_plt`, or of the area without groups |
| `note` | True | note under the axes that explains dashed lines, areas and hollow markers |
| `show` | True | call `plt.show()` |

- `marker`, `ms`, `linestyle`, `legend` and `grid` are ignored here. To remove the legend:
  `ax.get_legend().remove()`.
- **Set the style of the groups with `colors` and `markers`, not with `style_groups`** (SKILL.md): each sample is a
  line, and only the first one of each group has a label, so that function would change one sample.
- `"line"` in `colors` has no effect in the groups with the mode `"area"`, which have no lines, and
  `"area"` has none in the mode `"samples"`. A message says it.
- `markers` has the order of the groups: alphabetical, not that of `colors`.

Without `groupby`, each sample has a color but **no legend**. To name every sample:

```python
ax = gcplt.spider(df.head(4), ree, fmt={"groupby": "Sample", "show": False})
```

## What is done to the data

Everything is printed. Read it, and tell the user what matters.

| `opt` | Default | Effect |
|---|---|---|
| `drop_nonpositive` | True | zeros are missing (the axis is logarithmic). Negative values always are, with a warning; in 0.9.0, only with this option |
| `drop_empty` | True | elements without any value are left out of the axis |
| `bridge_gaps` | True | a **dashed** line joins the values at both sides of a gap: it is not data |
| `max_gap` | None | maximum number of consecutive missing elements to join. None: all; 0: none |
| `calc_from_oxides` | False | estimate K, Ti, P from K2O, TiO2, P2O5 (hollow markers) |
| `dropna` | False | plot only the samples with all the elements of the axis |
| `as_reported` | False | turn off all of the above |
| `report` | True | print what was done; since 0.9.1.5, negative or infinite values are reported even when False |

- `dropna=True` with an element that few samples have leaves an almost empty figure.
- An empty element disappears from the axis, and its neighbors are joined with a solid
  line. Say which elements were left out.
- `calc_from_oxides`: K = 8302 K2O, Ti = 5995 TiO2, P = 4364 P2O5 (ppm from wt%). They are
  estimates, not measurements. Use it only if the user wants it, and say it in the caption.

```python
gaps = df.copy()
gaps.loc[::3, ["Sr", "Nd"]] = np.nan
ax = gcplt.spider(gaps, elements, norm="nmorb", opt={"max_gap": 1},
                  fmt={"groupby": "Suite", "show": False})
ax = gcplt.spider(df, gc.getnames_trace(), norm="mantle", opt={"calc_from_oxides": True},
                  fmt={"groupby": "Suite", "show": False})
```

## Highlight samples, or add a reference

Several calls can use the same `ax`: the elements are merged in order. Use the same `norm`,
draw your own lines after the last call. Turn off the note or the adjustment report if
they repeat. Since 0.9.1.5, each call still warns about any negative or infinite inputs.

```python
from geochem.parameters import getvalues_SM89

fig, ax = plt.subplots(figsize=(9, 5), layout="constrained")
gcplt.spider(df, elements, norm="mantle", ax=ax, opt={"report": False},
             fmt={"mode": "area", "label": "All samples", "show": False,
                  "fmt_plt": {"color": "gray"}})
gcplt.spider(df[df["Sample"] == "S1"], elements, norm="mantle", ax=ax,
             opt={"report": False},
             fmt={"label": "S1", "show": False,
                  "fmt_plt": {"color": "crimson", "marker": "o", "linestyle": "-"}})
oib, mantle = getvalues_SM89("oib"), getvalues_SM89("mantle")
ax.plot(elements, [oib[name] / mantle[name] for name in elements], "k--", label="OIB")
ax.legend()
ax.set_ylim(1, 1000)
```

If the values cover only one or two orders of magnitude, the axis can have too few numbers. See
"Numbers of a logarithmic axis" in [customization.md](customization.md).

## Your own normalization

Use `spider_norm` with a dictionary `{element: ppm}`, and then `spiderplot`. Take the values from
a publication, and cite it. Elements without a value in the dictionary are left out.

```python
values = getvalues_SM89("nmorb")               # or {"La": ..., "Ce": ...} from your source
table = gcplt.spider_norm(df, elements=ree, values=values)
table["Suite"] = df["Suite"]                   # spider_norm returns only the elements
ax = gcplt.spiderplot(table, ree, fmt={"groupby": "Suite", "show": False})
ax.set_ylabel("Rock / N-MORB")
```

Anomalies are not calculated by geochem. Do it with the normalized table, for example
Eu/Eu* = EuN / sqrt(SmN GdN):

```python
n = gcplt.spider_norm(df, ["Sm", "Eu", "Gd"], getvalues_SM89("chondrite"))
eu_anomaly = n["Eu"] / np.sqrt(n["Sm"] * n["Gd"])
```
