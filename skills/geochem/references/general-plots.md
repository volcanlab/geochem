# Generic x-y, Harker, and ternary plots

Contents: `scatter`, `harker`, `ternary`, `triangle_boundary`, `triangle`, `tridata`,
`triangle_lineplot`, `convert_abc_to_xy`. All of them are in `geochem.plt`.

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
        "Rb": (15, 130), "Sr": (520, 150), "Ba": (250, 800), "Zr": (90, 230),
        "Ni": (120, 3)}
t = np.linspace(0, 1, 12)
df = pd.DataFrame({name: a + (b - a) * t for name, (a, b) in ends.items()})
df["Suite"] = ["North", "South"] * 6
gc.preproc(df)
fmt = {"groupby": "Suite", "show": False}
```

## scatter: any two variables

```text
scatter(data, x_col='X', y_col='Y', fmt=None, opt=None, ax=None)
```

- `data`: a DataFrame with the two columns, or `[x, y]`. In arrays, `x_col` and `y_col` are only
  the names of the axes.
- **fmt:** `title` (`"y vs x"`), `groupby` (None), `marker` (`"o"`), `linestyle` (`""`), `ms` (6),
  `legend` (True), `grid` (True), `show` (True).
- **opt:** `dropna` (True), `report` (True): print how many samples have missing values.
  Since 0.9.1.5, the negative/infinite warning still appears once with `report=False`
  in `scatter`, `harker` and `ternary`.
- **Samples without a group** (missing value or blank text): since 0.9.2, in every diagram, they are in
  the group `Others`, in gray and at the end of the legend, with a message. A group of the table with this
  name receives them. Up to 0.9.1.6, a missing group is not plotted and blank text is one more group.
- **Groups that start with `_`**: up to 0.9.1.6 they are plotted but are not in the legend, without a message.
  Since 0.9.2 they are in the legend with their name; the label of their artists has a space before (`" _A"`).
- It does not normalize. Ratios: calculate them in a new column.
- The columns must be numeric: text such as `"<5"` is plotted as categories, not as numbers. Use
  `preproc` before; it converts only the geochemical components. `scatter`
  and `harker` print a warning for each column (not in 0.8.2).

```python
data = df.assign(**{"Rb/Sr": df["Rb"] / df["Sr"]})
ax = gcplt.scatter(data, "SiO2", "Rb/Sr", fmt={**fmt, "title": "", "ms": 8})
ax.set_yscale("log")
ax.set_xlabel("SiO$_2$ (wt%)")
```

## harker: a grid of variation diagrams

```text
harker(data, x_col='SiO2', y_cols=None, fmt=None, opt=None)
```

- **Returns the `Figure`**, not an `Axes`, and has no `ax`. The panels are in `fig.axes`, in the
  order of `y_cols`, in three columns.
- `y_cols=None`: all the major oxides of the table, except `x_col`. `x_col` can be any column, such
  as `"MgO"` for basalts.
- **Mg# on the x-axis (since 0.9.1.6):** `x_col="Mg#"` (or `"#Mg"`) calculates
  100 MgO / (MgO + FeO) in moles from `MgO` and `FeOT`, if the table has no such column. All the
  iron is taken as Fe2+; `opt={"fe2_fraction": 0.85}` changes it. Say in the caption which fraction
  you used. In 0.9.1.5 and older, add the column yourself.
- **fmt:** the keys of `scatter`, except `legend`. `title` is that of the figure. With groups there
  is one legend for all: `legend_loc` (`"lower center"`), `legend_bbox_to_anchor`
  (`(0.5, 0.0)`), `legend_ncol`.
- **opt:** `dropna`, `report`, for each panel.
- **It does not normalize to 100 wt%.** To plot anhydrous values, use `gc.closure` with the ten
  major oxides, and say it in the caption.

```python
fig = gcplt.harker(df, "SiO2", ["MgO", "CaO", "K2O", "Rb", "Sr", "Ni"],
                   fmt={**fmt, "title": "", "ms": 4, "legend_ncol": 2})
for ax, letter in zip(fig.axes, "abcdef"):
    ax.set_title(f"({letter})", loc="left")
fig.set_size_inches(9, 6)
fig.tight_layout(rect=(0, 0.07, 1, 1))      # space for the legend
fig.savefig("harker.png", dpi=300, bbox_inches="tight")
```

For another number of columns, or a style for each group, make the grid with `plt.subplots` and
`scatter`: see [customization.md](customization.md).

## ternary: any three components

```text
ternary(data, columns, fmt=None, opt=None, ax=None)
```

- `columns`: three names, in the order **left, top, right**. `data`: a DataFrame, or `[left, top,
  right]`. The three need the same units, unless the factors convert them.
- **opt:** `factors` (`(1, 1, 1)`), positive numbers that multiply left, top and right; `dropna`
  (True); `report` (True).
- **fmt:** `title` (`""`), `verts` (None: the names with their factors, such as `Ti/100`), `vertsize`
  (12), `triangle` (True), `groupby`, `marker`, `linestyle`, `ms`, `legend`, `show` (True).
- `"triangle": False` adds samples to axes that already have a triangle or a template.
- Negative values are missing, whatever the names of the columns, with a warning. Samples with only zeros are never plotted.

```python
ax = gcplt.ternary(df, ["Rb", "Ba", "Sr"], opt={"factors": (3, 1, 1)},
                   fmt={**fmt, "verts": ("3 Rb", "Ba", "Sr")})
extra = pd.DataFrame({"Rb": [60], "Ba": [500], "Sr": [300]})
gcplt.ternary(extra, ["Rb", "Ba", "Sr"], opt={"factors": (3, 1, 1)}, ax=ax,
              fmt={"triangle": False, "marker": "*", "ms": 14, "show": False})
```

## triangle_boundary: lines and fields

```text
triangle_boundary(points, fmt=None, ax=None)
```

- `points`: two or more `(left, top, right)`, in %, fractions, or any unit, **after** the factors.
  Repeat the first one to close a field.
- **fmt:** `fmt_plt` (added to a solid black line of width 1), `label` (None), `show` (False).
- Write the name of a field with `convert_abc_to_xy` and `ax.text`.

```python
field = [(40, 40, 20), (20, 60, 20), (20, 40, 40), (40, 40, 20)]    # invented example
gcplt.triangle_boundary(field, ax=ax, fmt={"fmt_plt": {"color": "red", "linewidth": 2}})
x, y = gcplt.convert_abc_to_xy(*np.mean(field[:3], axis=0))
ax.text(x, y, "Field", ha="center", va="center", color="red")
```

## Low level: triangle, tridata, triangle_lineplot, convert_abc_to_xy

```text
triangle(fmt=None, ax=None)
tridata(x=None, y=None, z=None, fmt=None, ax=None)
triangle_lineplot(icomp=0, perc=0.5, dl=0.01, fmt=None, returnline=False, ax=None)
convert_abc_to_xy(a, b, c)
```

- `triangle`: the empty triangle. **fmt:** `title` (None), `verts` (`("X", "Y", "Z")`), `vertsize`
  (12), `fmt_plt` (style of the sides), `show` (False). For no names use None
  (in 0.8.2, `("", "", "")`: None gives a TypeError).
- `tridata`: points or lines from three arrays or lists (in 0.8.2, only NumPy arrays): left, top, right. Points with
  infinite values, or with a sum that is not positive, are not plotted, with a message (0.8.2 plots them, even inside the
  triangle). Negative values are a gap, with a warning (in 0.9.0 they plot outside the triangle). It has no groups: call it
  once for each. **fmt:** `fmt_plt`, `fmt_str`,
  `label` (None), `show` (**True**: write `"show": False`).
- `triangle_lineplot`: lines parallel to one side, where the component `icomp` (0 left, 1 top, 2
  right) has the fractions `perc` (from 0 to 1). **Always give `ax` and a color**, or each line has its
  own color (in 0.8.2, its own figure). It returns None, or the points with `returnline=True`: with several values of
  `perc`, a row of NaN separates the lines (0.8.2 returns only the last one). **fmt:** `fmt_plt`, `fmt_str`, `label`, `show` (False).
- `convert_abc_to_xy`: the x, y position in the figure of left, top and right. Use it with any
  artist of Matplotlib: `ax.scatter`, `ax.text`, `ax.annotate`.
- `fmt_plt` **replaces** the default in `triangle`, `tridata` and `triangle_lineplot`: give `marker` and
  `linestyle` with the color. In 0.8.2, these functions also **add keys to your `fmt`**: pass a new
  dictionary each time.

```python
fig, ax = plt.subplots(figsize=(7, 6))
gcplt.triangle(fmt={"verts": ("Rb", "Ba", "Sr"), "title": "Grid at 20 %"}, ax=ax)
for i in range(3):
    gcplt.triangle_lineplot(i, [0.2, 0.4, 0.6, 0.8], ax=ax, fmt={
        "fmt_plt": {"color": "lightgray", "linestyle": "-", "marker": "", "linewidth": 0.7}})
styles = {"North": ("tab:blue", "o"), "South": ("tab:red", "^")}
for name, group in df.dropna(subset=["Rb", "Ba", "Sr"]).groupby("Suite"):
    color, marker = styles[name]
    gcplt.tridata(*group[["Rb", "Ba", "Sr"]].to_numpy().T, ax=ax, fmt={
        "label": name, "show": False,
        "fmt_plt": {"color": color, "marker": marker, "linestyle": "", "ms": 7}})
ax.legend(loc="upper right")
```

Color by a variable in a ternary:

```python
fig, ax = plt.subplots(figsize=(7, 6))
gcplt.triangle(fmt={"verts": ("Rb", "Ba", "Sr")}, ax=ax)
x, y = gcplt.convert_abc_to_xy(df["Rb"], df["Ba"], df["Sr"])
points = ax.scatter(x, y, c=df["SiO2"], cmap="viridis", zorder=3)
fig.colorbar(points, label="SiO$_2$ (wt%)", shrink=0.7)
```
