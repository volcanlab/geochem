# Customization and publication figures

Contents: principle and default colors, style of each group, hidden groups, counting the plotted
samples, logarithmic axes, color by a variable, multi-panel figures, publication settings, names
of the fields, labels of samples, reference data, new diagram with two levels, messages.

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
        "Nb": (6, 12), "Y": (22, 26)}
t = np.linspace(0, 1, 12)
df = pd.DataFrame({name: a + (b - a) * t for name, (a, b) in ends.items()})
df["Suite"] = ["North", "South"] * 6
gc.preproc(df)
df["Sample"] = [f"S{i + 1}" for i in range(12)]
```

## Principle

`fmt` covers the quick changes. For the rest, the functions return normal Matplotlib objects:

| To change | Use |
|---|---|
| Size of the figure | `fig, ax = plt.subplots(figsize=(w, h))` and `ax=ax` |
| Title, labels, limits, scale | `ax.set_title`, `ax.set_xlabel`, `ax.set_xlim`, `ax.set_xscale` |
| Grid | `fmt={"grid": False}` in x-y diagrams |
| Legend | `fmt={"legend": False}` and then `ax.legend(...)` |
| Samples | the lines of `ax.get_lines()` whose label is the name of the group |
| Names of the fields | `ax.texts` |
| Fonts and general style | `plt.rcParams`, before drawing |

**Default colors** of the groups. The groups are sorted (alphabetically, or in the order of the categories),
and take colors **equally spaced along the complete palette**, from the first to the last one: `tab10` for
up to 10 groups, and `viridis` for more. They are not the first colors of `tab10`:

| Groups | Colors of `tab10` (0 to 9) |
|---|---|
| 2 | 0, 9: blue, cyan |
| 3 | 0, 5, 9: blue, brown, cyan |
| 4 | 0, 3, 6, 9: blue, red, pink, cyan |
| 10 | all, in order |

Therefore, **the colors change if the number of groups changes**, for example after a filter. All the groups
of the table count, also those without valid samples (exception: `AFM` in 0.8.2). For figures that must agree, or
for a paper, choose the colors yourself: `style_groups`, or `colors` in `spider`.

## Style of each group

This function works with the high-level functions that return an `Axes`, also the ternary and 3D ones,
**except `spider` and `spiderplot`**: there each sample is a line, and only the first one of the group has a
label. Use their keys `colors` and `markers` ([spider.md](spider.md)).

```python
def style_groups(ax, styles, **legend):
    """Apply Line2D properties to each group and write the legend again."""
    lines = {line.get_label(): line for line in ax.get_lines()}
    for name, style in styles.items():
        lines[str(name)].set(**style)
    ax.legend(handles=[lines[str(name)] for name in styles], **legend)

styles = {"North": {"color": "#0072B2", "marker": "o", "markersize": 7},
          "South": {"color": "#D55E00", "marker": "s", "markersize": 6,
                    "markerfacecolor": "white"}}
fmt = {"groupby": "Suite", "show": False}
ax = gcplt.AFM(df, fmt={**fmt})
style_groups(ax, styles, loc="upper right")
ax = gcplt.pearce_cann(df, "Ti-Zr-Y", fmt={**fmt, "legend": False})
style_groups(ax, styles, loc="upper right")
```

- Common properties: `color`, `marker`, `markersize`, `markerfacecolor`, `markeredgecolor`,
  `markeredgewidth`, `alpha`, `zorder`, `linestyle`.
- Since 0.9.2, the samples without a group are in `"Others"`. Give it a style too: a group that is not in
  `styles` is drawn but is not in the new legend.
- `KeyError`: that group has no valid samples in the diagram, or its name is different. Since 0.9.2, the label
  of a group such as `_A` is `" _A"`, with a space, because Matplotlib hides the labels that start with `_`:
  use it in `styles`.
- Without `groupby` all the samples are the last line: `ax.get_lines()[-1].set(color="red")`.

For `harker`, change each panel and replace the legend of the figure:

```python
fig = gcplt.harker(df, y_cols=["MgO", "CaO", "K2O"], fmt={**fmt, "title": ""})
for ax in fig.axes:
    style_groups(ax, styles)
    ax.get_legend().remove()
fig.legends[0].remove()
fig.legend(*fig.axes[0].get_legend_handles_labels(), loc="lower center", ncol=2)
```

## A group hides another one

The groups are drawn in their sorted order, so the last one is on top. Change it with `zorder`: the
highest is on top. The lines have 2 by default. Smaller, hollow, or transparent markers also help.

```python
ax = gcplt.TAS(df, fmt={**fmt, "legend": False})
style_groups(ax, {"North": {"zorder": 4, "markerfacecolor": "none"},
                  "South": {"zorder": 3, "alpha": 0.6}}, loc="upper left")
```

In the modes `"area"` and `"both"` of `spider`, the smallest areas are already on top.

## Count the plotted samples

**Since 0.9.2**, in `geochem.plt`:

```text
catalog()
collect_messages()
```

Check availability with `hasattr` rather than the unchanged development version.
Use `catalog()["diagrams"]` to select a function, resolve required variants first, and
apply conditional column rules. Do not invent a default for a required `kind`.
Run the diagram inside `with gcplt.collect_messages() as records:`. For each record with
`code` equal to `samples`, count `data["plotted"]` and inspect `data["excluded"]` by
zero-based position, not by index. Harker has one record per panel. Missing groups are
plotted in Others, not exclusions. Do not sum warning counts. The context does not mute
printing or catch exceptions. For filter notices, `data["action"]` distinguishes
`excluded` from `plotted` (null if not applicable). With `dropna=False`, gaps are
passed to Matplotlib but are not points. `nonfinite_coordinate` flags infinities.

For older versions only, use the following approximation.

Many functions, such as `TAS`, `AFM`, `K2O_SiO2` and `shervais`, print nothing if they plot all the samples, and
never print the total. Count the points of the figure. `inside` is less than `drawn` if some samples are
outside the limits of the axes, which happens in `TAS` or after `set_xlim`:

```python
def count_plotted(ax, groups=None):
    """Return the samples drawn, and those inside the axes, in total or for each group."""
    lines = {line.get_label(): line for line in ax.get_lines()}
    chosen = {"All": ax.get_lines()[-1]} if groups is None else {
        str(name): lines.get(str(name)) for name in groups}
    (left, right), (bottom, top) = sorted(ax.get_xlim()), sorted(ax.get_ylim())
    rows = {}
    for name, line in chosen.items():
        x, y = np.array(line.get_data() if line else ([], []), dtype=float)
        drawn = np.isfinite(x) & np.isfinite(y)
        inside = drawn & (x >= left) & (x <= right) & (y >= bottom) & (y <= top)
        rows[name] = {"drawn": drawn.sum(), "inside": inside.sum()}
    return pd.DataFrame(rows).T

ax = gcplt.TAS(df, fmt={**fmt})
counts = count_plotted(ax, df["Suite"].dropna().unique())
print(counts)
print(f"{counts['drawn'].sum()} of {len(df)} samples")
ax = gcplt.shervais(df.assign(V=250), fmt={"show": False})
print(count_plotted(ax))              # without groups: before you add other lines
```

Since 0.9.2, add `"Others"` to the names if there are samples without a group.

Not for the 3D tetrahedron, `harker` (use it in each panel, `fig.axes`), or `spider`, which prints its own count.

## Numbers of a logarithmic axis

Over one or two orders of magnitude, Matplotlib writes few numbers, or writes them as powers. For
1, 2, 5, 10, 20...:

```python
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter

def plain_log_axis(axis, steps=(1, 2, 5)):
    """Write plain numbers in a logarithmic axis: ax.xaxis or ax.yaxis."""
    axis.set_major_locator(LogLocator(base=10, subs=steps))
    axis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:g}"))
    axis.set_minor_formatter(NullFormatter())

ax = gcplt.spider(df, ["Rb", "Ba", "Nb", "Sr", "Zr", "Y"], norm="mantle",
                  fmt={"groupby": "Suite", "show": False})
plain_log_axis(ax.yaxis)
```

Call it after the plot, because the function sets the scale. It is also useful in `pearce_granite` and
`cr_y` (both axes), and in `winchester_floyd`: both axes in `"Zr/TiO2-Nb/Y"`, only x in the two `SiO2`
diagrams, whose y axis is linear. Apply it only to logarithmic axes. For many orders of magnitude, use
`steps=(1,)`.

## Color by a numeric variable

`groupby` is for categories. For a continuous color, draw the template and use `ax.scatter`:

```python
major = gc.closure(df[gc.getnames_major()])
fig, ax = plt.subplots(figsize=(7, 5))
gcplt.k2o_diagram(ax=ax)
points = ax.scatter(major["SiO2"], major["K2O"], c=df["Sr"], cmap="viridis", zorder=3)
fig.colorbar(points, label="Sr (ppm)")
```

With a template, **you** do the work of the high-level function: normalize if necessary, calculate
the ratios and factors, drop the missing values, and use the units of the axes. For a ternary, use
`convert_abc_to_xy` ([general-plots.md](general-plots.md)).

To make classes of a numeric variable, use `pd.cut`:

```python
df["SiO2 class"] = pd.cut(df["SiO2"], [0, 52, 57, 63, 100],
                          labels=["basic", "basaltic andesite", "andesite", "silicic"])
ax = gcplt.scatter(df, "Zr", "Nb", fmt={"groupby": "SiO2 class", "show": False})
```

## Several diagrams in one figure

Use `layout="constrained"`, `"legend": False`, and one legend for the figure:

```python
fig, axes = plt.subplots(2, 2, figsize=(12, 10), layout="constrained")
quiet = {**fmt, "legend": False, "title": ""}
gcplt.TAS(df, fmt={**quiet, "abbrev": True}, ax=axes[0, 0])
gcplt.AFM(df, fmt={**fmt}, ax=axes[0, 1])
gcplt.shand(df, fmt={**quiet}, ax=axes[1, 0])
gcplt.pearce_cann(df, "Ti-Zr-Y", fmt={**quiet}, ax=axes[1, 1])
axes[0, 1].get_legend().remove()                      # or "legend": False (not in 0.8.2)
for ax, letter in zip(axes.flat, "abcd"):
    ax.set_title(f"({letter})", loc="left", fontweight="bold")
handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc="outside lower center", ncol=len(labels))
```

`harker` cannot be a panel. Use `scatter` in each axes:

```python
fig, axes = plt.subplots(1, 4, figsize=(15, 3.5), sharex=True, layout="constrained")
for ax, name in zip(axes, ["MgO", "K2O", "Rb", "Sr"]):
    gcplt.scatter(df, "SiO2", name, ax=ax, fmt={**quiet, "grid": False, "ms": 4})
axes[0].legend(title="Suite")
```

Mixed panels, one of them in 3D: `fig.add_subplot(2, 2, 4, projection="3d")`.

## Publication figures

```python
publication = {"font.family": "sans-serif", "font.size": 8, "axes.titlesize": 8,
               "axes.linewidth": 0.6, "lines.linewidth": 0.8, "legend.fontsize": 7,
               "xtick.direction": "in", "ytick.direction": "in",
               "pdf.fonttype": 42, "savefig.dpi": 600}       # 42: text can be edited
with plt.rc_context(publication):
    fig, ax = plt.subplots(figsize=(90 / 25.4, 80 / 25.4), layout="constrained")   # mm
    gcplt.TAS(df, fmt={**quiet, "ms": 4, "abbrev": True}, ax=ax)
    for text in ax.texts:
        text.set(fontsize=6, color="0.35")
    for line in ax.get_lines():
        if line.get_label().startswith("_"):              # boundaries, not samples
            line.set_linewidth(0.6)
    ax.legend(loc="upper left", frameon=False)
    fig.savefig("figure1.pdf")
    fig.savefig("figure1.png")
```

- Usual widths: about 85-90 mm (one column) and 170-190 mm (two columns). Check those of the journal.
- `bbox_inches="tight"` changes the final size. For an exact width, use `layout="constrained"`
  and save without it. In ternaries with a legend outside, check that nothing is cut.
- Use different markers besides colors, and a palette for color-blind readers, such as `#0072B2
  #D55E00 #009E73 #CC79A7 #E69F00 #56B4E9`.
- In the caption: the diagram and its reference, how the data were normalized, the number of samples,
  and the treatment of detection limits and iron.

## Names of the fields

```python
fig, ax = plt.subplots(figsize=(7, 5))
gcplt.TAS(df, fmt={**quiet}, ax=ax)
for text in ax.texts:
    text.set_visible(False)                  # or text.set_fontsize(8)
ax.text(47, 2, "Basalt", fontstyle="italic")
```

Hide the texts of the diagram **before** you add yours.

## Labels of samples

```python
ax = gcplt.scatter(df, "SiO2", "MgO", fmt={**fmt, "title": ""})
for row in df[df["MgO"] > 6].itertuples():
    ax.annotate(row.Sample, (row.SiO2, row.MgO), xytext=(4, 4),
                textcoords="offset points", fontsize=7)
```

In a diagram that normalizes, such as `TAS`, use the normalized values for the position, not those of
the table: `major = gc.closure(df[gc.getnames_major()])`.

## Compare with reference data

Join the tables, and use one column to separate them. In this way, the colors and the legend
include everything:

```python
reference = df.assign(SiO2=df["SiO2"] - 1, Suite="Literature")     # invented example
both = pd.concat([df, reference], ignore_index=True)
ax = gcplt.TAS(both, fmt={**fmt, "legend": False})
style_groups(ax, {"Literature": {"color": "0.7", "marker": ".", "zorder": 1.5}, **styles})
```

Do not call two times a high-level function on the same `ax`: it draws the fields again. The
exceptions are `scatter`, `spider`, `spiderplot`, and `ternary` with `"triangle": False`.

## A new diagram with two levels

If the user needs it many times, follow the design of the package: a template and a function.
The coordinates have to come from a publication; those of this example are invented.

```python
def my_diagram(fmt=None, ax=None):
    """Draw the fields of the diagram, without data."""
    fmt = {"title": "My diagram (Author, year)", **(fmt or {})}
    if ax is None:
        _, ax = plt.subplots()
    ax.plot([1, 10], [2, 30], "-k")                       # boundary from the publication
    ax.text(2, 20, "Field A", ha="center")
    ax.set(xscale="log", yscale="log", xlabel="Nb/Y", ylabel="Zr/Y", title=fmt["title"])
    return ax


def my_plot(data, fmt=None, opt=None, ax=None):
    """Calculate the ratios and plot the samples."""
    fmt = {"groupby": None, "show": True, **(fmt or {})}
    ax = my_diagram(fmt={"title": fmt["title"]} if "title" in fmt else None, ax=ax)
    ratios = pd.DataFrame({"Nb/Y": data["Nb"] / data["Y"], "Zr/Y": data["Zr"] / data["Y"]})
    ratios = ratios.replace([np.inf, -np.inf], np.nan)
    if fmt["groupby"] in data.columns:
        ratios[fmt["groupby"]] = data[fmt["groupby"]]
    labels = {"title": ax.get_title(), "show": False}
    gcplt.scatter(ratios, "Nb/Y", "Zr/Y", fmt={**fmt, **labels}, opt=opt, ax=ax)
    if fmt["show"]:
        plt.show()
    return ax


ax = my_plot(df, fmt={**fmt})
```

## Messages

The functions use `print`, **always in English**. Explain them in the language of the user. To keep
the messages and show only the important ones:

```python
from contextlib import redirect_stdout
from io import StringIO

messages = StringIO()
with redirect_stdout(messages):
    ax = gcplt.TAS(df.drop(columns="MnO"), fmt={**fmt})
print(messages.getvalue())        # do not discard them without reading
```
