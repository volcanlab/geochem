# Water analyses: Piper, Stiff, thermal waters, geothermometers

**They need geochem 0.9.0 or later** (`hasattr(gcplt, "piper")`). Contents: data and units,
charge balance, `piper`, `piper_facies`, `stiff`, `cl_so4_hco3`, `cl_li_b`, `na_k_mg`, `geothermometers`, `maturity_index`.

```python
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import geochem as gc
import geochem.plt as gcplt

# Synthetic mixtures of a cold and a thermal water, in mg/L; not real waters
cold = {"Ca": 40, "Mg": 12, "Na": 15, "K": 3, "Cl": 10, "SO4": 25, "HCO3": 178,
        "Li": 0.02, "B": 0.05}
deep = {"Ca": 20, "Mg": 0.05, "Na": 900, "K": 110, "Cl": 1400, "SO4": 100, "HCO3": 85,
        "Li": 8, "B": 25}
t = np.linspace(0, 1, 12)
waters = pd.DataFrame({name: cold[name] + (deep[name] - cold[name]) * t for name in cold})
waters["Area"] = ["North", "South"] * 6
fmt = {"groupby": "Area", "show": False}
```

## Data: names, units, missing values

- **Columns:** `Ca Mg Na K Cl SO4 HCO3`, and `CO3` if it was measured; `Li` and `B` for `cl_li_b`. Exact names:
  rename `HCO3-`, `Ca2+`, `Cl (mg/L)` before. A table with the ions in the rows: transpose it.
- **Units: mg/L.** `piper`, `stiff` and the balance also accept `"units": "meq/L"`; the ternaries of thermal waters
  only mass. mg/kg (ppm) is practically mg/L in dilute waters; in brines, mg/L = mg/kg x density (kg/L).
  No function detects wrong units: read them in the source. Li and B are often in ug/L (ppb).
- **`preproc` is not necessary**: these functions read text such as `"<0.1"`. `preproc` does not convert `HCO3`, `CO3`
  or `B`, and after it the values below the limit can no longer be counted.
- **`censored`**: `"half"` (default) takes `<x` as x/2; `"missing"`, as missing. A message counts them: tell the user.
- **A missing ion is not zero.** A sample without a necessary ion, or with an unreadable text, is not plotted, and a message
  says how many and why. A negative or infinite value is a missing one, with a warning (in 0.9.0, also in `CO3` it leaves out the
  sample). If `CO3` is missing in a sample, it is plotted without it, with a warning.
- **Never write HCO3 = 0 to plot more samples without asking.** Acid waters (pH under about 4.5) often lack HCO3; zero
  is a reasonable assumption only there, and the figure must say it.
- **Bicarbonate or alkalinity? Ask, or read the source.** They are two different cases:
  - *HCO3 and CO3, measured or calculated by speciation*: give both columns. Valid in every function.
  - *Total alkalinity as HCO3* (as CaCO3: multiply it by 1.219): give it as `HCO3`, **without `CO3`**, which it already
    includes. In `piper`, `stiff` and `ion_balance` (equivalents) it is valid if other species contribute little: not with a pH
    over about 9.5, or much borate, silicate, sulfide or organic acids. In **`cl_so4_hco3` (mass) CO3 must also be negligible**:
    the alkalinity counts each CO3 twice. With a pH over about 9, use speciated HCO3 and CO3 instead.
- **Arrays:** in the order of the signature of each entry, that of the names (`[Na, K, Mg]`), never that of the vertices.

## Units and charge balance

```text
water_meq(data, ions=None, censored='half')
ion_balance(data, units='mg/L', extra=(), tolerance=5, censored='half')
```

- `water_meq`: a new table in meq/L. `ions`: some of the names in `getvalues_ions()`; by default, those in the table.
- `ion_balance`: a table with `Cations`, `Anions` (meq/L) and `CBE` = 100 (cations - anions)/(cations + anions), in %. It
  needs the seven major ions. `extra` adds others: `["Li", "F", "NO3", "NH4", "Br", "Sr"]`. No sample is removed.
- `tolerance` (5 %) is a common choice, not a standard. A poor balance can come from an ion that is not included (H+, Al,
  Fe, NH4), and a good one does not prove that the analysis is correct.
- **Arrays:** `[Ca, Mg, Na, K, Cl, SO4, HCO3]`, and `CO3` as an optional eighth one.

```python
balance = gc.ion_balance(waters, extra=["Li"])
print(balance["CBE"].abs().max().round(1))
meq = gc.water_meq(waters)
```

## piper: proportions of the major ions

```text
piper(data, fmt=None, opt=None, ax=None)
piper_diagram(fmt=None, ax=None)
piper_coordinates(data, units='mg/L', censored='half')
piper_facies(data, units='mg/L', censored='half')
```

- **Fields:** triangle of the cations (Ca, Mg, Na + K), of the anions (HCO3 + CO3, SO4, Cl), in % of the meq, and a diamond.
- **fmt:** `title`, `vertsize` (10), `grid` (True: lines every 20 %), `facies` (False: limits of Back, 1966), `groupby`,
  `marker`, `linestyle`, `ms`, `legend`, `show` (True).
- **opt:** `units` (`"mg/L"`), `censored`, `tolerance` (5, None to skip it), `drop_unbalanced` (False: only warns), `dropna`,
  `report`. Since 0.9.1.5, `report=False` hides the sample report, not the warning about
  negative or infinite concentrations. This also applies to the water ternaries.
- `piper_facies` returns the names for each sample: `Cation type`, `Anion type` (triangles), `Cation facies`, `Anion facies`
  (diamond). `piper_coordinates` returns the percentages and `x_cation y_cation x_anion y_anion x_diamond y_diamond`,
  the positions in the axes of `piper_diagram`.
- It does not show the concentrations. A straight line does not prove mixing.
- **Each group is three lines**, and only the first one has the name: `style_groups` (SKILL.md) changes only one. Use:

```python
def style_piper(ax, styles, **legend):
    """Apply Line2D properties to the three lines of each group of piper."""
    lines = list(ax.get_lines())
    first = {line.get_label(): i for i, line in enumerate(lines)}
    for name, style in styles.items():
        for line in lines[first[str(name)]:first[str(name)] + 3]:
            line.set(**style)
    ax.legend(handles=[lines[first[str(name)]] for name in styles], **legend)

ax = gcplt.piper(waters, fmt={**fmt, "facies": True, "legend": False})
style_piper(ax, {"North": {"color": "#0072B2", "marker": "o"},
                 "South": {"color": "#D55E00", "marker": "s"}}, loc="upper right")
types = gcplt.piper_facies(waters)
print(pd.crosstab(types["Anion type"], waters["Area"]))

xy = gcplt.piper_coordinates(waters)               # full control: size = concentration
fig, ax = plt.subplots(figsize=(8.5, 8))
gcplt.piper_diagram(fmt={"title": "Size: Cl"}, ax=ax)
for field in ("cation", "anion", "diamond"):
    ax.scatter(xy[f"x_{field}"], xy[f"y_{field}"], s=waters["Cl"] / 10, alpha=0.6, zorder=3)
```

## stiff: a polygon for each water

```text
stiff(data, fmt=None, opt=None)
stiff_sample(data, fmt=None, opt=None, ax=None)
stiff_diagram(fmt=None, ax=None)
```

- **`stiff` returns the `Figure`**, with a panel for each sample, and has no `ax`. More than 100 samples, or none that can
  be drawn, raise a ValueError: select some.
- Rows: Na + K and Cl, Ca and HCO3 (+ CO3), Mg and SO4, in meq/L.
- **fmt of `stiff`:** `title`, `label` (column with the names; by default `Sample` or the index), `groupby`, `scale`
  (`"common"`; `"sample"` for one scale in each panel, whose **widths cannot be compared**; or a number in meq/L), `ncols` (3),
  `labelsize` (9), `fmt_plt` (style of the polygon), `legend`, `show` (True).
- **opt:** as in `piper`, without `dropna`.
- `stiff_sample` draws one sample: a row (`waters.loc[3]`), a dictionary, or a list of numbers. fmt: `title`, `labels`,
  `labelsize`, `scale` (`"sample"` or a number), `fmt_plt`, `show`. To compare several, give all of them the same `scale`.

```python
fig = gcplt.stiff(waters.iloc[[0, 5, 11]], fmt={**fmt, "title": "Same scale"})
fig, axes = plt.subplots(1, 2, figsize=(10, 3), layout="constrained")
for ax, row in zip(axes, (0, 1)):
    gcplt.stiff_sample(waters.loc[row], ax=ax, fmt={
        "title": f"Water {row}", "scale": 10, "fmt_plt": {"facecolor": "tab:orange"},
        "show": False})
```

## cl_so4_hco3: types of thermal waters

```text
cl_so4_hco3(data, fmt=None, opt=None, ax=None)
cl_so4_hco3_diagram(fmt=None, ax=None)
```

- **Vertices:** SO4 (left), Cl (top), HCO3 (right), in **mass**, not meq. **Arrays:** `[Cl, SO4, HCO3]`, and optional `CO3`.
- `CO3` is added as the HCO3 with the same carbon (x 1.0168): a choice of geochem. `HCO3` must then be bicarbonate, not alkalinity.
- `samples have a pH over 9 and no CO3`: if `HCO3` is an alkalinity, these points are too close to HCO3. The function sees only
  columns such as `pH` or `pH_lab`; with arrays or without pH, check it yourself.
- The names (mature, volcanic, steam-heated, peripheral) are **qualitative, without limits**: do not classify by the
  distance to a name, and do not draw limits. `"labels": False` removes them.
- **Check the pH**: an acid water can plot next to "Mature waters".
- **fmt:** ternary keys, plus `verts` and `labels`. **opt:** `censored`, `dropna`, `report`.

```python
ax = gcplt.cl_so4_hco3(waters, fmt={**fmt, "labels": False})
```

## cl_li_b: origin of thermal waters

```text
cl_li_b(data, fmt=None, opt=None, ax=None)
cl_li_b_diagram(fmt=None, ax=None)
```

- **Vertices:** Li (left), Cl/100 (top), B/4 (right). The function divides the values. **Arrays:** `[Cl, Li, B]`.
- **opt:** `trace_units`: units of Li and B, `"mg/L"` (default) or `"ug/L"`; Cl is always in mg/L. `censored`, `dropna`, `report`.
- `Li or B is larger than Cl in n samples`: a reason to check the units in the source, **not a proof that they are wrong**.
  It is real in some waters poor in Cl. Do not change `trace_units` only for this message.
- **fmt:** ternary keys, plus `verts`. It has no fields nor points of rocks: do not invent them.

```python
ppb = waters.assign(Li=1000 * waters["Li"], B=1000 * waters["B"])
ax = gcplt.cl_li_b(ppb, fmt={**fmt}, opt={"trace_units": "ug/L"})
```

## na_k_mg: equilibrium with the rock, and geothermometers

```text
na_k_mg(data, fmt=None, opt=None, ax=None)
na_k_mg_diagram(fmt=None, ax=None)
na_k_mg_equilibrium(temperature)
geothermometers(data, censored='half')
maturity_index(data, censored='half')
```

- **Vertices:** K/100 (left), Na/1000 (top), square root of Mg (right). The function calculates them. **Arrays:** `[Na, K, Mg]`.
- **Solid curve:** full equilibrium, 60-340 deg C. **Dashed:** maturity index MI = 2.0. Both are calculated from equations.
- **fmt:** ternary keys, plus `verts`, `labels`, and `temperatures` (marks in deg C, from 60 to 340; None for no marks).
  **Since 0.9.1:** `isotherms=True` adds both families at those temperatures (off by default); this works with `na_k_mg_diagram` too.
  Blue dots indicate K-Na; orange dash-dots, K-Mg. Set `temperatures=None` to omit marks and isotherms.
  **opt:** `censored`, `dropna`, `report`.
- `geothermometers` returns `T(K-Na)` and `T(K-Mg)` in deg C (Giggenbach, 1988); `maturity_index`, a Series. About 2.66 is
  equilibrium; **under 2.0 the water is immature and T(K-Na) is not reliable**. The limit is a rough guide.
- **The sense of the difference matters.** T(K-Mg) < T(K-Na) lowers the MI (mixing, or adjustment near the surface). T(K-Mg) >
  T(K-Na) gives MI > 2.66, beyond the curve: it is discordant, not immature, nor "more mature". Check Mg next to its
  detection limit, and boiling.
- **They give a number for almost any water**, also cold springs. Use them only with a pH near neutral, and Na-Cl or Na-HCO3
  waters; not with acid sulfate waters. The functions do not check it. Report T with its MI.
- **Mg = 0**: usually below the detection limit. These samples are not plotted, and MI and T(K-Mg) are NaN, with a message.
  T(K-Na) remains. Write `"<0.1"` only if the source gives the limit: half of it decides the position.
- In brines, divide mg/L by the density (it changes Mg^0.5, K-Mg and MI, not K-Na). Dilution also moves the points.
- **Provenance:** Giggenbach (1988), eqs. 24 and 25 for the geothermometers and eq. 28 for MI (p. 2761).
  MI = 2.0 is a rough guideline (p. 2763); the two families of isotherms are shown in Fig. 9 (p. 2758).
  The repository's Na-K-Mg tutorial demonstrates the Láscar Mg-corner zoom and the effect of Mg at Broadlands 11.
- `na_k_mg_equilibrium(t)` returns points of the curve (left, top, right, in %), for `triangle_boundary`.

```python
ax = gcplt.na_k_mg(waters, fmt={**fmt, "temperatures": [100, 150, 200, 250, 300]})
k, na, mg = gcplt.na_k_mg_equilibrium(200).iloc[0]            # K-Na isotherm of 200 deg C
gcplt.triangle_boundary([(0, 0, 1), (k, na, 0)], ax=ax,
                        fmt={"fmt_plt": {"color": "red", "linestyle": ":"}})

result = gc.geothermometers(waters).join(gc.maturity_index(waters))
print(result[result["MI"] >= 2].round(1))
```
