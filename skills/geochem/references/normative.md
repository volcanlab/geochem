# CIPW norm and normative diagrams

Contents: iron, `cipw`, `split_FeOT`, common options, `barker`, `streckeisen_lemaitre`,
`qz_ab_or`, `yoder_tilley`, `yoder_tilley_norm`, `cmas`. `cipw` and `split_FeOT` are in `geochem`;
the diagrams, in `geochem.plt`.

```python
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import geochem as gc
import geochem.plt as gcplt

# Synthetic basalt-rhyolite trend (first value, last value); not real rocks. Only the
# first two samples have "measured" FeO and Fe2O3
ends = {"SiO2": (49, 72), "TiO2": (1.6, 0.3), "Al2O3": (16.5, 14), "FeOT": (10.5, 2.5),
        "MnO": (0.18, 0.06), "MgO": (8, 0.5), "CaO": (10, 1.8), "Na2O": (2.8, 4.2),
        "K2O": (0.7, 3.8), "P2O5": (0.3, 0.08)}
t = np.linspace(0, 1, 12)
df = pd.DataFrame({name: a + (b - a) * t for name, (a, b) in ends.items()})
df["Suite"] = ["North", "South"] * 6
df.loc[:1, "Fe2O3"] = [2.5, 3.0]
df["FeO"] = df["FeOT"] - 0.8998 * df["Fe2O3"]
gc.preproc(df)
fmt = {"groupby": "Suite", "show": False}
```

## First decision: the oxidation state of iron

A norm needs Fe2O3 and FeO separately. The option `iron` is the same in all these functions:

| `iron` | Meaning |
|---|---|
| `None` (default) | Use the measured `FeO` and `Fe2O3`. Both columns are mandatory |
| a number, `0.15` | Fe2O3/FeO weight ratio for all the samples. `0` takes all the iron as FeO |
| a sequence or Series | One ratio for each sample. A Series needs the index of the table. A negative or infinite ratio is missing, with a warning (up to 0.9.1, a ValueError) |
| `"lemaitre_volcanic"`, `"lemaitre_plutonic"` | Equations of Le Maitre (1976), from SiO2 and Na2O + K2O |

It changes the norm (more Fe2O3 gives more quartz or less olivine and nepheline), so
`geochem` never assumes it. If the user did not choose, use the equation of Le Maitre for
the rock type, and **say it in the answer**. With a value of `iron`, the total iron of all the
samples is divided, also where FeO and Fe2O3 were measured.

Do not use a column with *total* iron as Fe2O3 under the name `Fe2O3` with `iron=None`.

## cipw: the norm as a table

```text
cipw(data, iron=None, oxides=None, units='wt', endmembers=False, minor_as_zero=False)
```

- **Columns (wt%):** `SiO2`, `TiO2`, `Al2O3`, `MnO`, `MgO`, `CaO`, `Na2O`, `K2O`, `P2O5`, and iron.
  Other columns are ignored. A NumPy array also works, with `oxides` as the names of its columns.
- **`units`:** `"wt"` (wt%) or `"cation"` (cation norm, Barth-Niggli).
- **`endmembers`:** True gives `di_wo di_en di_fs hy_en hy_fs ol_fo ol_fa` instead of `di hy ol`.
- **`minor_as_zero`:** True takes TiO2, MnO and P2O5 as zero where missing. Tell the user.
- **Returns** a new DataFrame with the same index and always the same columns: `Q C or ab an lc
  ne kp ac ns ks di wo hy ol cs mt hm il tn pf ru ap excess_MgO excess_FeO excess_P2O5`.
- It does not normalize the analyses: in wt%, each row sums to the total of its oxides.
- Samples with a missing oxide are NaN, and a message counts them. A negative or infinite one is missing, with a
  warning, and `minor_as_zero` takes it as zero in TiO2, MnO and P2O5 (in 0.9.0 it does not).
- CO2 is not used, so `an` is too high in rocks with calcite. Alteration also changes the norm.

### Norm of 100 wt% (anhydrous)

**Divide the iron first, and normalize at the end.** `FeOT` expresses all the iron as FeO. When a part
becomes Fe2O3, it gains oxygen, so the mass increases: an analysis closed to 100 with `FeOT` gives a
norm that sums more than 100 (about 0.1 per 1 wt% of Fe2O3), and that excess is not the same in all the
samples. Values in wt% that are compared between samples, such as the differentiation index, need the
same final total.

```python
oxides = ["SiO2", "TiO2", "Al2O3", "Fe2O3", "FeO", "MnO", "MgO", "CaO", "Na2O", "K2O", "P2O5"]

def anhydrous_oxides(data, iron):
    """Return the 11 oxides, with sum 100, and which samples have measured iron."""
    # The equations of Le Maitre use SiO2 and alkalis of the anhydrous analysis
    major = data[gc.getnames_major()].astype(float)
    major = gc.closure(major.where((np.isfinite(major) & (major >= 0)).all(axis=1)))
    parts = gc.split_FeOT(major, iron)
    split = gc.split_FeOT(data, parts["Fe2O3"] / parts["FeO"])     # in the original total
    table = data.reindex(columns=oxides).astype(float)
    measured = table[["Fe2O3", "FeO"]].notna().all(axis=1)          # keep measured iron
    table[["Fe2O3", "FeO"]] = table[["Fe2O3", "FeO"]].where(measured, split)
    valid = (np.isfinite(table) & (table >= 0)).all(axis=1)        # without gaps
    return gc.closure(table.where(valid)), measured

base, measured = anhydrous_oxides(df, "lemaitre_volcanic")
norm = gc.cipw(base)                       # iron=None: the iron is already divided
total = norm.sum(axis=1, min_count=1)      # NaN, not 0, for a sample without a norm
valid = total.notna()
print(f"Norm of {valid.sum()} of {len(df)} samples; {(~valid).sum()} are invalid")
print(f"Of these, {(valid & measured).sum()} have measured iron and "
      f"{(valid & ~measured).sum()} have divided iron")
print(total[valid].round(6).unique())      # 100

# Differentiation index of Thornton and Tuttle (1960)
index = norm[["Q", "or", "ab", "ne", "kp", "lc"]].sum(axis=1, skipna=False)
data = pd.DataFrame({"DI": index, "MgO": base["MgO"], "Suite": df["Suite"]})
ax = gcplt.scatter(data, "DI", "MgO", fmt={**fmt, "title": ""})
ax.set_xlabel("Differentiation index (wt%)")
```

- This keeps the measured FeO and Fe2O3, and divides only the iron of the other samples. If the table
  mixes both cases, say how many there are: part of the difference between samples can come from the
  method. To compare all of them with one criterion, use `gc.cipw(df, iron=...)`, which also replaces
  the measured values, and normalize the result: `norm.div(norm.sum(axis=1), axis=0) * 100`.
- `Fe2O3` counts as measured only if it is ferric iron, with FeO in the same sample. Check the source.
- The normative diagrams accept this table: `gcplt.barker(base.join(df["Suite"]), fmt={**fmt})`. For the
  diagrams alone it is not necessary, because they use proportions.

`or` is a reserved word in Python: write `norm["or"]`, never `norm.or`.

## split_FeOT: Fe2O3 and FeO from total iron

```text
split_FeOT(data, iron, oxides=None)
```

Returns a new DataFrame with `Fe2O3` and `FeO` (wt%). It needs `FeOT`, or both `FeO` and `Fe2O3`.
The equations of Le Maitre also need `SiO2`, `Na2O` and `K2O`.

```python
iron = gc.split_FeOT(df, "lemaitre_plutonic")
print((iron["Fe2O3"] / iron["FeO"]).round(2).tolist())
```

## Common to the normative diagrams

- `barker`, `streckeisen_lemaitre`, `qz_ab_or` and `yoder_tilley` calculate the CIPW norm with `cipw`.
  **`cmas` does not**: it is a projection of the oxides in moles. All of them need the same columns.
- **opt:** `iron` (None), `minor_as_zero` (False), `dropna` (True), and those of each entry.
- **fmt:** ternary keys, or x-y keys in `streckeisen_lemaitre`
  ([list](diagrams-major.md#common-formats-and-options)).
- Arrays have the values of the vertices or axes, already calculated. Then `iron`,
  `minor_as_zero` and the filters cannot be used.

## barker: An-Ab-Or, granitoids and TTG

```text
barker(data, fmt=None, opt=None, ax=None)
barker_diagram(fmt=None, ax=None)
```

- **Vertices:** Ab (left), An (top), Or (right), cation norm. **Arrays:** `[Ab, An, Or]`.
- **Fields:** tonalite, trondhjemite, granodiorite, granite (Barker, 1979; O'Connor, 1965).
- **opt:** `quartz_rich` (False): plot only the rocks with more than 10 % of normative quartz,
  **the condition of the diagram**. If False, a message counts the others.

```python
ax = gcplt.barker(df, fmt={**fmt}, opt={"iron": "lemaitre_plutonic", "quartz_rich": True})
```

## streckeisen_lemaitre: Q'(F')-ANOR

```text
streckeisen_lemaitre(data, fmt=None, opt=None, ax=None)
streckeisen_lemaitre_diagram(fmt=None, ax=None)
```

- **Axes:** ANOR = 100 An/(Or + An); Q' = 100 Q/(Q + Or + Ab + An) above zero, or F' (feldspathoids)
  below zero. **Arrays:** `[ANOR, y]`, where y is Q', or F' with a negative sign.
- It approximates the modal QAPF classification with the norm. It is **not** a QAPF diagram:
  geochem does not have one, and modal data are necessary for it.
- **Fields:** the numbers of QAPF. 2 alkali feldspar granite, 3a syenogranite, 3b monzogranite, 4
  granodiorite, 5a tonalite, 5b calcic tonalite, 6 alkali feldspar syenite, 7 syenite, 8 monzonite,
  9 monzodiorite and monzogabbro, 10a and 10b diorite and gabbro; with `*`, "quartz"; with `'`,
  "foid-bearing"; 11 foid syenite, 12 foid monzosyenite, 13 foid monzodiorite and monzogabbro, 14a
  and 14b foid diorite and gabbro.
- **fmt:** x-y keys; `grid` is off. Streckeisen and Le Maitre (1979).

```python
ax = gcplt.streckeisen_lemaitre(df, fmt={**fmt}, opt={"iron": "lemaitre_plutonic"})
```

## qz_ab_or: granite system

```text
qz_ab_or(data, fmt=None, opt=None, ax=None)
qz_ab_or_diagram(fmt=None, ax=None)
```

- **Vertices:** Ab (left), Q (top), Or (right), wt% norm. **Arrays:** `[Ab, Q, Or]`.
- It has no fields: it compares granitic rocks with experimental minima and eutectics.
- **fmt:** ternary keys, plus `minima` (`("H2O", "dry")`): any of `"H2O"`, `"dry"`, `"An"`, `"F"`, or
  None for only the triangle.
- **opt:** `granitic` (False): plot only the rocks in which ab + or + Q is more than 80 % of the
  **total of the norm, by weight** (not of the three vertices, which always sum 100 %).
- Points compiled by Rollinson (1993), from Tuttle and Bowen (1958) and others.

```python
ax = gcplt.qz_ab_or(df, fmt={**fmt, "minima": ("H2O",)},
                    opt={"iron": "lemaitre_plutonic", "granitic": True})
```

## yoder_tilley: basalt tetrahedron

```text
yoder_tilley(data, kind='3D', fmt=None, opt=None, ax=None)
yoder_tilley_diagram(kind='3D', fmt=None, ax=None)
yoder_tilley_norm(data, opt=None)
```

- **`kind`:** `"3D"`, the tetrahedron Ne-Di-Ol-Qz, or `"2D"`, three triangles (Thompson, 1984), easier
  to read on paper. **Arrays:** `[ne, pl, di, hy, ol, Q]` in wt%, where pl = ab + an.
- With your own `ax` in 3D: `plt.subplots(subplot_kw={"projection": "3d"})`. Rotate it with
  `ax.view_init(elev=20, azim=-60)`.
- **`yoder_tilley_norm`** returns `Ne`, `Di`, `Ol`, `Qz` (%) and `Type`: `Alkali basalt`, `Olivine
  basalt`, `Olivine tholeiite`, `Hypersthene basalt` or `Quartz tholeiite`. **It is the only
  function that names the samples.** Its `opt` has only `iron` and `minor_as_zero`.
- **Limits:** only fresh basalts, preferably with more than 6 wt% MgO. Very sensitive to Na2O and
  to `iron`. The names have no meaning for other rocks. Yoder and Tilley (1962).

```python
basalts = df[df["MgO"] > 6]
ax = gcplt.yoder_tilley(basalts, "2D", fmt={**fmt}, opt={"iron": 0.15})
fig, ax = plt.subplots(figsize=(7, 6), subplot_kw={"projection": "3d"})
gcplt.yoder_tilley(basalts, "3D", fmt={**fmt}, opt={"iron": 0.15}, ax=ax)
print(gcplt.yoder_tilley_norm(basalts, opt={"iron": 0.15})["Type"].value_counts())
```

## cmas: projection from olivine

```text
cmas(data, kind='CS-MS-A', fmt=None, opt=None, ax=None)
cmas_diagram(kind='CS-MS-A', fmt=None, ax=None)
```

- **`kind`:** `"CS-MS-A"` (CaSiO3, Al2O3, MgSiO3, in wt%) or `"Ne-Di-Qz"` (CaAl2O4, diopside, SiO2, in
  moles). **Arrays:** `[C, M, A, S]` in wt%.
- It does not calculate the CIPW norm. The oxides are reduced to C, M, A and S in moles, and projected
  from olivine. `iron` changes M and A.
- The dashed line is the olivine-gabbro plane, from the ideal minerals. The nepheline side is on the
  left, and the hypersthene side on the right, but **it does not separate exactly the samples with
  normative `ne` and `hy`**: magnetite and ilmenite move the points to the left, so rocks with
  several % of normative `hy` and no `ne` can plot on the nepheline side. To know what a sample has, use `cipw`.
- The phase boundaries of the experiments are not drawn.
- **Limits:** only for magmas that coexist with olivine: basalts and ultramafic rocks. Most
  andesites and dacites plot outside of `"Ne-Di-Qz"`, and a message counts them. O'Hara (1968).

```python
ax = gcplt.cmas(basalts, "CS-MS-A", fmt={**fmt}, opt={"iron": "lemaitre_volcanic"})
```
