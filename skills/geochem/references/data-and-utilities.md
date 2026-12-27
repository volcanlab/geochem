# Data, cleaning, and numerical tools

Contents: loading a table, names and units, `preproc`, FeOT, closure, moles and cations, lists of
names, reference values, log-ratios (`geochem.coda`).

```python
import numpy as np
import pandas as pd
import geochem as gc
```

`geochem.plt` also has `preproc`, `closure`, `calculate_FeOT`, `molar_proportions`, `cation_percent`, and
the four `getnames_*`. They are the same functions. For water analyses (units in meq/L, charge balance), see
[waters.md](waters.md).

## Load and rename

```python
from io import StringIO

# A file with semicolons, decimal commas, units, and total iron as Fe2O3 (synthetic)
text = StringIO("""Sample;SiO2 (wt%);Fe2O3T (wt%);MgO (wt%);Nb_ppm
A1;50,2;11,0;7,1;<0,5
A2;55,8;8,9;4,2;4,1
""")
df = pd.read_csv(text, sep=";", decimal=",")
df.columns = df.columns.str.replace(r"[\s_]*\(?(wt%|ppm)\)?$", "", regex=True)
for name in ["Nb"]:                 # columns with text that you checked: decimal commas
    df[name] = df[name].str.replace(",", ".")            # '<0,5' keeps its comma
df["Fe2O3T"] = pd.to_numeric(df["Fe2O3T"], errors="coerce")       # preproc ignores it
df["FeOT"] = 0.8998 * df["Fe2O3T"]                       # only if there is no FeOT
gc.preproc(df)
print(df)
```

- **Decimal commas**: `decimal=","` does not convert a column that also has text, such as `<0,5` or
  `n.d.`. All its values would become missing in `preproc`, so replace the commas as above.
- **A comma can also separate thousands.** `1,234` ppm of Ba can be 1234 or 1.234, and replacing the
  comma would divide it by 1000. Decide with the other values of the column, the source, or the user;
  never automatically. For thousands: `pd.read_csv(..., thousands=",")`, or `.str.replace(",", "")` in
  columns with text. With both marks, as in `1.234,5`: remove the points first, and then change the comma.
- **Total iron as Fe2O3** (`Fe2O3T`, `Fe2O3*`, `TFe2O3`): `preproc` does not recognize these names. Convert it
  as above, but only if the source says that it is total iron. Do not write over an existing `FeOT`.
- **A table with only `Fe2O3`** is ambiguous: many laboratories report the total iron in that way, but it can
  also be ferric iron without its FeO. `preproc` calculates `FeOT` in any case. That number does not
  confirm how the iron was reported: check the source, and tell the user what you assumed.
- Excel: `pd.read_excel("file.xlsx", sheet_name="Data")`, with `pip install "geochem[excel]"`. Use
  `header=` or `skiprows=` if there are titles or a row of units above the data.
- Tables with the elements in the rows: `df = table.set_index("Element").T`, and then
  `df = df.reset_index(names="Sample")`.
- Units: ppb / 1000 = ppm; wt% x 10000 = ppm. The functions never check them.
- Look at `df.describe()`: SiO2 around 0.5 is a fraction, and TiO2 around 12000 is in ppm.
- Names that are only spaces or case apart (`sio2`, `SIO2`, `FeOt`) are **not** recognized.
- Be careful with a `Y`, `X` or `Z` column of coordinates: `Y` is yttrium here. Rename it.
- Use a different table for each analytical method if they repeat an element: repeated column names
  raise a ValueError, in `preproc` too (`SiO2` and `SiO2 ` count as the same name).

## preproc

```text
preproc(df)
preproc_strip_whitespace(df)
preproc_make_numeric_columns(df)
preproc_calculate_feot(df)
```

`preproc` runs the other three in this order. All of them **change `df` in place, return None**,
print what they do, and need a DataFrame.

| Text in a recognized column | Result |
|---|---|
| `"50.1"` | 50.1 |
| `"<0.5"` | 0.25, half of the detection limit |
| `">5"`, `"n.d."`, `"-"`, `"1,234"`, `"52,3"`, dates, booleans | missing (NaN), with a warning |

For each column, the warning has the number of values lost and up to five examples, and it says if there are
commas. **Read it and tell the user.** `preproc` does not say how many values are half detection limits:
`scripts/check_data.py` counts them, without changing the file. Tell the user that number too. For another treatment of
the limits, change them before `preproc`. To keep the original: `clean = df.copy()`.

```python
raw = pd.DataFrame({" SiO2 ": ["50.1", "n.d."], "FeO": [6.0, 5.0], "Fe2O3": [3.0, np.nan]})
clean = raw.copy()
gc.preproc(clean)
print(clean)
```

## calculate_FeOT: total iron as FeO

```text
calculate_FeOT(data)
```

- FeOT = FeO + 0.8998 Fe2O3 (wt%), only where `FeOT` is missing or zero. `preproc` already does it.
- DataFrame: changed in place, returns None. List `[FeO, Fe2O3, FeOT]` of arrays: returns a new list.
- **If only one of `FeO` or `Fe2O3` has a value, the other counts as zero.** With only FeO (ferrous)
  measured, `FeOT` is too low. With only ferric Fe2O3, too. If the column `Fe2O3` is really total iron,
  `FeOT` is correct, but the norm needs `iron` ([normative.md](normative.md)).
- `Warning: FeOT was calculated with one oxide in n samples` counts them, only if the table has both columns (not in 0.8.2).
  The values do not change. **Check in the source if that oxide is the total iron**, and tell the user; a sum of the major
  oxides near 100 supports it, but does not prove it.
- `Warning: FeOT is missing (NaN) in n samples`: their `FeO` or `Fe2O3` is negative or infinite, often a code such as -9999.
  Correct them with the source. If the oxide was not measured, leave it empty: then `FeOT` uses only the other one.
- `Warning: FeOT is negative or infinite in n samples`: the `FeOT` of the table is wrong, and it is **not changed**. Correct it,
  or leave it empty to calculate it.
- **In 0.8.2 there are no such warnings**, and negative values enter in the sum (6 and -9999 give -8991): remove them before.
- A text without a measurement in `FeOT` (`"n.d."`) becomes missing, and then `preproc` **replaces it with the
  calculated value**. In `FeO` or `Fe2O3`, `FeOT` uses only the other oxide. `preproc` prints the index of the
  samples with these texts.
- **A text that can be a measurement stops `preproc`**: with `FeO` = 6 and `Fe2O3` = `"3,2"`, `FeOT` would be 6, too low.
  If `FeOT` has to be calculated in that sample, there is a ValueError (`FeOT cannot be calculated`) and the table does
  not change. Correct the text with the source, or write its `FeOT`. **Do not delete the text only to avoid the
  error**: an empty value means that the iron was not measured.

## closure: normalize to 100 wt%

```text
closure(data=None, total=100.0)
```

- Returns a new DataFrame or array where each row sums to `total`, using **all the columns that you
  give**. Select the ten major oxides, without text columns and without FeO and Fe2O3 (iron would
  count twice).
- **Missing values are left out of the sum**, so the other oxides are too high. Check that they are complete.
- A DataFrame and an array give the same result: a warning counts the samples with missing values, or
  with iron counted twice, and a ValueError rejects negative or infinite values, text, booleans, dates and
  repeated columns.
- **In 0.8.2 there are no warnings**, and it also accepts negative or infinite values, booleans and repeated
  columns: the numbers look valid. Check the table before. In an array, a missing value makes the row NaN.

```python
rocks = pd.DataFrame({"SiO2": [48.9, 60.1], "TiO2": [1.5, 0.8], "Al2O3": [16.0, 16.8],
                      "FeOT": [10.1, 5.9], "MnO": [0.17, 0.1], "MgO": [7.9, 2.9],
                      "CaO": [10.2, 6.0], "Na2O": [2.8, 3.8], "K2O": [0.6, 1.9],
                      "P2O5": [0.25, 0.2]})
major = rocks[gc.getnames_major()]
complete = (np.isfinite(major) & (major >= 0)).all(axis=1)     # False if a value is missing
anhydrous = gc.closure(major[complete])
```

## Moles and cations

```text
molar_proportions(data, oxides=None)
cation_percent(data, oxides=None)
```

- `molar_proportions`: moles of each oxide in 100 g (wt% / molecular weight).
- `cation_percent`: cation %, summing 100 in the oxides that you give. The columns keep the name of the
  oxide (`Al2O3` has the % of Al). A sample with a missing oxide is NaN. Do not mix `FeOT` with
  `FeO` or `Fe2O3`.
- Only the 12 oxides of `getvalues_molwt()`: with a DataFrame, select them, or use `oxides`. With an array,
  `oxides` is mandatory, in the order of the columns.

```python
moles = gc.molar_proportions(rocks, ["MgO", "FeOT"])
mg_number = 100 * moles["MgO"] / (moles["MgO"] + moles["FeOT"])   # all the iron as Fe2+
cations = gc.cation_percent(rocks[gc.getnames_major()])
one = gc.cation_percent(np.array([50.0, 10.0]), oxides=["SiO2", "MgO"])
```

## Names and reference values

```text
getnames_all()
getnames_major()
getnames_REE()
getnames_trace()
```

`getnames_major()` has the ten major oxides, with `FeOT`. `getnames_all()` has every name that
`preproc` converts. The reference values are only in `geochem.parameters`:

```python
from geochem.parameters import (getvalues_IB71, getvalues_IB71xy, getvalues_molwt,
                                getvalues_SM89)

chondrite = getvalues_SM89("chondrite")   # or "mantle", "nmorb", "oib"; ppm
weights = getvalues_molwt()               # g/mol of the oxides
A, F, M = getvalues_IB71()                # boundary of Irvine and Baragar (1971) in AFM
x, y = getvalues_IB71xy()                 # the same, as x-y positions in the triangle
```

`getvalues_ions()` has the ions of water analyses, `{ion: (g/mol, charge)}` (not in 0.8.2).

`getvalues_SM89` returns an empty dictionary if the name is wrong, and has an extra key, `"Source"`,
with the name of the reference.

## Compositional data: geochem.coda

```text
coda.closure(c1, k=1.0)
coda.geom(x)
coda.centrec(X)
coda.pertur(c1, c2, k=None)
coda.power(c1, p=1.0, k=None)
coda.alr(c1, ind=0)
coda.clr(c1)
```

| Function | Result |
|---|---|
| `closure` | rows that sum to `k` (1 by default, not 100; different from `gc.closure`) |
| `geom` | geometric mean of a vector |
| `centrec` | center of a table, as a table of one row; its total is that of the first sample |
| `pertur` | perturbation of `c1` by the composition `c2`; the total is that of each sample of `c1`, or `k` |
| `power` | powering by the number `p`; `power(c2, -1)` in `pertur` subtracts `c2` |
| `clr` | centered log-ratio |
| `alr` | additive log-ratio; `ind` is the denominator, which is removed: its position, or its name in a DataFrame or a Series |

- They accept a DataFrame, a 2D array (samples x components), or one composition (list, 1D array or Series). The
  result has the same dimensions, and it keeps the labels of a DataFrame or a Series.
- **With geochem 0.8.1 or older, never use a DataFrame here**: the results are wrong without an error. Update it.
- **Select only the components**: text, dates and booleans raise a ValueError, but a numeric column that is not a component
  (`LOI`, `Sum`, an age), or `FeOT` together with `FeO`, enters in the calculation without a warning.
- Use the same units in all the components: do not mix wt% and ppm in `closure`, `power`, `pertur` or `centrec`.
- Negative values raise a ValueError, and zeros too in `clr`, `alr`, `geom` and `centrec`. geochem does not
  replace zeros; do not do it without the user. A missing value makes the sample NaN (in `alr`, only its
  log-ratios; in `centrec`, the whole center): `table.dropna()` before, and say how many samples are left out.
- `pertur` matches the components by name if both have names, and by position with a list.
- Use log-ratios before a PCA, a correlation, or a cluster analysis of compositions. The PCA itself is
  not in geochem: use NumPy or scikit-learn.

```python
from geochem import coda

cols = ["SiO2", "Al2O3", "MgO", "CaO"]
X = rocks[cols]
clr = coda.clr(X)                         # DataFrame with the same samples and columns
alr = coda.alr(X, "SiO2")                 # ln(x / SiO2), without the column SiO2
center = coda.centrec(coda.closure(X, 100))
shifted = coda.pertur(X, [1, 1, 2, 1])
scaled = coda.power(X, 0.5)
mean = coda.geom(X["MgO"])
```
