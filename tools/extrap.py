"""Share of GDSC2 published IC50s that lie above the highest tested concentration.

GDSC2 gives MIN_CONC and MAX_CONC (the screened range) alongside LN_IC50. An IC50 above MAX_CONC
was not observed; it is read off the tail of a fitted curve. Reads GDSC2.xlsx.
"""
import numpy as np
import pandas as pd

df = pd.read_excel("GDSC2.xlsx")
df["IC50"] = np.exp(df["LN_IC50"])           # micromolar
df["above_max"] = df["IC50"] > df["MAX_CONC"]
df["fold_above"] = df["IC50"] / df["MAX_CONC"]

n = len(df)
print(f"curves: {n:,}   drugs: {df.DRUG_NAME.nunique()}   cell lines: {df.CELL_LINE_NAME.nunique()}")
print(f"\nIC50 above the max tested concentration: {df.above_max.sum():,} / {n:,} "
      f"= {100*df.above_max.mean():.1f}%")

for k in (10, 100, 1000):
    m = (df.fold_above > k).mean()
    print(f"  IC50 > {k:>5}x MAX_CONC: {100*m:5.1f}%  ({int(m*n):,} curves)")

print("\n15 drugs (of those with >= 200 curves) with the largest share of curves above MAX_CONC:")
g = (df.groupby("DRUG_NAME")
       .agg(n=("above_max", "size"), frac=("above_max", "mean"),
            med_fold=("fold_above", "median"), maxconc=("MAX_CONC", "median"),
            target=("PUTATIVE_TARGET", "first"))
       .query("n >= 200").sort_values("frac", ascending=False))
print(g.head(15).to_string(float_format=lambda v: f"{v:.3g}"))

print("\n8 drugs with the smallest share:")
print(g.tail(8).to_string(float_format=lambda v: f"{v:.3g}"))

print("\nAUC by group (AUC near 1 = no killing over the whole range):")
for lo, hi, lab in [(0, 1, "IC50 <= MAX_CONC"), (1, 1e9, "IC50 >  MAX_CONC")]:
    s = df[(df.fold_above > lo) & (df.fold_above <= hi)]
    print(f"  {lab:<18} n={len(s):>7,}  mean AUC={s.AUC.mean():.3f}  "
          f"median AUC={s.AUC.median():.3f}  frac AUC>0.9: {100*(s.AUC>0.9).mean():.1f}%")

print("\nper-drug median MAX_CONC (uM):")
print(f"  min {g.maxconc.min():g}   median {g.maxconc.median():g}   max {g.maxconc.max():g}")
