"""Build the cell-line feature matrix from Cell Model Passports.

tissue / cancer type one-hot + MSI + mutational burden + ploidy + driver-gene mutation flags.
Expression is added separately (see expr.py) so the mutation-only model can be an ablation.
"""
import numpy as np
import pandas as pd

ml = pd.read_csv("model_list.csv.gz", low_memory=False)
drv = pd.read_parquet("drivers.parquet")

cls = pd.read_parquet("classified.parquet")
models = sorted(cls["SANGER_MODEL_ID"].unique())
print(f"cell lines in GDSC2: {len(models):,}")

ml = ml[ml.model_id.isin(models)].copy()
print(f"matched in Cell Model Passports: {len(ml):,}")

X = pd.DataFrame(index=pd.Index(models, name="model_id"))
a = ml.set_index("model_id")
for col, pref in [("tissue", "tis"), ("cancer_type", "ct")]:
    d = pd.get_dummies(a[col].reindex(models).fillna("NA"), prefix=pref)
    keep = d.columns[d.sum() >= 5]
    X = X.join(d[keep].astype(np.float32))
X["msi"] = (a["msi_status"].reindex(models) == "MSI").astype(np.float32)
for c in ["mutational_burden", "ploidy"]:
    v = pd.to_numeric(a[c].reindex(models), errors="coerce")
    X[c] = ((v - v.median()) / (v.std() if v.std() else 1)).fillna(0).astype(np.float32)

cnt = drv.gene_symbol.value_counts()
genes = cnt[cnt >= 8].index
dm = drv[drv.gene_symbol.isin(genes) & drv.model_id.isin(models)]
mut = pd.crosstab(dm.model_id, dm.gene_symbol).clip(upper=1)
mut = mut.reindex(models).fillna(0).astype(np.float32)
mut.columns = [f"mut_{g}" for g in mut.columns]
X = X.join(mut)

X = X.fillna(0)
print(f"feature matrix: {X.shape[0]:,} cell lines x {X.shape[1]} features")
print(f"  tissue/cancer-type one-hots: {sum(c.startswith(('tis_','ct_')) for c in X.columns)}")
print(f"  driver-gene flags:           {sum(c.startswith('mut_') for c in X.columns)}")
print(f"  cell lines with >=1 driver:  {(mut.sum(axis=1)>0).sum():,}")
X.to_parquet("features.parquet")
print("wrote features.parquet")
