"""Expression features from Cell Model Passports (long format: model x gene rows).

Stream, keep rsem_tpm for the 969 GDSC2 cell lines, pivot once, then reduce to
top-variance genes + PCs.
"""
import numpy as np
import pandas as pd

cls = pd.read_parquet("classified.parquet")
models = set(cls["SANGER_MODEL_ID"].unique())
print(f"target cell lines: {len(models)}")

cols = ["model_id", "gene_symbol", "rsem_tpm"]
parts, n = [], 0
for ch in pd.read_csv("rnaseq.csv.gz", usecols=cols, chunksize=8_000_000, low_memory=False):
    n += len(ch)
    ch = ch[ch.model_id.isin(models) & ch.rsem_tpm.notna()]
    if len(ch):
        ch["model_id"] = ch["model_id"].astype("category")
        ch["gene_symbol"] = ch["gene_symbol"].astype("category")
        ch["rsem_tpm"] = ch["rsem_tpm"].astype(np.float32)
        parts.append(ch)
    print(f"  scanned {n:,} rows", end="\r")
print()

d = pd.concat(parts, ignore_index=True)
del parts
print(f"kept {len(d):,} rows  ({d.model_id.nunique()} models, {d.gene_symbol.nunique():,} genes)")

E = d.pivot_table(index="model_id", columns="gene_symbol", values="rsem_tpm",
                  aggfunc="mean", observed=True)
del d
print(f"expression matrix: {E.shape[0]} cell lines x {E.shape[1]:,} genes")
print(f"  missing: {100*E.isna().mean().mean():.2f}%")

E = np.log2(E.fillna(0.0) + 1.0)
v = E.var(axis=0)
top = v.sort_values(ascending=False).head(2000).index
Et = E[top]
Et = (Et - Et.mean()) / Et.std().replace(0, 1)
Et = Et.fillna(0).astype(np.float32)
print(f"  kept top {len(top):,} variable genes")

Xc = Et.to_numpy(np.float32)
Xc = Xc - Xc.mean(0)
U, S, Vt = np.linalg.svd(Xc, full_matrices=False)
K = 100
PC = (U[:, :K] * S[:K]).astype(np.float32)
ev = (S ** 2) / (S ** 2).sum()
print(f"  PCA: {K} comps explain {100*ev[:K].sum():.1f}%  (PC1 {100*ev[0]:.1f}%, PC2 {100*ev[1]:.1f}%)")

P = pd.DataFrame(PC, index=Et.index, columns=[f"pc{i+1}" for i in range(K)])
P.index.name = "model_id"
P.to_parquet("expr_pcs.parquet")
Et.to_parquet("expr_top.parquet")
print("wrote expr_pcs.parquet, expr_top.parquet")
