"""Rebuild drivers.parquet (the driver-mutation table every biomarker script reads) from the Cell
Model Passports mutation release, and check it against the saved copy.

Definition tested: rows flagged cancer_driver == 't' in mutations_all_latest, one row per
(model_id, gene_symbol). The original builder script was not kept in the record; this script
exists so the table is reproducible, and it reports whether the rebuild matches exactly.
Run from data/work/.
"""
import pandas as pd

parts = []
for ch in pd.read_csv("mutations.csv.gz", usecols=["model_id", "gene_symbol", "cancer_driver"],
                      chunksize=2_000_000, low_memory=False):
    parts.append(ch[ch.cancer_driver.astype(str).str.lower().isin(["t", "true"])][["model_id", "gene_symbol"]])
new = pd.concat(parts).drop_duplicates().sort_values(["model_id", "gene_symbol"]).reset_index(drop=True)
old = pd.read_parquet("drivers.parquet").drop_duplicates().sort_values(["model_id", "gene_symbol"]).reset_index(drop=True)
k = lambda d: set(zip(d.model_id, d.gene_symbol))
a, b = k(new), k(old)
print(f"rebuilt: {len(new):,} rows, {new.gene_symbol.nunique()} genes, {new.model_id.nunique()} models")
print(f"saved:   {len(old):,} rows, {old.gene_symbol.nunique()} genes, {old.model_id.nunique()} models")
print(f"in both {len(a & b):,}; only rebuilt {len(a - b):,}; only saved {len(b - a):,}")
print("EXACT MATCH" if a == b else "DIFFERS")
