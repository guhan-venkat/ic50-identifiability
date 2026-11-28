"""Build data/work_primary/, where the ML analyses are rerun on the primary identification states.

classified.parquet (classify.py) carries the linear-sigma states (81.9% of GDSC2 curves
unidentified). The reported 77.6%, the released table and E4 to E6 and E10 to E13 use the
Hill-sigma states, which docs/03 section 3.3 designates as primary. p3.py, p3b.py,
models_strong.py, e7_metric_decomposition.py and e8_multitask_net.py read classified.parquet, so
run from data/work/ they score P3, docs/12, E7 and E8 on the non-primary states.

This script writes data/work_primary/classified.parquet: identical to classified.parquet except
that `state`, `ic50_ci_lo`, `ic50_ci_hi` (and the two flags) come from hillfit_hs.parquet with
release.py's rule, so each of those scripts can be rerun unchanged from data/work_primary/.
It also copies the small inputs those scripts read. Nothing in data/work/ is modified.

Run from data/work/.
"""
import os
import shutil

import numpy as np
import pandas as pd

OUT = "../work_primary"
os.makedirs(OUT, exist_ok=True)
cls = pd.read_parquet("classified.parquet")
hs = pd.read_parquet("hillfit_hs.parquet")[["SANGER_MODEL_ID", "DRUG_ID", "ic50_ci_lo", "ic50_ci_hi",
                                            "no_ic50_compatible", "ic50_exists_rejected"]]
top = hs.ic50_ci_hi.max()
m = cls.drop(columns=["ic50_ci_lo", "ic50_ci_hi", "no_ic50_compatible", "ic50_exists_rejected", "state"]) \
       .merge(hs, on=["SANGER_MODEL_ID", "DRUG_ID"], how="left")
assert len(m) == len(cls)
m["state"] = np.where(m.no_ic50_compatible, "UNINFORMATIVE", np.where(m.ic50_ci_hi >= top - 1e-9, "LOWER", "POINT"))
m = m[cls.columns]
R = pd.read_parquet("GDSC2_rescored.parquet", columns=["SANGER_MODEL_ID", "DRUG_ID", "state"])
chk = m.merge(R, on=["SANGER_MODEL_ID", "DRUG_ID"], suffixes=("", "_rel"))
print(f"rows {len(m):,}; unidentified: linear {(cls.state != 'POINT').mean():.4f} -> primary "
      f"{(m.state != 'POINT').mean():.4f}; agreement with released states {(chk.state == chk.state_rel).mean():.5f}")
assert (chk.state == chk.state_rel).mean() == 1.0
x = pd.crosstab(cls.state, m.state)
print("linear (rows) x primary (cols):\n" + x.to_string())
m.to_parquet(f"{OUT}/classified.parquet", index=False)
for f in ("features.parquet", "expr_pcs.parquet", "expr_top.parquet", "drug_smiles.csv", "GDSC2_rescored.parquet"):
    shutil.copy2(f, f"{OUT}/{f}")
print(f"wrote {OUT}/classified.parquet and copied inputs")
