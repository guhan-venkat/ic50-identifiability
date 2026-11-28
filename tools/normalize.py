"""P1 step 1 — normalise GDSC2 raw wells to viability, per plate.

viability = (I - median(BLANK)) / (median(NC) - median(BLANK))   per BARCODE

BLANK = TAG 'B' (media only).  NC = TAG 'NC-1' (DMSO-treated cells); 'NC-0' as fallback.
Drug wells = DRUG_ID and CONC both present, TAG matching L*/R*-D*-S (excludes NC-1, which
carries DRUG_ID 4000 = DMSO with CONC NaN, and excludes PC* positive-control drugs).

Output: curves.parquet with one row per (model, drug, conc) = mean viability over replicate wells.
"""
import os
import re
import zipfile

import numpy as np
import pandas as pd

ZIP = os.environ.get("GDSC_RAW", "GDSC2_raw.csv.zip")   # E22 sets GDSC_RAW=GDSC1_raw.csv.zip
COLS = ["TAG", "DRUG_ID", "CONC", "INTENSITY", "SANGER_MODEL_ID", "BARCODE"]
DRUGWELL = re.compile(r"^[LR]\d+-D\d+-S$")

z = zipfile.ZipFile(ZIP)
name = z.namelist()[0]

# ---- pass 1: per-plate blank and negative-control levels -------------------
blank_sum, nc1, nc0 = {}, {}, {}
with z.open(name) as f:
    for ch in pd.read_csv(f, usecols=COLS, chunksize=3_000_000):
        t = ch["TAG"].astype(str)
        for tag, store in (("B", blank_sum), ("NC-1", nc1), ("NC-0", nc0)):
            s = ch.loc[t == tag, ["BARCODE", "INTENSITY"]]
            if len(s):
                for bc, v in s.groupby("BARCODE")["INTENSITY"].apply(list).items():
                    store.setdefault(bc, []).extend(v)

blank = {k: float(np.median(v)) for k, v in blank_sum.items()}
ncmed = {}
for bc in set(nc1) | set(nc0):
    v = nc1.get(bc) or nc0.get(bc)
    if v:
        ncmed[bc] = float(np.median(v))
print(f"plates with blank: {len(blank):,}   with NC: {len(ncmed):,}")

bl = pd.Series(blank, name="blank")
nc = pd.Series(ncmed, name="nc")
ctrl = pd.concat([bl, nc], axis=1).dropna()
ctrl["win"] = ctrl["nc"] - ctrl["blank"]
print(f"usable plates (nc > blank): {(ctrl.win > 0).sum():,} / {len(ctrl):,}")
print(f"control window: median {ctrl.win.median():,.0f}  "
      f"p5 {ctrl.win.quantile(.05):,.0f}  p95 {ctrl.win.quantile(.95):,.0f}")
ctrl = ctrl[ctrl.win > 0]

# ---- pass 2: normalise drug wells ----------------------------------------
parts = []
with z.open(name) as f:
    for ch in pd.read_csv(f, usecols=COLS, chunksize=3_000_000):
        t = ch["TAG"].astype(str)
        m = t.str.match(DRUGWELL) & ch["DRUG_ID"].notna() & ch["CONC"].notna()
        s = ch.loc[m, ["BARCODE", "SANGER_MODEL_ID", "DRUG_ID", "CONC", "INTENSITY"]]
        s = s.join(ctrl, on="BARCODE", how="inner")
        s["viab"] = (s["INTENSITY"] - s["blank"]) / s["win"]
        parts.append(s[["SANGER_MODEL_ID", "DRUG_ID", "CONC", "viab"]])

d = pd.concat(parts, ignore_index=True)
d["DRUG_ID"] = d["DRUG_ID"].astype(np.int32)
print(f"\ndrug wells normalised: {len(d):,}")
print(f"viability: median {d.viab.median():.3f}  "
      f"p1 {d.viab.quantile(.01):.3f}  p99 {d.viab.quantile(.99):.3f}  "
      f"frac<0 {100*(d.viab<0).mean():.2f}%  frac>1.5 {100*(d.viab>1.5).mean():.2f}%")

curves = (d.groupby(["SANGER_MODEL_ID", "DRUG_ID", "CONC"], observed=True)["viab"]
            .agg(["mean", "size"]).reset_index()
            .rename(columns={"mean": "viab", "size": "nrep"}))
print(f"(model,drug,conc) points: {len(curves):,}")
print(f"unique (model,drug) curves: {curves.groupby(['SANGER_MODEL_ID','DRUG_ID']).ngroups:,}")
print(f"replicate wells per point: median {curves.nrep.median():.0f}")
curves.to_parquet("curves.parquet", index=False)
print("wrote curves.parquet")
