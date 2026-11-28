"""Is the low within-drug reliability assay DIFFERENCE or assay NOISE?

GDSC1 vs GDSC2 use different assay chemistry, so their disagreement mixes both. GDSC2 itself
contains technical replicates - the same (cell line, drug) screened on different plates. Those
share assay, protocol and lab, so their agreement isolates NOISE.

If within-GDSC2 replicate reliability is also ~0.4, the ceiling is about noise and the claim is
strong. If it is much higher, the cross-screen number reflects assay differences instead.
"""
import re
import zipfile

import numpy as np
import pandas as pd
from scipy import stats as st

DRUGWELL = re.compile(r"^[LR]\d+-D\d+-S$")
COLS = ["TAG", "DRUG_ID", "CONC", "INTENSITY", "SANGER_MODEL_ID", "BARCODE"]
z = zipfile.ZipFile("GDSC2_raw.csv.zip"); name = z.namelist()[0]

# per-plate controls (as in normalize.py)
blank, nc = {}, {}
with z.open(name) as f:
    for ch in pd.read_csv(f, usecols=COLS, chunksize=3_000_000):
        t = ch["TAG"].astype(str)
        for tag, store in (("B", blank), ("NC-1", nc)):
            s = ch.loc[t == tag, ["BARCODE", "INTENSITY"]]
            for bc, v in s.groupby("BARCODE")["INTENSITY"].apply(list).items():
                store.setdefault(bc, []).extend(v)
ctrl = pd.DataFrame({"blank": {k: np.median(v) for k, v in blank.items()},
                     "nc": {k: np.median(v) for k, v in nc.items()}}).dropna()
ctrl["win"] = ctrl.nc - ctrl.blank
ctrl = ctrl[ctrl.win > 0]

parts = []
with z.open(name) as f:
    for ch in pd.read_csv(f, usecols=COLS, chunksize=3_000_000):
        t = ch["TAG"].astype(str)
        m = t.str.match(DRUGWELL) & ch.DRUG_ID.notna() & ch.CONC.notna()
        s = ch.loc[m, ["BARCODE", "SANGER_MODEL_ID", "DRUG_ID", "CONC", "INTENSITY"]]
        s = s.join(ctrl, on="BARCODE", how="inner")
        s["viab"] = (s.INTENSITY - s.blank) / s.win
        parts.append(s[["BARCODE", "SANGER_MODEL_ID", "DRUG_ID", "CONC", "viab"]])
d = pd.concat(parts, ignore_index=True)
d["DRUG_ID"] = d.DRUG_ID.astype(np.int32)
print(f"drug wells: {len(d):,}")

# a "curve instance" = one plate's dose series for one (cell line, drug)
inst = (d.groupby(["SANGER_MODEL_ID", "DRUG_ID", "BARCODE"], observed=True)
          .agg(auc=("viab", "mean"), npts=("CONC", "size")).reset_index())
inst = inst[inst.npts >= 5]
cnt = inst.groupby(["SANGER_MODEL_ID", "DRUG_ID"], observed=True).size()
rep = cnt[cnt >= 2].index
print(f"(cell line, drug) pairs with >=2 independent plate replicates: {len(rep):,}")

if len(rep) == 0:
    print("No within-screen replicates available; the cross-screen number cannot be decomposed.")
    raise SystemExit

ir = inst.set_index(["SANGER_MODEL_ID", "DRUG_ID"]).loc[rep].reset_index()
first = ir.groupby(["SANGER_MODEL_ID", "DRUG_ID"], observed=True).nth(0)
second = ir.groupby(["SANGER_MODEL_ID", "DRUG_ID"], observed=True).nth(1)
P = first.merge(second, on=["SANGER_MODEL_ID", "DRUG_ID"], suffixes=("_a", "_b"))
print(f"replicate pairs usable: {len(P):,}")

cls = pd.read_parquet("GDSC2_rescored.parquet")[
    ["SANGER_MODEL_ID", "DRUG_ID", "DRUG_NAME", "state"]]
P = P.merge(cls, on=["SANGER_MODEL_ID", "DRUG_ID"], how="left")

print("\n" + "=" * 72)
print("WITHIN-SCREEN (same assay, different plate) replicate agreement")
print("=" * 72)
print(f"  pooled across drugs : Pearson {np.corrcoef(P.auc_a, P.auc_b)[0,1]:.3f}"
      f"   Spearman {st.spearmanr(P.auc_a, P.auc_b).statistic:.3f}   n={len(P):,}")
rows = []
for dn, s in P.groupby("DRUG_NAME"):
    if len(s) >= 40:
        rows.append((dn, len(s), st.spearmanr(s.auc_a, s.auc_b).statistic))
W = pd.DataFrame(rows, columns=["drug", "n", "rho"])
if len(W):
    print(f"  WITHIN-DRUG         : drugs={len(W)}   median rho = {W.rho.median():.3f}"
          f"   IQR [{W.rho.quantile(.25):.3f}, {W.rho.quantile(.75):.3f}]")
    print(f"\n  Compare: cross-screen within-drug reliability was 0.428 (docs/07).")
    print(f"  ratio within-assay / cross-assay = {W.rho.median()/0.428:.2f}x")
    if W.rho.median() < 0.6:
        print("\n  => Low reliability is largely ASSAY NOISE, not a GDSC1-vs-GDSC2 difference.")
    else:
        print("\n  => Within-assay agreement is much better; the cross-screen gap is largely")
        print("     assay/protocol difference, and the ceiling applies to TRANSPORT, not to")
        print("     prediction within a single screen.")
    W.to_csv("within_replicate.csv", index=False)
    print("\nwrote within_replicate.csv")
