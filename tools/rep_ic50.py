"""Close the gap in docs/08: reliability was computed on MEAN VIABILITY (an AUC-like quantity),
then used to bound IC50 prediction. Mismatched. Refit each plate replicate separately and compare
IC50 to IC50, and identification-status to identification-status.
"""
import re
import zipfile

import numpy as np
import pandas as pd
from scipy import stats as st

DRUGWELL = re.compile(r"^[LR]\d+-D\d+-S$")
COLS = ["TAG", "DRUG_ID", "CONC", "INTENSITY", "SANGER_MODEL_ID", "BARCODE"]
z = zipfile.ZipFile("GDSC2_raw.csv.zip"); name = z.namelist()[0]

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

key = ["SANGER_MODEL_ID", "DRUG_ID", "BARCODE"]
sz = d.groupby(key, observed=True).size()
good = sz[sz >= 5].index
d = d.set_index(key).loc[good].reset_index()
pairs = d.groupby(["SANGER_MODEL_ID", "DRUG_ID"], observed=True)["BARCODE"].nunique()
rep = pairs[pairs >= 2].index
print(f"(cell line, drug) pairs with >=2 plate replicates of >=5 points: {len(rep):,}")

d = d.set_index(["SANGER_MODEL_ID", "DRUG_ID"]).loc[rep].reset_index()
d = d.sort_values(["SANGER_MODEL_ID", "DRUG_ID", "BARCODE", "CONC"])

# ---- fit each replicate instance on the same grid as hillfit.py -----------
g = d.groupby(key, observed=True, sort=True)
n_per = g.size().to_numpy()
starts = np.concatenate([[0], np.cumsum(n_per)[:-1]])
take = np.minimum(n_per, 12)
N = len(n_per)
C = np.full((N, 12), np.nan); V = np.full((N, 12), np.nan)
ac, av = d["CONC"].to_numpy(), d["viab"].to_numpy()
for i, (s0, t) in enumerate(zip(starts, take)):
    C[i, :t], V[i, :t] = ac[s0:s0 + t], av[s0:s0 + t]
print(f"replicate instances to fit: {N:,}")

ctr = np.array([0.0, .30, .50, .65, .75, .82, .88, .93, .97, 1.02, 1.10, 1.30])
sd = np.load("sigma_hill.npy")
W = np.where(np.isnan(C), 0.0, 1.0 / np.interp(np.nan_to_num(V, nan=1.0), ctr, sd) ** 2)
Cf = np.nan_to_num(C, nan=1.0); Vf = np.nan_to_num(V, nan=0.0)
lcmin, lcmax = np.log10(np.nanmin(C)), np.log10(np.nanmax(C))
EC = np.logspace(lcmin - 3, lcmax + 4, 60)
H = np.array([0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0])

BEST = np.full(N, np.inf); LIC = np.full(N, np.nan); NOIC = np.full(N, np.inf)
for lo in range(0, N, 20000):
    hi = min(lo + 20000, N)
    c, v, w = Cf[lo:hi], Vf[lo:hi], W[lo:hi]
    best = np.full(hi - lo, np.inf); lic = np.full(hi - lo, np.nan)
    noic = np.full(hi - lo, np.inf)
    for h in H:
        for ec in EC:
            s = 1.0 / (1.0 + (c / ec) ** h); a = 1.0 - s
            num = (w * a * (v - s)).sum(1); den = (w * a * a).sum(1)
            einf = np.clip(np.where(den > 1e-12, num / np.maximum(den, 1e-12), 0.0), 0, 1)
            sse = (w * (v - (s + einf[:, None] * a)) ** 2).sum(1)
            imp = sse < best
            with np.errstate(all="ignore"):
                ratio = (1 - einf) / np.maximum(0.5 - einf, 1e-12) - 1
                cand = np.log10(ec) + np.log10(np.clip(ratio, 1e-12, None)) / h
            best[imp] = sse[imp]
            lic[imp] = np.where(einf[imp] < 0.5, cand[imp], np.nan)
            bad = einf >= 0.5
            noic = np.where(bad & (sse < noic), sse, noic)
    BEST[lo:hi] = best; LIC[lo:hi] = lic; NOIC[lo:hi] = noic
    print(f"  {hi:,}/{N:,}", end="\r")
print()

k = g.size().reset_index()[key]
k["lic50"] = LIC
k["ident"] = ~(NOIC <= BEST + 3.84)

first = k.groupby(["SANGER_MODEL_ID", "DRUG_ID"], observed=True).nth(0)
second = k.groupby(["SANGER_MODEL_ID", "DRUG_ID"], observed=True).nth(1)
P = first.merge(second, on=["SANGER_MODEL_ID", "DRUG_ID"], suffixes=("_a", "_b"))
nm = pd.read_parquet("GDSC2_rescored.parquet")[["SANGER_MODEL_ID", "DRUG_ID", "DRUG_NAME"]]
P = P.merge(nm, on=["SANGER_MODEL_ID", "DRUG_ID"], how="left")
print(f"replicate pairs: {len(P):,}")

print("\n" + "=" * 74)
print("REPLICATE AGREEMENT ON IDENTIFICATION STATUS")
print("=" * 74)
agree = (P.ident_a == P.ident_b).mean()
print(f"  both replicates agree on whether an IC50 is established: {100*agree:.1f}%")
print(pd.crosstab(P.ident_a, P.ident_b).to_string())

both = P[P.ident_a & P.ident_b & P.lic50_a.notna() & P.lic50_b.notna()]
print("\n" + "=" * 74)
print("REPLICATE AGREEMENT ON THE IC50 ITSELF (log10 uM), same assay, different plate")
print("=" * 74)
print(f"  pairs where BOTH replicates establish an IC50: {len(both):,}")
print(f"  pooled across drugs : Pearson {np.corrcoef(both.lic50_a, both.lic50_b)[0,1]:.3f}"
      f"   Spearman {st.spearmanr(both.lic50_a, both.lic50_b).statistic:.3f}")
print(f"  median |difference| : {np.median(np.abs(both.lic50_a-both.lic50_b)):.3f} log10"
      f"  ({10**np.median(np.abs(both.lic50_a-both.lic50_b)):.2f}x)")
rows = []
for dn, s in both.groupby("DRUG_NAME"):
    if len(s) >= 40:
        rows.append((dn, len(s), st.spearmanr(s.lic50_a, s.lic50_b).statistic))
W2 = pd.DataFrame(rows, columns=["drug", "n", "rho"])
if len(W2):
    print(f"  WITHIN-DRUG         : drugs={len(W2)}   median rho = {W2.rho.median():.3f}"
          f"   IQR [{W2.rho.quantile(.25):.3f}, {W2.rho.quantile(.75):.3f}]")
    print(f"\n  docs/08 used mean-viability and got 0.572. IC50-to-IC50 gives "
          f"{W2.rho.median():.3f}.")
    print(f"  ceiling sqrt(rho) = {np.sqrt(max(W2.rho.median(),0)):.3f}"
          f"   (docs/08 quoted 0.756)")
    W2.to_csv("replicate_ic50.csv", index=False)
print("\nwrote replicate_ic50.csv")
