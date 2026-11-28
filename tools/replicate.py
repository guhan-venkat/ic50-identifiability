"""External validation: do the numbers REPLICATE across two independent screens?

GDSC1 is a separate experiment from GDSC2 - different assay chemistry (Syto60 vs CellTitreGlo),
different plate layouts, run years apart - with overlapping cell lines and drugs.

This is the cleanest possible test of the core claim, and it involves no modelling:
  if an extrapolated IC50 is a real property of the (drug, cell line) pair, it should reproduce
  in an independent screen. If it is a curve-fitting artefact, it should not.

Prediction (stated before running): agreement should be high where BOTH screens establish an
IC50, and poor where NEITHER does.
"""
import numpy as np
import pandas as pd
from scipy import stats as st

g2 = pd.read_parquet("GDSC2_rescored.parquet")
g1 = pd.read_excel("GDSC1.xlsx")
g1["IC50"] = np.exp(g1["LN_IC50"])
g1["cens1"] = g1["IC50"] > g1["MAX_CONC"]
g1["l1"] = g1["LN_IC50"] / np.log(10)
print(f"GDSC1: {len(g1):,} curves, {g1.DRUG_NAME.nunique()} drugs, {g1.CELL_LINE_NAME.nunique()} lines")
print(f"GDSC2: {len(g2):,} curves, {g2.DRUG_NAME.nunique()} drugs, {g2.SANGER_MODEL_ID.nunique()} lines")

print(f"\nGDSC1 censoring rate (IC50 > MAX_CONC): {100*g1.cens1.mean():.1f}%"
      f"   [GDSC2 by the same rule: 72.3%]")

a = g1[["SANGER_MODEL_ID", "DRUG_NAME", "l1", "cens1", "MAX_CONC", "AUC"]].rename(
    columns={"MAX_CONC": "maxc1", "AUC": "auc1"})
b = g2[["SANGER_MODEL_ID", "DRUG_NAME", "gdsc_ic50_uM", "state", "max_conc_uM",
        "gdsc_auc", "emax_obs"]].copy()
b["l2"] = np.log10(b["gdsc_ic50_uM"])
m = a.merge(b, on=["SANGER_MODEL_ID", "DRUG_NAME"], how="inner")
m = m[np.isfinite(m.l1) & np.isfinite(m.l2)]
print(f"\noverlapping (cell line, drug) pairs measured in BOTH screens: {len(m):,}"
      f"   ({m.DRUG_NAME.nunique()} drugs, {m.SANGER_MODEL_ID.nunique()} lines)")

m["ident2"] = m.state == "POINT"
m["ident1"] = ~m.cens1

print("\n" + "=" * 78)
print("DO THE IC50 VALUES REPLICATE? (log10 uM, GDSC1 vs GDSC2)")
print("=" * 78)
print(f"  {'subset':<34}{'n':>9}{'Pearson r':>11}{'Spearman':>11}{'median |diff|':>15}")
groups = [
    ("both screens established an IC50", m.ident1 & m.ident2),
    ("only GDSC1 established", m.ident1 & ~m.ident2),
    ("only GDSC2 established", ~m.ident1 & m.ident2),
    ("NEITHER established one", ~m.ident1 & ~m.ident2),
    ("all overlapping pairs", pd.Series(True, index=m.index)),
]
res = []
for lab, sel in groups:
    s = m[sel]
    if len(s) < 50:
        print(f"  {lab:<34}{len(s):>9,}   (too few)")
        continue
    r = np.corrcoef(s.l1, s.l2)[0, 1]
    rho = st.spearmanr(s.l1, s.l2).statistic
    md = float(np.median(np.abs(s.l1 - s.l2)))
    res.append((lab, len(s), r, rho, md))
    print(f"  {lab:<34}{len(s):>9,}{r:>11.3f}{rho:>11.3f}{md:>13.3f} log10")

print("\n  Same comparison using the BOUNDED measure (AUC) instead of IC50:")
print(f"  {'subset':<34}{'n':>9}{'Pearson r':>11}{'Spearman':>11}")
for lab, sel in groups:
    s = m[sel]
    ok = np.isfinite(s.auc1) & np.isfinite(s.gdsc_auc)
    s = s[ok]
    if len(s) < 50:
        continue
    print(f"  {lab:<34}{len(s):>9,}{np.corrcoef(s.auc1, s.gdsc_auc)[0,1]:>11.3f}"
          f"{st.spearmanr(s.auc1, s.gdsc_auc).statistic:>11.3f}")

print("\n" + "=" * 78)
print("HOW BIG IS THE DISAGREEMENT, in concentration terms?")
print("=" * 78)
for lab, sel in groups[:4]:
    s = m[sel]
    if len(s) < 50:
        continue
    d = np.abs(s.l1 - s.l2)
    print(f"  {lab:<34} median {10**d.median():>7.1f}x   p90 {10**d.quantile(.9):>9.1f}x"
          f"   >10x apart: {100*(d>1).mean():5.1f}%")
m.to_parquet("replication.parquet", index=False)
print("\nwrote replication.parquet")
