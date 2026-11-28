"""The lead from biomarker.py: extrapolated IC50 is not a measurement of concentration, but it
is a monotone function of the observed partial response - so it carries real signal that a
binary responder/non-responder collapse destroys (PIK3CA/Pictilisib 2.6e-06 -> 0.56).

So the fix may not be censoring-aware modelling at all. It may be a response measure that is
BOUNDED INSIDE THE TESTED RANGE - keeping the information while dropping the false
concentration semantics.

Four arms, same tests:
  LN_IC50  - extrapolated, what the field uses
  AUC      - GDSC's own, bounded, computed only within the tested range
  EMAXOBS  - 1 - min observed viability (bounded, model-free, from raw wells)
  BINARY   - my responder/non-responder collapse
"""
import warnings

import numpy as np
import pandas as pd
from scipy import stats as st

warnings.filterwarnings("ignore")

cls = pd.read_parquet("classified.parquet")
dec = pd.read_parquet("decomposed.parquet")[["SANGER_MODEL_ID", "DRUG_ID", "minviab", "viab_at_max"]]
cls = cls.merge(dec, on=["SANGER_MODEL_ID", "DRUG_ID"], how="left", suffixes=("", "_d"))
drv = pd.read_parquet("drivers.parquet")

cls["ident"] = (cls["state"] == "POINT").astype(int)
cls["lic50"] = cls["LN_IC50"] / np.log(10)
mv = cls["minviab"] if "minviab" in cls else cls["minviab_d"]
cls["emax_obs"] = 1.0 - mv.clip(0, 1.2)          # observed max effect, bounded
cls["auc_resp"] = 1.0 - cls["AUC"]               # higher = more response

cnt = drv.gene_symbol.value_counts()
genes = cnt[cnt >= 15].index.tolist()
mut = pd.crosstab(drv.model_id, drv.gene_symbol).clip(upper=1).reindex(columns=genes, fill_value=0)

ARMS = [("LN_IC50", "lic50", -1), ("AUC", "auc_resp", +1),
        ("EMAXOBS", "emax_obs", +1), ("BINARY", "ident", +1)]

drugs = [d for d, s in cls.groupby("DRUG_NAME") if len(s) >= 300 and s.ident.sum() >= 30]
rows = []
for d in drugs:
    s = cls[cls.DRUG_NAME == d]
    m = mut.reindex(s.SANGER_MODEL_ID).fillna(0)
    for g in genes:
        v = m[g].to_numpy()
        n1 = int(v.sum())
        if n1 < 8 or n1 > len(s) - 8:
            continue
        rec = dict(drug=d, gene=g, n_mut=n1)
        for lab, col, sign in ARMS:
            y = s[col].to_numpy(float)
            ok = np.isfinite(y)
            if ok.sum() < 30:
                rec[f"p_{lab}"] = 1.0; rec[f"d_{lab}"] = 0.0; continue
            t = st.ttest_ind(y[(v == 1) & ok], y[(v == 0) & ok], equal_var=False)
            rec[f"p_{lab}"] = t.pvalue
            rec[f"d_{lab}"] = sign * (np.nanmean(y[(v == 1) & ok]) - np.nanmean(y[(v == 0) & ok]))
        rows.append(rec)

R = pd.DataFrame(rows)
print(f"drug x gene tests: {len(R):,}   drugs {R.drug.nunique()}   genes {R.gene.nunique()}\n")

CANON = [("BRAF", ["Dabrafenib", "PLX-4720", "Trametinib", "Selumetinib", "PD0325901"], +1),
         ("EGFR", ["Afatinib", "Osimertinib", "Gefitinib", "Erlotinib"], +1),
         ("PIK3CA", ["Pictilisib", "Taselisib", "Alpelisib", "Buparlisib", "GNE-317"], +1),
         ("TP53", ["Nutlin-3a (-)"], -1)]

print("=" * 96)
print("CANONICAL ASSOCIATIONS under four response measures (p-value; * = correct direction)")
print("=" * 96)
hdr = f"{'gene/drug':<30}" + "".join(f"{a[0]:>16}" for a in ARMS)
print(hdr)
score = {a[0]: [] for a in ARMS}
for gene, dl, want in CANON:
    for dn in dl:
        sub = R[(R.gene == gene) & (R.drug == dn)]
        if not len(sub):
            continue
        r_ = sub.iloc[0]
        line = f"  {gene+'/'+dn[:20]:<28}"
        for lab, col, sign in ARMS:
            p = r_[f"p_{lab}"]; dd = r_[f"d_{lab}"]
            good = (dd > 0) == (want > 0)
            line += f"{p:>14.1e}{'*' if good else ' ':>2}"
            score[lab].append(-np.log10(max(p, 1e-300)) * (1 if good else -1))
        print(line)
print("-" * 96)
print(f"  {'mean signed -log10(p) (higher=better)':<28}"
      + "".join(f"{np.mean(score[a[0]]):>16.2f}" for a in ARMS))
print(f"  {'canonical hits p<0.01 & correct dir':<28}"
      + "".join(f"{sum(1 for v in score[a[0]] if v>2):>16d}" for a in ARMS))

print("\n" + "=" * 96)
print("GLOBAL: how many associations does each measure call, and do they agree?")
print("=" * 96)
for lab, _, _ in ARMS:
    p = R[f"p_{lab}"].to_numpy()
    q = np.minimum.accumulate((np.sort(p) * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    q = q[np.argsort(np.argsort(p))]
    R[f"q_{lab}"] = q
    print(f"  {lab:<10} significant q<0.05: {int((q < 0.05).sum()):>6,}")
print("\n  pairwise overlap of top-500 associations:")
tops = {lab: set(map(tuple, R.nsmallest(500, f'p_{lab}')[['drug', 'gene']].to_numpy()))
        for lab, _, _ in ARMS}
labs = [a[0] for a in ARMS]
print("           " + "".join(f"{l:>10}" for l in labs))
for a in labs:
    print(f"  {a:<9}" + "".join(f"{len(tops[a] & tops[b]):>10}" for b in labs))
R.to_csv("biomarker2.csv", index=False)
print("\nwrote biomarker2.csv")
