"""P3 — pre-registered in docs/01 Section 4.

Prediction: a classifier predicting ONLY "is this pair uninformative?" reaches AUROC >= 0.80,
and conventional LN_IC50 regression performs markedly worse when restricted to pairs where an
IC50 is actually identified.

KILL: censorship AUROC <= 0.6, or equal regression performance on both subsets.

All cross-validation is over HELD-OUT CELL LINES.
"""
import warnings

import numpy as np
import pandas as pd
from scipy import stats as st
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import KFold

warnings.filterwarnings("ignore")

X = pd.read_parquet("features.parquet")
cls = pd.read_parquet("classified.parquet")
cls["uninf"] = (cls["state"] == "UNINFORMATIVE").astype(int)
cls = cls[cls.SANGER_MODEL_ID.isin(X.index)]

# ---- how much of LN_IC50 is just the uninformative flag? ------------------
print("=" * 74)
print("How much of the standard target is explained by the flag alone?")
print("=" * 74)
rows = []
for d, s in cls.groupby("DRUG_NAME"):
    if len(s) < 200 or s.uninf.nunique() < 2:
        continue
    y = s["LN_IC50"].to_numpy()
    f = s["uninf"].to_numpy()
    r2 = np.corrcoef(y, f)[0, 1] ** 2
    rows.append((d, len(s), f.mean(), r2))
fl = pd.DataFrame(rows, columns=["drug", "n", "frac_uninf", "r2_flag_only"])
print(f"  drugs analysed: {len(fl)}")
print(f"  R^2 of LN_IC50 on the binary uninformative flag ALONE:")
print(f"    median {fl.r2_flag_only.median():.3f}   mean {fl.r2_flag_only.mean():.3f}   "
      f"p75 {fl.r2_flag_only.quantile(.75):.3f}   p90 {fl.r2_flag_only.quantile(.90):.3f}")
print(f"  drugs where the flag alone explains >50% of LN_IC50 variance: "
      f"{int((fl.r2_flag_only>0.5).sum())} / {len(fl)}")

# ---- P3 proper -----------------------------------------------------------
print("\n" + "=" * 74)
print("P3 — censorship classifier vs conventional regression (held-out cell lines)")
print("=" * 74)
res = []
kf = KFold(5, shuffle=True, random_state=0)
for d, s in cls.groupby("DRUG_NAME"):
    if len(s) < 250 or s.uninf.nunique() < 2 or min(s.uninf.sum(), (1 - s.uninf).sum()) < 30:
        continue
    xi = X.loc[s.SANGER_MODEL_ID].to_numpy(np.float32)
    yb = s["uninf"].to_numpy()
    yr = s["LN_IC50"].to_numpy()
    pt = (s["state"] == "POINT").to_numpy()
    pb = np.zeros(len(s)); pr = np.zeros(len(s))
    for tr, te in kf.split(xi):
        pb[te] = LogisticRegression(C=0.1, max_iter=2000).fit(xi[tr], yb[tr]).predict_proba(xi[te])[:, 1]
        pr[te] = Ridge(alpha=10.0).fit(xi[tr], yr[tr]).predict(xi[te])
    auc = roc_auc_score(yb, pb)
    rho_all = st.spearmanr(pr, yr).statistic
    rho_pt = st.spearmanr(pr[pt], yr[pt]).statistic if pt.sum() > 30 else np.nan
    res.append(dict(drug=d, n=len(s), frac_uninf=yb.mean(), auc=auc,
                    rho_all=rho_all, rho_point=rho_pt, n_point=int(pt.sum())))
r = pd.DataFrame(res)
print(f"  drugs evaluated: {len(r)}   (>=250 curves, both classes >=30)")
print(f"\n  CENSORSHIP CLASSIFIER (predicting only 'is it uninformative?'):")
print(f"    median AUROC {r.auc.median():.3f}   mean {r.auc.mean():.3f}   "
      f"IQR [{r.auc.quantile(.25):.3f}, {r.auc.quantile(.75):.3f}]")
print(f"    drugs with AUROC >= 0.80: {int((r.auc>=0.8).sum())} / {len(r)} "
      f"= {100*(r.auc>=0.8).mean():.1f}%")
print(f"    => pre-registered bar was median AUROC >= 0.80: "
      f"{'PASS' if r.auc.median()>=0.80 else 'BELOW BAR'}")

print(f"\n  CONVENTIONAL LN_IC50 REGRESSION (Spearman, held-out cell lines):")
print(f"    on ALL pairs            : median {r.rho_all.median():.3f}")
print(f"    on IDENTIFIED pairs only: median {r.rho_point.median():.3f}")
print(f"    drop when restricted to real IC50s: "
      f"{r.rho_all.median()-r.rho_point.median():+.3f}")
paired = r.dropna(subset=["rho_point"])
w = st.wilcoxon(paired.rho_all, paired.rho_point)
print(f"    Wilcoxon paired: p = {w.pvalue:.3g}  (n={len(paired)} drugs)")

print("\n  Correlation between a drug's censorship-AUROC and its apparent regression skill:")
print(f"    Spearman(auc, rho_all) = {st.spearmanr(r.auc, r.rho_all).statistic:+.3f}")
r.to_csv("p3_results.csv", index=False)
fl.to_csv("p3_flagvar.csv", index=False)
print("\nwrote p3_results.csv, p3_flagvar.csv")
