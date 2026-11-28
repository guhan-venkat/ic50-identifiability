"""P3 re-run WITH expression, as flagged in docs/04 Section 4.

The mutation-only result (median AUROC 0.720) stands as recorded regardless of what this shows.
Reported side by side.
"""
import warnings

import numpy as np
import pandas as pd
from scipy import stats as st
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import KFold

warnings.filterwarnings("ignore")

X0 = pd.read_parquet("features.parquet")
P = pd.read_parquet("expr_pcs.parquet")
X = X0.join(P, how="inner")
print(f"combined features: {X.shape[0]} cell lines x {X.shape[1]} "
      f"({X0.shape[1]} mut/tissue + {P.shape[1]} expression PCs)")

cls = pd.read_parquet("classified.parquet")
cls["uninf"] = (cls["state"] == "UNINFORMATIVE").astype(int)
cls = cls[cls.SANGER_MODEL_ID.isin(X.index)]
print(f"curves retained: {len(cls):,}\n")

kf = KFold(5, shuffle=True, random_state=0)
res = []
for d, s in cls.groupby("DRUG_NAME"):
    if len(s) < 250 or s.uninf.nunique() < 2 or min(s.uninf.sum(), (1 - s.uninf).sum()) < 30:
        continue
    xi = X.loc[s.SANGER_MODEL_ID].to_numpy(np.float32)
    yb = s["uninf"].to_numpy(); yr = s["LN_IC50"].to_numpy()
    pt = (s["state"] == "POINT").to_numpy()
    pb = np.zeros(len(s)); pr = np.zeros(len(s))
    for tr, te in kf.split(xi):
        pb[te] = LogisticRegression(C=0.05, max_iter=3000).fit(xi[tr], yb[tr]).predict_proba(xi[te])[:, 1]
        pr[te] = Ridge(alpha=50.0).fit(xi[tr], yr[tr]).predict(xi[te])
    res.append(dict(drug=d, n=len(s), auc=roc_auc_score(yb, pb),
                    rho_all=st.spearmanr(pr, yr).statistic,
                    rho_point=st.spearmanr(pr[pt], yr[pt]).statistic if pt.sum() > 30 else np.nan))
r = pd.DataFrame(res)
old = pd.read_csv("p3_results.csv")

print("=" * 72)
print("P3 WITH vs WITHOUT expression (held-out cell lines, same drugs where possible)")
print("=" * 72)
j = old.merge(r, on="drug", suffixes=("_mut", "_expr"))
print(f"  drugs compared: {len(j)}")
print(f"\n  censorship AUROC   mutation+tissue : median {j.auc_mut.median():.3f}")
print(f"                     + expression    : median {j.auc_expr.median():.3f}"
      f"   (delta {j.auc_expr.median()-j.auc_mut.median():+.3f})")
print(f"    drugs >= 0.80: {int((j.auc_expr>=0.8).sum())}/{len(j)} "
      f"= {100*(j.auc_expr>=0.8).mean():.1f}%  (was {100*(j.auc_mut>=0.8).mean():.1f}%)")
print(f"    pre-registered bar 0.80: "
      f"{'PASS' if j.auc_expr.median()>=0.80 else 'still BELOW BAR'}")
w = st.wilcoxon(j.auc_expr, j.auc_mut)
print(f"    paired Wilcoxon (expr vs mut): p = {w.pvalue:.3g}")

print(f"\n  regression Spearman, all pairs     : {j.rho_all_expr.median():.3f} "
      f"(was {j.rho_all_mut.median():.3f})")
print(f"  regression Spearman, identified only: {j.rho_point_expr.median():.3f} "
      f"(was {j.rho_point_mut.median():.3f})")
print(f"  drop when restricted: {j.rho_all_expr.median()-j.rho_point_expr.median():+.3f}")
p2 = j.dropna(subset=["rho_point_expr"])
print(f"  paired Wilcoxon: p = {st.wilcoxon(p2.rho_all_expr, p2.rho_point_expr).pvalue:.3g}")
print(f"\n  Spearman(censorship AUROC, apparent regression skill) = "
      f"{st.spearmanr(r.auc, r.rho_all).statistic:+.3f}  (was +0.676)")
r.to_csv("p3b_results.csv", index=False)
print("\nwrote p3b_results.csv")
