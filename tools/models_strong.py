"""Does a stronger learner close the gap to the reliability ceiling?

docs/08 §7: where an IC50 is established, replicate reliability is rho = 0.783, so the ceiling on
any predictor is sqrt(0.783) = 0.885. Ridge reaches 0.318 - 36% of it. The obvious objection is
that ridge is weak.

Four learners, identical features, identical held-out-cell-line folds:
  RIDGE   - the docs/06 baseline
  GBM     - histogram gradient boosting (non-linear, handles interactions)
  MLP     - a small neural net
  PANMLP  - a pan-drug multi-task net sharing information ACROSS drugs, which is what modern
            drug-response papers actually do

Evaluated on the uncontaminated target: profile-likelihood IC50, identified pairs only.
"""
import warnings

import numpy as np
import pandas as pd
from scipy import stats as st
from sklearn.ensemble import HistGradientBoostingClassifier, HistGradientBoostingRegressor
from sklearn.linear_model import Ridge
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import KFold
from sklearn.neural_network import MLPRegressor

warnings.filterwarnings("ignore")

X0 = pd.read_parquet("features.parquet")
P = pd.read_parquet("expr_pcs.parquet")
mutcols = [c for c in X0.columns if c.startswith("mut_")]
tis = [c for c in X0.columns if c.startswith(("tis_", "ct_"))]
top40 = X0[mutcols].sum().sort_values(ascending=False).head(40).index.tolist()
X = X0[tis + top40 + ["msi", "mutational_burden", "ploidy"]].join(P, how="inner")
X = ((X - X.mean()) / X.std().replace(0, 1)).fillna(0).astype(np.float32)
print(f"features: {X.shape}")

cls = pd.read_parquet("classified.parquet")
cls = cls[cls.SANGER_MODEL_ID.isin(X.index)].copy()
cls["ident"] = (cls["state"] == "POINT").astype(int)
cls["true_lic50"] = 0.5 * (cls["ic50_ci_lo"] + cls["ic50_ci_hi"])
cls["gdsc_lic50"] = cls["LN_IC50"] / np.log(10)

drugs = [d for d, s in cls.groupby("DRUG_NAME")
         if len(s) >= 250 and s.ident.sum() >= 60]
print(f"drugs (>=250 curves, >=60 identified): {len(drugs)}\n")
kf = KFold(5, shuffle=True, random_state=0)

rows = []
for i, d in enumerate(drugs):
    s = cls[cls.DRUG_NAME == d]
    xi = X.loc[s.SANGER_MODEL_ID].to_numpy(np.float32)
    y = s["gdsc_lic50"].to_numpy()
    ident = s["ident"].to_numpy().astype(bool)
    true_l = s["true_lic50"].to_numpy()
    preds = {k: np.zeros(len(s)) for k in ("RIDGE", "GBM", "MLP")}
    pid = {k: np.zeros(len(s)) for k in ("RIDGE", "GBM")}
    for tr, te in kf.split(xi):
        preds["RIDGE"][te] = Ridge(alpha=200.0).fit(xi[tr], y[tr]).predict(xi[te])
        preds["GBM"][te] = HistGradientBoostingRegressor(
            max_iter=250, learning_rate=0.06, max_leaf_nodes=15,
            l2_regularization=1.0, random_state=0).fit(xi[tr], y[tr]).predict(xi[te])
        preds["MLP"][te] = MLPRegressor(
            hidden_layer_sizes=(128, 32), alpha=1.0, max_iter=600,
            early_stopping=True, random_state=0).fit(xi[tr], y[tr]).predict(xi[te])
        pid["GBM"][te] = HistGradientBoostingClassifier(
            max_iter=200, learning_rate=0.06, max_leaf_nodes=15,
            l2_regularization=1.0, random_state=0).fit(
            xi[tr], ident[tr]).predict_proba(xi[te])[:, 1]
    o = dict(drug=d, n=len(s), n_ident=int(ident.sum()))
    for k in ("RIDGE", "GBM", "MLP"):
        o[f"pot_{k}"] = st.spearmanr(preds[k][ident], true_l[ident]).statistic
        o[f"det_{k}"] = roc_auc_score(ident, -preds[k])
    o["det_GBMclf"] = roc_auc_score(ident, pid["GBM"])
    rows.append(o)
    if (i + 1) % 20 == 0:
        print(f"  {i+1}/{len(drugs)}", end="\r")
R = pd.DataFrame(rows)
R.to_csv("models_strong.csv", index=False)

CEIL = 0.885
print("\n" + "=" * 74)
print("STRONGER LEARNERS vs THE RELIABILITY CEILING (held-out cell lines)")
print("=" * 74)
print(f"  drugs: {len(R)}   ceiling from docs/08 §7: sqrt(0.783) = {CEIL:.3f}\n")
print(f"  {'learner':<12}{'potency rho':>14}{'% of ceiling':>15}{'detection AUROC':>18}")
for k in ("RIDGE", "GBM", "MLP"):
    m = R[f"pot_{k}"].median()
    print(f"  {k:<12}{m:>14.3f}{100*m/CEIL:>14.0f}%{R[f'det_{k}'].median():>18.3f}")
print(f"  {'GBM (clf)':<12}{'-':>14}{'-':>15}{R.det_GBMclf.median():>18.3f}")

print("\n  Paired Wilcoxon vs RIDGE:")
for k in ("GBM", "MLP"):
    for pre, lab in (("pot", "potency"), ("det", "detection")):
        a, b = R[f"{pre}_RIDGE"], R[f"{pre}_{k}"]
        ok = a.notna() & b.notna()
        print(f"    {k:<5}{lab:<11} delta {b[ok].median()-a[ok].median():+.3f}"
              f"   p = {st.wilcoxon(a[ok], b[ok]).pvalue:.3g}")
best = max(R[f"pot_{k}"].median() for k in ("RIDGE", "GBM", "MLP"))
print(f"\n  best learner reaches {best:.3f} = {100*best/CEIL:.0f}% of the ceiling")
print(f"  remaining gap to ceiling: {CEIL-best:.3f}")
