"""P4c — two things the earlier runs left open.

(A) CIRCULARITY CHECK. P4/P4b scored potency against MY profile-likelihood IC50, and the
    POINT label also comes from my fit. Re-score against GDSC's OWN LN_IC50 restricted to
    POINT pairs. If the ranking of arms is unchanged, the conclusion is not an artefact of
    using my own target.

(B) HELD-OUT DRUGS, pre-registered in docs/01 Section 5 and still outstanding. Requires drug
    features: GDSC pathway + putative target, one-hot. Pan-drug model, GroupKFold by drug.
"""
import warnings

import numpy as np
import pandas as pd
from scipy import stats as st
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold, KFold

warnings.filterwarnings("ignore")

X0 = pd.read_parquet("features.parquet")
P = pd.read_parquet("expr_pcs.parquet")
mutcols = [c for c in X0.columns if c.startswith("mut_")]
keep = [c for c in X0.columns if c.startswith(("tis_", "ct_"))] + ["msi", "mutational_burden", "ploidy"]
topmut = X0[mutcols].sum().sort_values(ascending=False).head(40).index.tolist()
X = X0[keep + topmut].join(P, how="inner")
X = ((X - X.mean()) / X.std().replace(0, 1)).fillna(0).astype(np.float32)

cls = pd.read_parquet("classified.parquet")
cls = cls[cls.SANGER_MODEL_ID.isin(X.index)].copy()
cls["ident"] = (cls["state"] == "POINT").astype(int)
cls["true_lic50"] = 0.5 * (cls["ic50_ci_lo"] + cls["ic50_ci_hi"])
cls["ci_w"] = (cls["ic50_ci_hi"] - cls["ic50_ci_lo"]).clip(lower=0.2)
cls["log_maxconc"] = np.log10(cls["MAX_CONC"])
cls["gdsc_lic50"] = cls["LN_IC50"] / np.log(10)

# =============== (A) circularity check ==================================
print("=" * 76)
print("(A) CIRCULARITY — score potency against GDSC's OWN IC50 instead of mine")
print("=" * 76)
kf = KFold(5, shuffle=True, random_state=0)
ALPHAS = [10.0, 50.0, 200.0, 1000.0]
rows = []
drugs = [d for d, s in cls.groupby("DRUG_NAME")
         if len(s) >= 250 and s.ident.sum() >= 40 and (1 - s.ident).sum() >= 40]
inner = KFold(3, shuffle=True, random_state=1)


def pick(xt, yt, sw=None):
    best, ba = -np.inf, ALPHAS[0]
    for a in ALPHAS:
        sc = []
        for it, iv in inner.split(xt):
            mm = Ridge(alpha=a).fit(xt[it], yt[it], sample_weight=None if sw is None else sw[it])
            sc.append(-np.mean((mm.predict(xt[iv]) - yt[iv]) ** 2))
        if np.mean(sc) > best:
            best, ba = np.mean(sc), a
    return ba


for d in drugs:
    s = cls[cls.DRUG_NAME == d]
    xi = X.loc[s.SANGER_MODEL_ID].to_numpy(np.float32)
    y_g = s["gdsc_lic50"].to_numpy(); ident = s["ident"].to_numpy()
    true_l = s["true_lic50"].to_numpy(); w = 1.0 / s["ci_w"].to_numpy()
    p_std = np.zeros(len(s)); p_pot = np.zeros(len(s))
    for tr, te in kf.split(xi):
        p_std[te] = Ridge(alpha=pick(xi[tr], y_g[tr])).fit(xi[tr], y_g[tr]).predict(xi[te])
        m = ident[tr] == 1
        a_p = pick(xi[tr][m], true_l[tr][m], w[tr][m]) if m.sum() >= 30 else 200.0
        p_pot[te] = Ridge(alpha=a_p).fit(xi[tr][m], true_l[tr][m],
                                         sample_weight=w[tr][m]).predict(xi[te])
    pt = ident == 1
    rows.append(dict(drug=d,
                     std_vs_mine=st.spearmanr(p_std[pt], true_l[pt]).statistic,
                     hur_vs_mine=st.spearmanr(p_pot[pt], true_l[pt]).statistic,
                     std_vs_gdsc=st.spearmanr(p_std[pt], y_g[pt]).statistic,
                     hur_vs_gdsc=st.spearmanr(p_pot[pt], y_g[pt]).statistic))
a = pd.DataFrame(rows)
print(f"  drugs: {len(a)}   (potency scored on POINT pairs only)")
print(f"  {'target':<26}{'STANDARD':>12}{'HURDLE':>12}")
print(f"  {'my profile-likelihood IC50':<26}{a.std_vs_mine.median():>12.3f}{a.hur_vs_mine.median():>12.3f}")
print(f"  {'GDSC own LN_IC50':<26}{a.std_vs_gdsc.median():>12.3f}{a.hur_vs_gdsc.median():>12.3f}")
print(f"\n  Arm ordering preserved under both targets: "
      f"{'YES' if (a.std_vs_mine.median()>a.hur_vs_mine.median()) == (a.std_vs_gdsc.median()>a.hur_vs_gdsc.median()) else 'NO'}")
print("  (STANDARD is trained on GDSC's target, so scoring against it favours STANDARD;")
print("   this is the conservative direction for the conclusion we are drawing.)")

# =============== (B) held-out drugs =====================================
print("\n" + "=" * 76)
print("(B) HELD-OUT DRUGS (pre-registered) — pan-drug model, GroupKFold by drug")
print("=" * 76)
g = cls.copy()
dfeat = pd.get_dummies(g["PATHWAY_NAME"].fillna("NA"), prefix="pw").astype(np.float32)
tgt = g["PUTATIVE_TARGET"].fillna("NA").str.split(",").explode().str.strip()
tt = pd.crosstab(tgt.index, tgt).clip(upper=1)
tt = tt.loc[:, tt.sum() >= 500]
tt.columns = [f"tg_{c}" for c in tt.columns]
D = pd.concat([dfeat, tt.reindex(g.index).fillna(0).astype(np.float32)], axis=1)
C = X.loc[g.SANGER_MODEL_ID].reset_index(drop=True)
M = pd.concat([C, D.reset_index(drop=True)], axis=1).to_numpy(np.float32)
print(f"  pan-drug matrix: {M.shape[0]:,} pairs x {M.shape[1]} features "
      f"({C.shape[1]} cell + {D.shape[1]} drug)")

y_g = g["gdsc_lic50"].to_numpy(); ident = g["ident"].to_numpy()
true_l = g["true_lic50"].to_numpy(); w = 1.0 / g["ci_w"].to_numpy()
grp = g["DRUG_NAME"].to_numpy()
gkf = GroupKFold(5)
ps = np.zeros(len(g)); pp = np.zeros(len(g)); pi = np.zeros(len(g))
for tr, te in gkf.split(M, groups=grp):
    ps[te] = Ridge(alpha=200.0).fit(M[tr], y_g[tr]).predict(M[te])
    m = ident[tr] == 1
    pp[te] = Ridge(alpha=200.0).fit(M[tr][m], true_l[tr][m],
                                    sample_weight=w[tr][m]).predict(M[te])
    pi[te] = LogisticRegression(C=0.05, max_iter=2000).fit(M[tr], ident[tr]).predict_proba(M[te])[:, 1]
pt = ident == 1
print(f"  potency Spearman on identified pairs  STANDARD {st.spearmanr(ps[pt], true_l[pt]).statistic:.3f}"
      f"   HURDLE {st.spearmanr(pp[pt], true_l[pt]).statistic:.3f}")
print(f"  detection AUROC                       STANDARD {roc_auc_score(ident, -ps):.3f}"
      f"   HURDLE {roc_auc_score(ident, pi):.3f}")
print(f"  (held-out CELL LINE numbers for reference: potency ~0.32, detection ~0.77)")
a.to_csv("p4c_circularity.csv", index=False)
print("\nwrote p4c_circularity.csv")
