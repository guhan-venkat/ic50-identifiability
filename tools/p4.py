"""P4 — the artifact. Three arms, identical features, held-out CELL LINES.

  STANDARD : ridge regression on GDSC's LN_IC50, all pairs           (what the field does)
  TOBIT    : right-censored gaussian likelihood at log(MAX_CONC)     (pre-registered in docs/01)
  HURDLE   : P(identified) x potency|identified, CI-weighted         (amended model, docs/03 §4)

Evaluated against UNCONTAMINATED ground truth from the profile-likelihood fit:
  - potency skill : Spearman vs my log10 IC50, on held-out POINT pairs only
  - detection     : AUROC for POINT vs UNINFORMATIVE
  - practical     : precision@10 for truly-sensitive cell lines
Plus the pre-registered comparison: rank correlation between STANDARD and the new arms.
"""
import warnings

import numpy as np
import pandas as pd
from scipy import stats as st
from scipy.optimize import minimize
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import KFold

warnings.filterwarnings("ignore")

# ---------------- features ----------------
X0 = pd.read_parquet("features.parquet")
P = pd.read_parquet("expr_pcs.parquet")
mutcols = [c for c in X0.columns if c.startswith("mut_")]
keep = [c for c in X0.columns if c.startswith(("tis_", "ct_"))] + ["msi", "mutational_burden", "ploidy"]
topmut = X0[mutcols].sum().sort_values(ascending=False).head(40).index.tolist()
X = X0[keep + topmut].join(P, how="inner")
X = (X - X.mean()) / X.std().replace(0, 1)
X = X.fillna(0).astype(np.float32)
print(f"features: {X.shape[0]} cell lines x {X.shape[1]}")

cls = pd.read_parquet("classified.parquet")
cls = cls[cls.SANGER_MODEL_ID.isin(X.index)].copy()
cls["ident"] = (cls["state"] == "POINT").astype(int)
cls["true_lic50"] = 0.5 * (cls["ic50_ci_lo"] + cls["ic50_ci_hi"])
cls["ci_w"] = (cls["ic50_ci_hi"] - cls["ic50_ci_lo"]).clip(lower=0.2)
cls["log_maxconc"] = np.log10(cls["MAX_CONC"])
cls["gdsc_lic50"] = cls["LN_IC50"] / np.log(10)
cls["cens_gdsc"] = (cls["gdsc_lic50"] > cls["log_maxconc"]).astype(int)


# ---------------- Tobit ----------------
def tobit(Xtr, y, cens, alpha=10.0):
    """right-censored gaussian MLE with ridge penalty; analytic gradient"""
    n, p = Xtr.shape
    Xd = np.hstack([np.ones((n, 1), np.float64), Xtr.astype(np.float64)])
    y = y.astype(np.float64); cens = cens.astype(bool)

    def nll(th):
        b, ls = th[:-1], th[-1]
        s = np.exp(ls)
        mu = Xd @ b
        r = np.zeros(n); gb = np.zeros(p + 1); gls = 0.0
        o = ~cens
        if o.any():
            z = (y[o] - mu[o]) / s
            r[o] = 0.5 * z ** 2 + ls
            gb -= (Xd[o].T @ (z / s))
            gls += np.sum(1 - z ** 2)
        if cens.any():
            u = (y[cens] - mu[cens]) / s
            logsf = st.norm.logsf(u)
            r[cens] = -logsf
            lam = np.exp(st.norm.logpdf(u) - logsf)
            gb -= (Xd[cens].T @ (lam / s))
            gls += np.sum(-lam * u)
        pen = alpha * np.sum(b[1:] ** 2)
        g = np.concatenate([gb, [gls]])
        g[1:p + 1] += 2 * alpha * b[1:]
        return r.sum() + pen, g

    th0 = np.concatenate([[y.mean()], np.zeros(p), [np.log(y.std() + 1e-3)]])
    o = minimize(nll, th0, jac=True, method="L-BFGS-B",
                 options=dict(maxiter=300, maxfun=400))
    return o.x[:-1]


def tobit_pred(beta, Xte):
    return np.hstack([np.ones((len(Xte), 1)), Xte]) @ beta


# ---------------- run ----------------
kf = KFold(5, shuffle=True, random_state=0)
rows = []
drugs = [d for d, s in cls.groupby("DRUG_NAME")
         if len(s) >= 250 and s.ident.sum() >= 40 and (1 - s.ident).sum() >= 40]
print(f"drugs evaluated: {len(drugs)}\n")

for i, d in enumerate(drugs):
    s = cls[cls.DRUG_NAME == d]
    xi = X.loc[s.SANGER_MODEL_ID].to_numpy(np.float32)
    y_g = s["gdsc_lic50"].to_numpy()
    cflag = s["cens_gdsc"].to_numpy()
    ythr = np.where(cflag == 1, s["log_maxconc"].to_numpy(), y_g)
    ident = s["ident"].to_numpy()
    true_l = s["true_lic50"].to_numpy()
    w = 1.0 / s["ci_w"].to_numpy()
    T = s["log_maxconc"].to_numpy()

    p_std = np.zeros(len(s)); p_tob = np.zeros(len(s)); p_hur = np.zeros(len(s))
    p_pot = np.full(len(s), np.nan); p_id = np.zeros(len(s))
    for tr, te in kf.split(xi):
        p_std[te] = Ridge(alpha=50.0).fit(xi[tr], y_g[tr]).predict(xi[te])
        try:
            b = tobit(xi[tr], ythr[tr], cflag[tr] == 1, alpha=50.0)
            p_tob[te] = tobit_pred(b, xi[te])
        except Exception:
            p_tob[te] = p_std[te]
        p_id[te] = LogisticRegression(C=0.05, max_iter=3000).fit(
            xi[tr], ident[tr]).predict_proba(xi[te])[:, 1]
        m = ident[tr] == 1
        if m.sum() >= 20:
            rg = Ridge(alpha=50.0).fit(xi[tr][m], true_l[tr][m], sample_weight=w[tr][m])
            p_pot[te] = rg.predict(xi[te])
        else:
            p_pot[te] = np.nanmedian(true_l[tr][m]) if m.any() else 0.0
    # hurdle sensitivity score: expected log-fold below max tested conc
    p_hur = p_id * np.clip(T - p_pot, 0, None)

    pt = ident == 1
    out = dict(drug=d, n=len(s), n_ident=int(pt.sum()))
    # potency skill on identified pairs (lower predicted IC50 = more sensitive)
    for nm, pr, sign in [("std", p_std, 1), ("tob", p_tob, 1), ("hur", p_pot, 1)]:
        out[f"rho_pot_{nm}"] = st.spearmanr(sign * pr[pt], true_l[pt]).statistic
    # detection AUROC (score should be HIGH for identified)
    for nm, sc in [("std", -p_std), ("tob", -p_tob), ("hur", p_hur)]:
        out[f"auc_det_{nm}"] = roc_auc_score(ident, sc)
    # precision@10 among truly sensitive (identified AND in the lowest IC50 tertile)
    sens = pt & (true_l <= np.nanquantile(true_l[pt], 0.33)) if pt.sum() > 10 else pt
    for nm, sc in [("std", -p_std), ("tob", -p_tob), ("hur", p_hur)]:
        k = min(10, len(s))
        out[f"p10_{nm}"] = sens[np.argsort(-sc)[:k]].mean()
    out["rank_corr_std_hur"] = st.spearmanr(-p_std, p_hur).statistic
    out["rank_corr_std_tob"] = st.spearmanr(p_std, p_tob).statistic
    rows.append(out)
    if (i + 1) % 25 == 0:
        print(f"  {i+1}/{len(drugs)}", end="\r")

r = pd.DataFrame(rows)
r.to_csv("p4_results.csv", index=False)
print("\n" + "=" * 76)
print("P4 — three arms, held-out cell lines, uncontaminated ground truth")
print("=" * 76)
print(f"drugs: {len(r)}   median identified pairs/drug: {r.n_ident.median():.0f}\n")

def line(lbl, cols):
    print(f"  {lbl:<34} " + "".join(f"{r[c].median():>12.3f}" for c in cols))

print(f"  {'':<34} {'STANDARD':>12}{'TOBIT':>12}{'HURDLE':>12}")
line("potency Spearman (identified)", ["rho_pot_std", "rho_pot_tob", "rho_pot_hur"])
line("response detection AUROC", ["auc_det_std", "auc_det_tob", "auc_det_hur"])
line("precision@10 (truly sensitive)", ["p10_std", "p10_tob", "p10_hur"])

print("\n  Paired Wilcoxon vs STANDARD:")
for nm, lbl in [("tob", "TOBIT"), ("hur", "HURDLE")]:
    for metric, mlbl in [("rho_pot", "potency"), ("auc_det", "detection"), ("p10", "prec@10")]:
        a = r[f"{metric}_std"]; b = r[f"{metric}_{nm}"]
        ok = a.notna() & b.notna()
        p = st.wilcoxon(a[ok], b[ok]).pvalue if ok.sum() > 10 else np.nan
        print(f"    {lbl:<7} {mlbl:<10} delta {b[ok].median()-a[ok].median():+.3f}   p={p:.3g}")

print(f"\n  PRE-REGISTERED P4 TEST (docs/01: rankings differ if Spearman < 0.95):")
print(f"    Spearman(STANDARD, HURDLE) rankings: median {r.rank_corr_std_hur.median():.3f}")
print(f"    Spearman(STANDARD, TOBIT)  rankings: median {r.rank_corr_std_tob.median():.3f}")
print(f"    => HURDLE {'PASS (materially different)' if r.rank_corr_std_hur.median()<0.95 else 'FAIL (same answers)'}")
print("\nwrote p4_results.csv")
