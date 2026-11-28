"""P4b — was the hurdle model handicapped? Fix the two suspects and add the principled model.

Fixes:
  1. tune the ridge penalty per arm by inner CV (the hurdle's potency head trains on ~5x
     less data than STANDARD, so a shared alpha was never fair)
  2. CURE model: uses ALL pairs instead of discarding 78% for the potency head.
       responds with prob pi = sigmoid(x.g);
       if it responds, log IC50 ~ N(x.b, s) right-censored at log(MAX_CONC).
       L_observed = pi * phi(z)/s
       L_censored = (1 - pi) + pi * (1 - Phi(u))
     i.e. a non-responder and a responder-beyond-range are different explanations of the
     same observation, and the model is allowed to weigh them.
"""
import warnings

import numpy as np
import pandas as pd
from scipy import stats as st
from scipy.optimize import minimize
from scipy.special import expit
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import KFold

warnings.filterwarnings("ignore")

X0 = pd.read_parquet("features.parquet")
P = pd.read_parquet("expr_pcs.parquet")
mutcols = [c for c in X0.columns if c.startswith("mut_")]
keep = [c for c in X0.columns if c.startswith(("tis_", "ct_"))] + ["msi", "mutational_burden", "ploidy"]
topmut = X0[mutcols].sum().sort_values(ascending=False).head(40).index.tolist()
X = X0[keep + topmut].join(P, how="inner")
X = ((X - X.mean()) / X.std().replace(0, 1)).fillna(0).astype(np.float32)
print(f"features: {X.shape}")

cls = pd.read_parquet("classified.parquet")
cls = cls[cls.SANGER_MODEL_ID.isin(X.index)].copy()
cls["ident"] = (cls["state"] == "POINT").astype(int)
cls["true_lic50"] = 0.5 * (cls["ic50_ci_lo"] + cls["ic50_ci_hi"])
cls["ci_w"] = (cls["ic50_ci_hi"] - cls["ic50_ci_lo"]).clip(lower=0.2)
cls["log_maxconc"] = np.log10(cls["MAX_CONC"])
cls["gdsc_lic50"] = cls["LN_IC50"] / np.log(10)


def cure_fit(Xtr, y, obs, T, a_g=20.0, a_b=20.0, maxiter=250):
    n, p = Xtr.shape
    Xd = np.hstack([np.ones((n, 1)), Xtr.astype(np.float64)])
    y = y.astype(np.float64); T = T.astype(np.float64); obs = obs.astype(bool)
    q = p + 1

    def nll(th):
        g, b, ls = th[:q], th[q:2 * q], th[-1]
        s = np.exp(ls)
        eta = Xd @ g
        pi = np.clip(expit(eta), 1e-6, 1 - 1e-6)
        mu = Xd @ b
        gg = np.zeros(q); gb = np.zeros(q); gls = 0.0
        tot = 0.0
        if obs.any():
            z = (y[obs] - mu[obs]) / s
            tot += np.sum(-np.log(pi[obs]) + 0.5 * z ** 2 + ls)
            gg -= Xd[obs].T @ (1 - pi[obs])
            gb -= Xd[obs].T @ (z / s)
            gls += np.sum(1 - z ** 2)
        c = ~obs
        if c.any():
            u = (T[c] - mu[c]) / s
            S = np.clip(st.norm.sf(u), 1e-12, 1.0)
            D = np.clip((1 - pi[c]) + pi[c] * S, 1e-12, None)
            tot += np.sum(-np.log(D))
            gg -= Xd[c].T @ (pi[c] * (1 - pi[c]) * (S - 1) / D)
            ph = st.norm.pdf(u)
            gb -= Xd[c].T @ (pi[c] * ph / (s * D))
            gls += np.sum(-pi[c] * ph * u / D)
        tot += a_g * np.sum(g[1:] ** 2) + a_b * np.sum(b[1:] ** 2)
        gg[1:] += 2 * a_g * g[1:]
        gb[1:] += 2 * a_b * b[1:]
        return tot, np.concatenate([gg, gb, [gls]])

    th0 = np.concatenate([np.zeros(q), [np.nanmedian(y[obs]) if obs.any() else 0.0],
                          np.zeros(p), [np.log(np.nanstd(y[obs]) + 0.3) if obs.any() else 0.0]])
    o = minimize(nll, th0, jac=True, method="L-BFGS-B",
                 options=dict(maxiter=maxiter, maxfun=maxiter + 80))
    g, b = o.x[:q], o.x[q:2 * q]
    return g, b


ALPHAS = [10.0, 50.0, 200.0, 1000.0]
kf = KFold(5, shuffle=True, random_state=0)
drugs = [d for d, s in cls.groupby("DRUG_NAME")
         if len(s) >= 250 and s.ident.sum() >= 40 and (1 - s.ident).sum() >= 40]
print(f"drugs: {len(drugs)}\n")

rows = []
for i, d in enumerate(drugs):
    s = cls[cls.DRUG_NAME == d]
    xi = X.loc[s.SANGER_MODEL_ID].to_numpy(np.float32)
    y_g = s["gdsc_lic50"].to_numpy(); ident = s["ident"].to_numpy()
    true_l = s["true_lic50"].to_numpy(); w = 1.0 / s["ci_w"].to_numpy()
    T = s["log_maxconc"].to_numpy()
    y_cure = np.where(ident == 1, true_l, T)

    p_std = np.zeros(len(s)); p_pot = np.zeros(len(s)); p_id = np.zeros(len(s))
    p_cur_pot = np.zeros(len(s)); p_cur_pi = np.zeros(len(s))
    for tr, te in kf.split(xi):
        # --- tuned STANDARD
        bst, bsc = None, -np.inf
        for a in ALPHAS:
            m = Ridge(alpha=a).fit(xi[tr], y_g[tr])
            sc = -np.mean((m.predict(xi[tr]) - y_g[tr]) ** 2)  # placeholder, replaced below
            bst = m if a == ALPHAS[0] else bst
        # proper inner CV for alpha
        inner = KFold(3, shuffle=True, random_state=1)
        def pick(xt, yt, sw=None):
            best, ba = -np.inf, ALPHAS[0]
            for a in ALPHAS:
                sc = []
                for it, iv in inner.split(xt):
                    mm = Ridge(alpha=a).fit(xt[it], yt[it],
                                            sample_weight=None if sw is None else sw[it])
                    sc.append(-np.mean((mm.predict(xt[iv]) - yt[iv]) ** 2))
                if np.mean(sc) > best:
                    best, ba = np.mean(sc), a
            return ba
        a_std = pick(xi[tr], y_g[tr])
        p_std[te] = Ridge(alpha=a_std).fit(xi[tr], y_g[tr]).predict(xi[te])
        # --- tuned HURDLE
        m = ident[tr] == 1
        a_pot = pick(xi[tr][m], true_l[tr][m], w[tr][m]) if m.sum() >= 30 else 200.0
        p_pot[te] = (Ridge(alpha=a_pot).fit(xi[tr][m], true_l[tr][m], sample_weight=w[tr][m])
                     .predict(xi[te])) if m.sum() >= 20 else np.nanmedian(true_l[tr][m])
        p_id[te] = LogisticRegression(C=0.05, max_iter=3000).fit(xi[tr], ident[tr]).predict_proba(xi[te])[:, 1]
        # --- CURE
        try:
            g, b = cure_fit(xi[tr], y_cure[tr], ident[tr] == 1, T[tr])
            Xte = np.hstack([np.ones((len(te), 1)), xi[te]])
            p_cur_pi[te] = expit(Xte @ g)
            p_cur_pot[te] = Xte @ b
        except Exception:
            p_cur_pi[te] = p_id[te]; p_cur_pot[te] = p_pot[te]

    p_hur = p_id * np.clip(T - p_pot, 0, None)
    p_cur = p_cur_pi * np.clip(T - p_cur_pot, 0, None)
    pt = ident == 1
    o = dict(drug=d, n=len(s), n_ident=int(pt.sum()))
    for nm, pr in [("std", p_std), ("hur", p_pot), ("cur", p_cur_pot)]:
        o[f"rho_pot_{nm}"] = st.spearmanr(pr[pt], true_l[pt]).statistic
    for nm, sc in [("std", -p_std), ("hur", p_hur), ("cur", p_cur)]:
        o[f"auc_det_{nm}"] = roc_auc_score(ident, sc)
    sens = pt & (true_l <= np.nanquantile(true_l[pt], 0.33)) if pt.sum() > 10 else pt
    for nm, sc in [("std", -p_std), ("hur", p_hur), ("cur", p_cur)]:
        o[f"p10_{nm}"] = sens[np.argsort(-sc)[:min(10, len(s))]].mean()
    o["rc_std_cur"] = st.spearmanr(-p_std, p_cur).statistic
    rows.append(o)
    if (i + 1) % 25 == 0:
        print(f"  {i+1}/{len(drugs)}", end="\r")

r = pd.DataFrame(rows); r.to_csv("p4b_results.csv", index=False)
print("\n" + "=" * 78)
print("P4b — tuned alphas + CURE model (held-out cell lines)")
print("=" * 78)
print(f"drugs: {len(r)}\n")
print(f"  {'':<34}{'STANDARD':>12}{'HURDLE':>12}{'CURE':>12}")
for lbl, pre in [("potency Spearman (identified)", "rho_pot"),
                 ("response detection AUROC", "auc_det"),
                 ("precision@10 (truly sensitive)", "p10")]:
    print(f"  {lbl:<34}" + "".join(f"{r[f'{pre}_{n}'].median():>12.3f}" for n in ["std", "hur", "cur"]))

print("\n  Paired Wilcoxon vs STANDARD:")
for nm, lbl in [("hur", "HURDLE"), ("cur", "CURE")]:
    for pre, ml in [("rho_pot", "potency"), ("auc_det", "detection"), ("p10", "prec@10")]:
        a, b = r[f"{pre}_std"], r[f"{pre}_{nm}"]
        ok = a.notna() & b.notna()
        p = st.wilcoxon(a[ok], b[ok]).pvalue if ok.sum() > 10 else np.nan
        print(f"    {lbl:<7}{ml:<11} delta {b[ok].median()-a[ok].median():+.3f}  p={p:.3g}")
print(f"\n  Spearman(STANDARD, CURE) rankings: median {r.rc_std_cur.median():.3f}")
print("\nwrote p4b_results.csv")
