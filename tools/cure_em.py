"""CURE model fitted by EM, which is stable where direct L-BFGS was not (see curecheck.py).

Latent z_i = 1 if pair i is a responder (a finite IC50 exists).
  observed (POINT)  -> z = 1 known, value y_i
  censored          -> z unknown; either a non-responder, or a responder with IC50 > T_i

E-step   w_i = pi_i * S_i / [(1 - pi_i) + pi_i * S_i]     for censored;  w_i = 1 for observed
M-step   pi  <- weighted logistic regression on w
         (b, s) <- weighted right-censored gaussian (Tobit) on responders

sigma is bounded away from 0 to stop the degenerate spike that blew up the direct optimiser.
"""
import warnings

import numpy as np
import pandas as pd
from scipy import stats as st
from scipy.optimize import minimize
from scipy.special import expit
from sklearn.linear_model import LogisticRegression

warnings.filterwarnings("ignore")

S_MIN, S_MAX = 0.15, 3.0


def _tobit_w(Xd, y, obs, T, w, a, s_init):
    """weighted right-censored gaussian; weights w are responder posteriors"""
    n, q = Xd.shape

    def nll(th):
        b, ls = th[:-1], np.clip(th[-1], np.log(S_MIN), np.log(S_MAX))
        s = np.exp(ls)
        mu = Xd @ b
        gb = np.zeros(q); gls = 0.0; tot = 0.0
        if obs.any():
            z = (y[obs] - mu[obs]) / s
            ww = w[obs]
            tot += np.sum(ww * (0.5 * z ** 2 + ls))
            gb -= Xd[obs].T @ (ww * z / s)
            gls += np.sum(ww * (1 - z ** 2))
        c = ~obs
        if c.any() and w[c].sum() > 1e-9:
            u = (T[c] - mu[c]) / s
            S = np.clip(st.norm.sf(u), 1e-12, 1.0)
            ww = w[c]
            tot += np.sum(-ww * np.log(S))
            lam = np.exp(st.norm.logpdf(u) - np.log(S))
            gb -= Xd[c].T @ (ww * lam / s)
            gls += np.sum(-ww * lam * u)
        tot += a * np.sum(b[1:] ** 2)
        g = np.concatenate([gb, [gls]])
        g[1:q] += 2 * a * b[1:]
        return tot, g

    th0 = np.concatenate([[np.average(y[obs], weights=w[obs]) if obs.any() else 0.0],
                          np.zeros(q - 1), [np.log(np.clip(s_init, S_MIN, S_MAX))]])
    o = minimize(nll, th0, jac=True, method="L-BFGS-B",
                 bounds=[(None, None)] * q + [(np.log(S_MIN), np.log(S_MAX))],
                 options=dict(maxiter=400, maxfun=500))
    return o.x[:-1], float(np.exp(np.clip(o.x[-1], np.log(S_MIN), np.log(S_MAX))))


def cure_em(Xtr, y, obs, T, a_g=1.0, a_b=50.0, iters=40, tol=1e-5):
    n, p = Xtr.shape
    Xd = np.hstack([np.ones((n, 1)), Xtr.astype(np.float64)])
    y = y.astype(np.float64); T = T.astype(np.float64); obs = obs.astype(bool)
    w = np.where(obs, 1.0, 0.5)
    b = np.zeros(p + 1); b[0] = np.median(y[obs]) if obs.any() else 0.0
    s = float(np.clip(np.std(y[obs]) if obs.any() else 1.0, S_MIN, S_MAX))
    g = np.zeros(p + 1)
    prev = None
    for it in range(iters):
        # M-step: responder probability
        lab = np.concatenate([np.ones(n), np.zeros(n)])
        sw = np.concatenate([w, 1.0 - w])
        keepm = sw > 1e-6
        lr = LogisticRegression(C=1.0 / max(a_g, 1e-6), max_iter=2000)
        lr.fit(np.vstack([Xd[:, 1:], Xd[:, 1:]])[keepm], lab[keepm], sample_weight=sw[keepm])
        g = np.concatenate([[lr.intercept_[0]], lr.coef_[0]])
        # M-step: potency among responders
        b, s = _tobit_w(Xd, y, obs, T, w, a_b, s)
        # E-step
        pi = np.clip(expit(Xd @ g), 1e-6, 1 - 1e-6)
        u = (T - Xd @ b) / s
        S = np.clip(st.norm.sf(u), 1e-12, 1.0)
        neww = np.where(obs, 1.0, pi * S / np.clip((1 - pi) + pi * S, 1e-12, None))
        d = np.max(np.abs(neww - w))
        w = neww
        if prev is not None and d < tol:
            break
        prev = d
    return g, b, s, it + 1, d


if __name__ == "__main__":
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
    cls["log_maxconc"] = np.log10(cls["MAX_CONC"])

    drugs = cls.groupby("DRUG_NAME").size().sort_values(ascending=False).head(60).index[:12]
    print(f"{'drug':<22}{'EM iters':>10}{'final dw':>12}{'sigma':>9}{'mean pi':>10}  restart agrees")
    print("-" * 78)
    ok = 0
    for d in drugs:
        s_ = cls[cls.DRUG_NAME == d]
        xi = X.loc[s_.SANGER_MODEL_ID].to_numpy(np.float32)
        ident = s_["ident"].to_numpy(); T = s_["log_maxconc"].to_numpy()
        y = np.where(ident == 1, s_["true_lic50"].to_numpy(), T)
        g, b, sg, it, dw = cure_em(xi, y, ident == 1, T)
        rng = np.random.default_rng(1)
        xi2 = xi + rng.normal(0, 1e-4, xi.shape).astype(np.float32)
        g2, b2, sg2, _, _ = cure_em(xi2, y, ident == 1, T)
        Xd = np.hstack([np.ones((len(xi), 1)), xi])
        p1, p2 = expit(Xd @ g), expit(Xd @ g2)
        agree = st.spearmanr(p1, p2).statistic > 0.99
        ok += agree and dw < 1e-3
        print(f"{d[:21]:<22}{it:>10}{dw:>12.2e}{sg:>9.3f}{p1.mean():>10.3f}  {'yes' if agree else 'no'}")
    print("-" * 78)
    print(f"stable fits: {ok}/12   (direct L-BFGS managed 3/12)")
