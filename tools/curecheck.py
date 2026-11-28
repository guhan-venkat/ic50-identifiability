"""Check whether the CURE model failed because it is unidentifiable or because it did not converge.

The two lead to different conclusions, and the first cannot be claimed if the second holds. A
sample of drugs is refitted with 10x the iteration budget and from a perturbed start, and the
optimiser's convergence report and final gradient norm are inspected. If many drugs fail, the
CURE arm of P4b was under-optimised and has to be re-run.
"""
import warnings

import numpy as np
import pandas as pd
from scipy import stats as st
from scipy.optimize import minimize
from scipy.special import expit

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
cls["log_maxconc"] = np.log10(cls["MAX_CONC"])


def nll_factory(Xtr, y, obs, T, a_g, a_b):
    n, p = Xtr.shape
    Xd = np.hstack([np.ones((n, 1)), Xtr.astype(np.float64)])
    y = y.astype(np.float64); T = T.astype(np.float64); obs = obs.astype(bool)
    q = p + 1

    def nll(th):
        g, b, ls = th[:q], th[q:2 * q], th[-1]
        s = np.exp(ls)
        pi = np.clip(expit(Xd @ g), 1e-6, 1 - 1e-6)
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
    return nll, q, p


drugs = (cls.groupby("DRUG_NAME").size().sort_values(ascending=False).head(60).index[:12])
print(f"{'drug':<22}{'iters':>7}{'budget':>8}  {'status':<10}{'|grad|':>10}{'nll':>12}  {'restart agrees':>15}")
print("-" * 92)
bad = 0
for d in drugs:
    s = cls[cls.DRUG_NAME == d]
    xi = X.loc[s.SANGER_MODEL_ID].to_numpy(np.float32)
    ident = s["ident"].to_numpy(); T = s["log_maxconc"].to_numpy()
    y = np.where(ident == 1, s["true_lic50"].to_numpy(), T)
    nll, q, p = nll_factory(xi, y, ident == 1, T, 20.0, 20.0)
    obs = ident == 1
    th0 = np.concatenate([np.zeros(q), [np.median(y[obs])], np.zeros(p), [np.log(y[obs].std() + .3)]])
    outs = []
    for budget in (250, 2500):
        o = minimize(nll, th0, jac=True, method="L-BFGS-B",
                     options=dict(maxiter=budget, maxfun=budget + 100))
        outs.append(o)
    o1, o2 = outs
    rng = np.random.default_rng(0)
    th1 = th0 + rng.normal(0, 0.05, size=th0.shape)
    o3 = minimize(nll, th1, jac=True, method="L-BFGS-B",
                  options=dict(maxiter=2500, maxfun=2600))
    agree = abs(o2.fun - o3.fun) < 0.01 * max(1.0, abs(o2.fun))
    conv = "OK" if o2.success else "NOT CONV"
    if not o2.success or abs(o1.fun - o2.fun) > 0.01 * abs(o2.fun):
        bad += 1
    print(f"{d[:21]:<22}{o2.nit:>7}{2500:>8}  {conv:<10}{np.linalg.norm(o2.jac):>10.3f}"
          f"{o2.fun:>12.1f}  {'yes' if agree else 'no':>15}"
          f"   (250-iter nll {o1.fun:.1f})")

print("-" * 92)
print(f"drugs where the 250-iteration budget was insufficient or did not converge: {bad}/12")
