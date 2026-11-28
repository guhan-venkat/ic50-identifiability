"""E6 (docs/13): is identification confounded by proliferation rate?

Hafner et al. (Nat Methods 2016) showed IC50 and Emax depend on the number of divisions during
the assay: slow-growing lines look resistant. If unidentified curves are disproportionately slow
growers, part of what docs/02 calls lineage biology is a growth-rate nuisance.

Doubling times: gCSI (Haverty et al. 2016), matched to GDSC2 lines by normalised name (453 lines).
Per drug: partial correlation of log doubling time with (a) identification and (b) the within-drug
rank of LN_IC50, both residualised on cancer type. Null: doubling times shuffled within cancer type.
Then: how much of the lineage effect on identification survives adjustment for doubling time.

Run from data/work/.
"""
import re

import numpy as np
import pandas as pd
from scipy import stats as st
from sklearn.linear_model import LogisticRegression

rng = np.random.default_rng(3)
norm = lambda s: re.sub(r"[^A-Z0-9]", "", str(s).upper())
g = pd.read_csv("ext/OUTPUT/gCSI_GRmetrics_v1.3.tsv", sep="\t")
dt = g.groupby("Norm_CellLineName").doublingtime.median()
m = pd.read_csv("model_list.csv.gz")
m["k"] = m.model_name.map(norm)
R = pd.read_parquet("GDSC2_rescored.parquet")
R["ldt"] = np.log2(R.SANGER_MODEL_ID.map(m.set_index("model_id").k).map(dt))
R = R.dropna(subset=["ldt"])
R["ident"] = R.ic50_is_concentration.astype(float)
R["lic"] = np.log10(R.gdsc_ic50_uM)
print(f"curves with doubling time: {len(R):,}, lines {R.SANGER_MODEL_ID.nunique()}")


def resid(A, Z):
    beta, *_ = np.linalg.lstsq(Z, A, rcond=None)
    return A - Z @ beta


def partial(y, x, Z):
    yr, xr = resid(y[:, None], Z)[:, 0], resid(x[:, None], Z)[:, 0]
    den = np.sqrt((yr ** 2).sum() * (xr ** 2).sum())
    r = (yr @ xr) / den if den > 0 else 0.0
    dof = len(y) - Z.shape[1] - 1
    t = r * np.sqrt(dof / max(1 - r * r, 1e-12))
    return r, 2 * st.t.sf(abs(t), dof)


rows = []
for d, s in R.groupby("DRUG_ID"):
    f = s.ident.mean()
    if len(s) < 150 or f < 0.05 or f > 0.95:
        continue
    Z = pd.get_dummies(s.TCGA_DESC).to_numpy(float)
    x = s.ldt.to_numpy()
    r_id, p_id = partial(s.ident.to_numpy(), x, Z)
    r_ic, p_ic = partial(st.rankdata(s.lic.to_numpy()), x, Z)
    xs = x.copy()
    for k in np.unique(s.TCGA_DESC):
        ii = np.nonzero(s.TCGA_DESC.to_numpy() == k)[0]
        xs[ii] = x[rng.permutation(ii)]
    r_nul, p_nul = partial(s.ident.to_numpy(), xs, Z)
    # lineage effect on identification, with and without doubling time (McFadden pseudo-R2)
    y = s.ident.to_numpy()
    ll0 = st.bernoulli.logpmf(y, y.mean()).sum()
    def ll(X):
        mdl = LogisticRegression(C=1.0, max_iter=2000).fit(X, y)
        pr = np.clip(mdl.predict_proba(X)[:, 1], 1e-9, 1 - 1e-9)
        return (y * np.log(pr) + (1 - y) * np.log(1 - pr)).sum()
    r2_t = 1 - ll(Z) / ll0
    r2_d = 1 - ll(x[:, None]) / ll0
    r2_td = 1 - ll(np.hstack([Z, x[:, None]])) / ll0
    rows.append(dict(drug=s.DRUG_NAME.iat[0], n=len(s), ident=f, r_ident=r_id, p_ident=p_id,
                     r_ic50=r_ic, p_ic50=p_ic, r_null=r_nul, p_null=p_nul, r2_tissue=r2_t, r2_dt=r2_d,
                     r2_both=r2_td))
D = pd.DataFrame(rows)
D["q_ident"] = st.false_discovery_control(D.p_ident)
D["q_ic50"] = st.false_discovery_control(D.p_ic50)
D["q_null"] = st.false_discovery_control(D.p_null)
print(f"drugs: {len(D)}")
print(f"identification ~ log doubling time | cancer type:  q<0.05 in {(D.q_ident<0.05).sum()} "
      f"(null {(D.q_null<0.05).sum()});  median partial r {D.r_ident.median():+.3f}; "
      f"negative (slower -> less identified) in {100*(D.r_ident<0).mean():.0f}% of drugs")
print(f"LN_IC50 rank ~ log doubling time | cancer type:    q<0.05 in {(D.q_ic50<0.05).sum()}; "
      f"median partial r {D.r_ic50.median():+.3f}; positive (slower -> higher IC50) in "
      f"{100*(D.r_ic50>0).mean():.0f}%")
print(f"\nMcFadden R2 for identification, median over drugs: cancer type {D.r2_tissue.median():.3f}, "
      f"doubling time alone {D.r2_dt.median():.3f}, both {D.r2_both.median():.3f}")
print(f"share of the cancer-type R2 that doubling time alone reproduces: "
      f"{(D.r2_dt / D.r2_tissue).median():.2f} (median)")
print("\nstrongest drugs:")
print(D.sort_values("p_ident").head(12)[["drug", "n", "ident", "r_ident", "q_ident", "r_ic50"]]
      .to_string(index=False, float_format=lambda v: f"{v:.3g}"))
D.to_csv("e6_growth_rate.csv", index=False)
