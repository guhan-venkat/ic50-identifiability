"""E5b: like-for-like comparison of how much within-lineage genotype signal each response
encoding carries.

For each drug x driver gene: partial correlation between mutation status and the within-drug
rank of the response, both residualised on cancer-type indicators (a lineage-adjusted rank test).
Same method, same tests, for: the binary identified label, GDSC's LN_IC50, observed Emax.
Null: mutation profiles shuffled within cancer type (one seed per encoding, identical shuffle).

Run from data/work/.
"""
import numpy as np
import pandas as pd
from scipy import stats as st

rng = np.random.default_rng(11)
R = pd.read_parquet("GDSC2_rescored.parquet")
drv = pd.read_parquet("drivers.parquet")
cnt = drv.gene_symbol.value_counts()
genes = cnt[cnt >= 15].index.tolist()
mut = pd.crosstab(drv.model_id, drv.gene_symbol).clip(upper=1).reindex(columns=genes, fill_value=0)
lines = pd.Index(sorted(R.SANGER_MODEL_ID.unique()))
M = mut.reindex(lines).fillna(0).to_numpy(np.float64)
tis = R.drop_duplicates("SANGER_MODEL_ID").set_index("SANGER_MODEL_ID").reindex(lines)["TCGA_DESC"]
tis = tis.fillna("UNCLASSIFIED").to_numpy()

R["ident"] = R.ic50_is_concentration.astype(float)
R["neg_lic"] = -np.log10(R.gdsc_ic50_uM)          # higher = more sensitive, for all encodings
ENC = {"identified (binary)": "ident", "LN_IC50 (extrapolated)": "neg_lic", "Emax observed": "emax_obs"}


def resid(A, Z):
    beta, *_ = np.linalg.lstsq(Z, A, rcond=None)
    return A - Z @ beta


def run(Mx):
    out = {k: [] for k in ENC}
    for d, s in R.groupby("DRUG_ID"):
        f = s.ident.mean()
        if len(s) < 250 or f < 0.05 or f > 0.95:
            continue
        idx = lines.get_indexer(s.SANGER_MODEL_ID)
        X = Mx[idx]
        nm = X.sum(0)
        keep = (nm >= 10) & (nm <= len(s) - 10)
        Z = pd.get_dummies(tis[idx]).to_numpy(np.float64)
        Xr = resid(X[:, keep], Z)
        for name, col in ENC.items():
            y = st.rankdata(s[col].to_numpy())
            yr = resid(y[:, None], Z)[:, 0]
            num = Xr.T @ yr
            den = np.sqrt((Xr ** 2).sum(0) * (yr ** 2).sum())
            r = np.where(den > 0, num / np.where(den > 0, den, 1), 0)
            dof = len(s) - Z.shape[1] - 1
            t = r * np.sqrt(dof / np.maximum(1 - r ** 2, 1e-12))
            out[name].append(2 * st.t.sf(np.abs(t), dof))
    return {k: np.concatenate(v) for k, v in out.items()}


obs = run(M)
Mp = M.copy()
for k in np.unique(tis):
    ii = np.nonzero(tis == k)[0]
    Mp[ii] = M[rng.permutation(ii)]
nul = run(Mp)
print(f"tests per encoding: {len(next(iter(obs.values()))):,}")
print(f"{'encoding':<26}{'q<0.05 real':>13}{'q<0.05 null':>13}{'p<0.05 real':>13}{'p<0.05 null':>13}")
for k in ENC:
    qo = st.false_discovery_control(obs[k]); qn = st.false_discovery_control(nul[k])
    print(f"{k:<26}{(qo<0.05).sum():>13}{(qn<0.05).sum():>13}"
          f"{100*(obs[k]<0.05).mean():>12.2f}%{100*(nul[k]<0.05).mean():>12.2f}%")
