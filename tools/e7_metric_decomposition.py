"""E7 (docs/13): what the field's headline metric is made of.

Most pan-drug papers train one model over all (cell line, drug) pairs of GDSC LN_IC50, split pairs
at random, and report a pooled Pearson r (or RMSE) over the test pairs. That number mixes three
things: (1) between-drug differences in potency range, (2) within-drug detection of which curves
never reach 50% (the 77.6%), and (3) within-drug potency among curves that establish an IC50.

This script computes the same pooled metric for predictors that know progressively more, and
scores every predictor on all three components separately.

Predictors (out-of-fold, fitted on the training fold only):
  DRUG      drug mean
  ADD       drug mean + cell-line mean (two-way additive; uses no biological features)
  GBM       gradient boosting on 205 cell features + training-fold drug summaries
Splits: random pairs (what most papers use), held-out cell lines, held-out drugs.

Run from data/work/.
"""
import warnings

import numpy as np
import pandas as pd
from scipy import stats as st
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold, KFold

warnings.filterwarnings("ignore")

X0 = pd.read_parquet("features.parquet")
P = pd.read_parquet("expr_pcs.parquet")
mutcols = [c for c in X0.columns if c.startswith("mut_")]
tis = [c for c in X0.columns if c.startswith(("tis_", "ct_"))]
top40 = X0[mutcols].sum().sort_values(ascending=False).head(40).index.tolist()
X = X0[tis + top40 + ["msi", "mutational_burden", "ploidy"]].join(P, how="inner")
X = ((X - X.mean()) / X.std().replace(0, 1)).fillna(0).astype(np.float32)

c = pd.read_parquet("classified.parquet")
c = c[c.SANGER_MODEL_ID.isin(X.index)].reset_index(drop=True)
c["y"] = c["LN_IC50"] / np.log(10)                     # GDSC's target, log10 uM
c["ident"] = (c["state"] == "POINT").astype(int)
c["true_l"] = 0.5 * (c["ic50_ci_lo"] + c["ic50_ci_hi"])
c["lmax"] = np.log10(c["MAX_CONC"])
c["dkey"] = c["DRUG_ID"]
N = len(c)
print(f"pairs {N:,}, drugs {c.dkey.nunique()}, cell lines {c.SANGER_MODEL_ID.nunique()}")

# ---- variance decomposition of the target itself -----------------------------------------
y = c.y.to_numpy()
sst = ((y - y.mean()) ** 2).sum()
dm = c.groupby("dkey").y.transform("mean").to_numpy()
ssb = ((dm - y.mean()) ** 2).sum()
dsm = c.groupby(["dkey", "ident"]).y.transform("mean").to_numpy()
ss_state = ((dsm - dm) ** 2).sum()
ident = c.ident.to_numpy().astype(bool)
ss_ident_within = ((y[ident] - dsm[ident]) ** 2).sum()
ss_unid_within = ((y[~ident] - dsm[~ident]) ** 2).sum()
print("\nVARIANCE OF GDSC2 LN_IC50 (log10), share of total sum of squares")
print(f"  between drugs                              {100*ssb/sst:6.1f}%")
print(f"  within drug, identified vs not (the flag)  {100*ss_state/sst:6.1f}%")
print(f"  within drug & state, IDENTIFIED curves     {100*ss_ident_within/sst:6.1f}%   <- potency")
print(f"  within drug & state, unidentified curves   {100*ss_unid_within/sst:6.1f}%")

Xc = X.loc[c.SANGER_MODEL_ID].to_numpy(np.float32)
pw = pd.get_dummies(c["PATHWAY_NAME"]).to_numpy(np.float32)


def fit_additive(tr, iters=10):
    """drug + cell effects by alternating means on the training fold."""
    s = c.iloc[tr]
    mu = s.y.mean()
    ce = pd.Series(0.0, index=s.SANGER_MODEL_ID.unique())
    for _ in range(iters):
        de = (s.y - mu - ce.reindex(s.SANGER_MODEL_ID).to_numpy()).groupby(s.dkey.to_numpy()).mean()
        ce = (s.y - mu - de.reindex(s.dkey).to_numpy()).groupby(s.SANGER_MODEL_ID.to_numpy()).mean()
    return mu, de, ce


def drug_summ(tr):
    s = c.iloc[tr]
    g = s.groupby("dkey")
    return pd.DataFrame({"dmean": g.y.mean(), "dsd": g.y.std(), "dfid": g.ident.mean()})


def run(split_name, folds):
    pred = {k: np.full(N, np.nan) for k in ("DRUG", "ADD", "GBM")}
    for k, (tr, te) in enumerate(folds):
        mu, de, ce = fit_additive(tr)
        dte = de.reindex(c.dkey.iloc[te]).to_numpy()
        cte = ce.reindex(c.SANGER_MODEL_ID.iloc[te]).to_numpy()
        pred["DRUG"][te] = np.where(np.isnan(dte), np.nan, mu + np.nan_to_num(dte))
        pred["ADD"][te] = np.where(np.isnan(dte), np.nan,
                                   mu + np.nan_to_num(dte) + np.nan_to_num(cte))
        ds = drug_summ(tr)
        def feats(idx):
            d = ds.reindex(c.dkey.iloc[idx]).to_numpy(np.float32)
            return np.hstack([Xc[idx], d, c.lmax.to_numpy(np.float32)[idx, None], pw[idx]])
        m = HistGradientBoostingRegressor(max_iter=400, learning_rate=0.08, max_leaf_nodes=63,
                                          l2_regularization=1.0, random_state=0)
        m.fit(feats(tr), c.y.to_numpy()[tr])
        pred["GBM"][te] = m.predict(feats(te))
        print(f"    {split_name} fold {k+1} done", end="\r")
    print()
    out = []
    for name, p in pred.items():
        ok = np.isfinite(p)
        if ok.mean() < 0.5:
            continue
        yy, pp = y[ok], p[ok]
        r = np.corrcoef(yy, pp)[0, 1]
        rmse = np.sqrt(np.mean((yy - pp) ** 2))
        r2 = 1 - ((yy - pp) ** 2).sum() / ((yy - yy.mean()) ** 2).sum()
        wd, det, pot = [], [], []
        for d, s in c[ok].groupby("dkey"):
            i = s.index.to_numpy()
            if np.std(p[i]) == 0:
                continue
            wd.append(st.pearsonr(y[i], p[i]).statistic)
            if 10 <= s.ident.sum() <= len(s) - 10:
                det.append(roc_auc_score(s.ident, -p[i]))
            ii = i[ident[i]]
            if len(ii) >= 20:
                pot.append(st.spearmanr(p[ii], c.true_l.to_numpy()[ii]).statistic)
        # exact share of the pooled explained sum of squares that each component supplies:
        # explained SS = SST - SSE, split along the same nesting as the target decomposition
        e = y - p
        comp = {}
        cd = c[ok]
        dmean_y = cd.groupby("dkey").y.transform("mean").to_numpy()
        dmean_e = pd.Series(e[ok], index=cd.index).groupby(cd.dkey).transform("mean").to_numpy()
        comp["between_drug"] = ((dmean_y - yy.mean()) ** 2).sum() - ((dmean_e - e[ok].mean()) ** 2).sum()
        sm_y = cd.groupby(["dkey", "ident"]).y.transform("mean").to_numpy()
        sm_e = pd.Series(e[ok], index=cd.index).groupby([cd.dkey, cd.ident]).transform("mean").to_numpy()
        comp["flag"] = ((sm_y - dmean_y) ** 2).sum() - ((sm_e - dmean_e) ** 2).sum()
        idm = cd.ident.to_numpy().astype(bool)
        wy, we = yy - sm_y, e[ok] - sm_e
        comp["potency_identified"] = (wy[idm] ** 2).sum() - (we[idm] ** 2).sum()
        comp["tail_unidentified"] = (wy[~idm] ** 2).sum() - (we[~idm] ** 2).sum()
        tot = sum(comp.values())
        shares = {f"share_{k}": v / tot for k, v in comp.items()}
        np.save(f"e7_pred_{split_name.replace(' ', '_')}_{name}.npy", p)
        out.append(dict(split=split_name, predictor=name, pooled_r=r, pooled_R2=r2, rmse=rmse, **shares,
                        within_drug_r=np.nanmedian(wd), detection_auroc=np.nanmedian(det),
                        potency_rho_identified=np.nanmedian(pot), n_drugs_pot=len(pot)))
    return out


rows = []
rows += run("random pairs", KFold(5, shuffle=True, random_state=0).split(Xc))
rows += run("held-out cell lines", GroupKFold(5).split(Xc, groups=c.SANGER_MODEL_ID))
rows += run("held-out drugs", GroupKFold(5).split(Xc, groups=c.dkey))
R = pd.DataFrame(rows)
pd.set_option("display.width", 200)
print("\n" + R.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
R.to_csv("e7_metric_decomposition.csv", index=False)
print("\nwrote e7_metric_decomposition.csv")
