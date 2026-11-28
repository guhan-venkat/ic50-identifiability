"""E22 (docs/13, pre-registered 2026-11-20): is E7's decomposition of the pooled metric specific to GDSC2?

E7's predictors (DRUG, ADD, GBM), features, settings and scoring, unchanged, on two more screens:
  GDSC1   states rebuilt from GDSC1 raw wells with the GDSC2 pipeline (data/work_gdsc1/:
          normalize.py, hillfit.py linear, sigmacheck.py, hillfit.py with GDSC1's own Hill sigma;
          states by the release.py rule). Target: GDSC1's published LN_IC50 (GDSC1.xlsx, release 8.5).
  CTRPv2  nine-screen states (e1_fits.parquet). Target: AAC as distributed by PharmacoDB. Lines
          mapped to Cell Model Passports IDs by normalized name; ambiguous names dropped; duplicate
          (line, compound) curves: most points, then lowest exp_id. No pathway indicators.
Splits: random pairs KFold(5, shuffle, seed 0) and held-out cell lines GroupKFold(5).
Scores: pooled r, exact explained-variance shares (between drug / flag / potency on identified /
tail on unidentified), median within-drug r, detection AUROC, potency Spearman on identified curves
against the profile-likelihood midpoint (AAC is oriented so that higher = more sensitive).

Run from data/work/ (CPU):  python ../../tools/e22_decomposition_screens.py
Needs openpyxl for GDSC1.xlsx. Writes e22_decomposition.csv, e22_pairs_{GDSC1,CTRPv2}.parquet and
e22_pred_{screen}_{split}_{predictor}.npy (for E23).
"""
import re
import warnings

import numpy as np
import pandas as pd
from scipy import stats as st
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold, KFold

warnings.filterwarnings("ignore")

# ---- E7's cell-line features, unchanged ---------------------------------------------------
X0 = pd.read_parquet("features.parquet")
P = pd.read_parquet("expr_pcs.parquet")
mutcols = [c for c in X0.columns if c.startswith("mut_")]
tis = [c for c in X0.columns if c.startswith(("tis_", "ct_"))]
top40 = X0[mutcols].sum().sort_values(ascending=False).head(40).index.tolist()
X = X0[tis + top40 + ["msi", "mutational_burden", "ploidy"]].join(P, how="inner")
X = ((X - X.mean()) / X.std().replace(0, 1)).fillna(0).astype(np.float32)


def gdsc1_table():
    h = pd.read_parquet("../work_gdsc1/hillfit_hs.parquet")
    top = h.ic50_ci_hi.max()
    h["state"] = np.where(h.no_ic50_compatible, "UNINFORMATIVE",
                          np.where(h.ic50_ci_hi >= top - 1e-9, "LOWER", "POINT"))
    h["true_l"] = np.where(h.state == "POINT", 0.5 * (h.ic50_ci_lo + h.ic50_ci_hi), np.nan)
    g = pd.read_excel("GDSC1.xlsx")
    c = g.merge(h[["SANGER_MODEL_ID", "DRUG_ID", "state", "true_l"]], on=["SANGER_MODEL_ID", "DRUG_ID"], how="inner")
    print(f"GDSC1: published curves {len(g):,}; with a rebuilt fit {len(c):,}; "
          f"unidentified among rebuilt {(h.state != 'POINT').mean():.4f}")
    c = c[c.SANGER_MODEL_ID.isin(X.index)].reset_index(drop=True)
    return pd.DataFrame({"SANGER_MODEL_ID": c.SANGER_MODEL_ID, "dkey": c.DRUG_ID,
                         "y": c.LN_IC50 / np.log(10), "ident": (c.state == "POINT").astype(int),
                         "true_l": c.true_l, "lmax": np.log10(c.MAX_CONC), "pathway": c.PATHWAY_NAME}), +1


def norm(s):
    return re.sub(r"[^a-z0-9]", "", str(s).lower())


def ctrp_table():
    m = pd.read_csv("model_list.csv.gz", usecols=["model_id", "model_name", "synonyms"])
    lut = {}
    for _, r in m.iterrows():
        names = [r.model_name] + (str(r.synonyms).split(";") if pd.notna(r.synonyms) else [])
        for nm in names:
            k = norm(nm)
            if k:
                lut.setdefault(k, set()).add(r.model_id)
    e = pd.read_parquet("e1_fits.parquet", columns=["dataset", "exp_id", "npts", "cell", "compound_id",
                                                    "state", "AAC", "ci_lo", "ci_hi", "max_conc"])
    e = e[e.dataset == "CTRPv2"].copy()
    ids = e.cell.map(lambda s: lut.get(norm(s), set()))
    e["SANGER_MODEL_ID"] = ids.map(lambda s: next(iter(s)) if len(s) == 1 else None)
    nl = e.cell.nunique()
    ok_lines = e.dropna(subset=["SANGER_MODEL_ID"]).cell.nunique()
    amb = e.cell[ids.map(len) > 1].nunique()
    e = e.dropna(subset=["SANGER_MODEL_ID", "AAC"])
    e = e.sort_values(["cell", "compound_id", "npts", "exp_id"], ascending=[True, True, False, True])
    e = e.drop_duplicates(["cell", "compound_id"])
    e = e.drop_duplicates(["SANGER_MODEL_ID", "compound_id"])
    print(f"CTRPv2: {nl} lines, {ok_lines} mapped uniquely ({amb} ambiguous); curves kept {len(e):,}")
    e = e[e.SANGER_MODEL_ID.isin(X.index)].reset_index(drop=True)
    return pd.DataFrame({"SANGER_MODEL_ID": e.SANGER_MODEL_ID, "dkey": e.compound_id, "y": e.AAC,
                         "ident": (e.state == "POINT").astype(int),
                         "true_l": np.where(e.state == "POINT", 0.5 * (e.ci_lo + e.ci_hi), np.nan),
                         "lmax": np.log10(e.max_conc), "pathway": None}), -1


def run(c, sgn, screen, split_name, folds):
    """E7's run(), with the target orientation sgn (+1: lower = more sensitive; -1: AAC)."""
    N = len(c)
    y = c.y.to_numpy()
    ident = c.ident.to_numpy().astype(bool)
    Xc = X.loc[c.SANGER_MODEL_ID].to_numpy(np.float32)
    pw = (pd.get_dummies(c["pathway"]).to_numpy(np.float32) if c["pathway"].notna().any()
          else np.zeros((N, 0), np.float32))

    def fit_additive(tr, iters=10):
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

    pred = {k: np.full(N, np.nan) for k in ("DRUG", "ADD", "GBM")}
    for k, (tr, te) in enumerate(folds):
        mu, de, ce = fit_additive(tr)
        dte = de.reindex(c.dkey.iloc[te]).to_numpy()
        cte = ce.reindex(c.SANGER_MODEL_ID.iloc[te]).to_numpy()
        pred["DRUG"][te] = np.where(np.isnan(dte), np.nan, mu + np.nan_to_num(dte))
        pred["ADD"][te] = np.where(np.isnan(dte), np.nan, mu + np.nan_to_num(dte) + np.nan_to_num(cte))
        ds = drug_summ(tr)

        def feats(idx):
            d = ds.reindex(c.dkey.iloc[idx]).to_numpy(np.float32)
            return np.hstack([Xc[idx], d, c.lmax.to_numpy(np.float32)[idx, None], pw[idx]])
        m = HistGradientBoostingRegressor(max_iter=400, learning_rate=0.08, max_leaf_nodes=63,
                                          l2_regularization=1.0, random_state=0)
        m.fit(feats(tr), y[tr])
        pred["GBM"][te] = m.predict(feats(te))
        print(f"    {screen} {split_name} fold {k+1} done", end="\r", flush=True)
    print()
    out = []
    for name, p in pred.items():
        ok = np.isfinite(p)
        if ok.mean() < 0.5:
            continue
        yy, pp = y[ok], p[ok]
        r = np.corrcoef(yy, pp)[0, 1]
        wd, det, pot = [], [], []
        for d, s in c[ok].groupby("dkey"):
            i = s.index.to_numpy()
            if np.std(p[i]) == 0:
                continue
            wd.append(st.pearsonr(y[i], p[i]).statistic)
            if 10 <= s.ident.sum() <= len(s) - 10:
                det.append(roc_auc_score(s.ident, -sgn * p[i]))
            ii = i[ident[i]]
            if len(ii) >= 20:
                pot.append(st.spearmanr(sgn * p[ii], c.true_l.to_numpy()[ii]).statistic)
        e = y - p
        cd = c[ok]
        dmean_y = cd.groupby("dkey").y.transform("mean").to_numpy()
        dmean_e = pd.Series(e[ok], index=cd.index).groupby(cd.dkey).transform("mean").to_numpy()
        comp = {"between_drug": ((dmean_y - yy.mean()) ** 2).sum() - ((dmean_e - e[ok].mean()) ** 2).sum()}
        sm_y = cd.groupby(["dkey", "ident"]).y.transform("mean").to_numpy()
        sm_e = pd.Series(e[ok], index=cd.index).groupby([cd.dkey, cd.ident]).transform("mean").to_numpy()
        comp["flag"] = ((sm_y - dmean_y) ** 2).sum() - ((sm_e - dmean_e) ** 2).sum()
        idm = cd.ident.to_numpy().astype(bool)
        wy, we = yy - sm_y, e[ok] - sm_e
        comp["potency_identified"] = (wy[idm] ** 2).sum() - (we[idm] ** 2).sum()
        comp["tail_unidentified"] = (wy[~idm] ** 2).sum() - (we[~idm] ** 2).sum()
        tot = sum(comp.values())
        np.save(f"e22_pred_{screen}_{split_name.replace(' ', '_')}_{name}.npy", p)
        out.append(dict(screen=screen, split=split_name, predictor=name, n_pairs=int(ok.sum()),
                        n_drugs=c.dkey.nunique(), n_lines=c.SANGER_MODEL_ID.nunique(), pooled_r=r,
                        **{f"share_{k}": v / tot for k, v in comp.items()},
                        within_drug_r=np.nanmedian(wd), detection_auroc=np.nanmedian(det),
                        potency_rho_identified=np.nanmedian(pot), n_drugs_pot=len(pot)))
    return out


rows = []
for screen, (c, sgn) in (("GDSC1", gdsc1_table()), ("CTRPv2", ctrp_table())):
    print(f"{screen}: pairs {len(c):,}, drugs {c.dkey.nunique()}, lines {c.SANGER_MODEL_ID.nunique()}, "
          f"identified {c.ident.mean():.3f}")
    y = c.y.to_numpy(); sst = ((y - y.mean()) ** 2).sum()
    dm = c.groupby("dkey").y.transform("mean").to_numpy()
    dsm = c.groupby(["dkey", "ident"]).y.transform("mean").to_numpy()
    idn = c.ident.to_numpy().astype(bool)
    print(f"  target variance: between drugs {((dm-y.mean())**2).sum()/sst:.3f}, flag {((dsm-dm)**2).sum()/sst:.3f}, "
          f"identified within {((y-dsm)[idn]**2).sum()/sst:.3f}, unidentified within {((y-dsm)[~idn]**2).sum()/sst:.3f}")
    c.to_parquet(f"e22_pairs_{screen}.parquet", index=False)
    rows += run(c, sgn, screen, "random pairs", KFold(5, shuffle=True, random_state=0).split(c))
    rows += run(c, sgn, screen, "held-out cell lines", GroupKFold(5).split(c, groups=c.SANGER_MODEL_ID))
R = pd.DataFrame(rows)
pd.set_option("display.width", 250)
print("\n" + R.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
R.to_csv("e22_decomposition.csv", index=False)

print("\nPRE-REGISTERED (docs/13 E22)")
q = R.set_index(["screen", "split", "predictor"])
a1 = q.loc[("GDSC1", "random pairs", "DRUG"), "pooled_r"]; a2 = q.loc[("GDSC1", "random pairs", "GBM"), "share_potency_identified"]
print(f"  E22a GDSC1 random: drug-only pooled r {a1:.3f} (bar >= 0.75); GBM potency share {100*a2:.1f}% (bar < 10%) -> "
      f"{'PASS' if a1 >= 0.75 and a2 < 0.10 else 'FAIL'}")
b1 = q.loc[("CTRPv2", "random pairs", "GBM"), "share_between_drug"]; b2 = q.loc[("CTRPv2", "random pairs", "GBM"), "share_potency_identified"]
print(f"  E22b CTRPv2 random: GBM between-drug share {100*b1:.1f}% (bar >= 50%); potency share {100*b2:.1f}% (bar < 10%) -> "
      f"{'PASS' if b1 >= 0.50 and b2 < 0.10 else 'FAIL'}")
for s in ("GDSC1", "CTRPv2"):
    v = q.loc[(s, "held-out cell lines", "GBM"), "potency_rho_identified"]
    print(f"  E22c {s} held-out cells: GBM potency rho {v:.3f} (bar < 0.45) -> {'PASS' if v < 0.45 else 'FAIL'}")
print("wrote e22_decomposition.csv")
