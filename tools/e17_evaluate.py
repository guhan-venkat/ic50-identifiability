"""E17 evaluation (docs/13 E17): score the published architectures exactly as E7/E8/E11 scored theirs.

Inputs (data/work/): e17_inputs.npz (tools/e17_prep.py), e17_preds/ (one npz per model x split x
fold, fetched from the Modal volume drb-e17), E7's saved out-of-fold predictions, classified.parquet,
features.parquet, expr_pcs.parquet, GDSC2_rescored.parquet (pathways).

Every comparison is on the identical test rows: E7's pairs whose line has the published models'
inputs and whose drug has a structure (195,279 pairs, 241 drugs, 937 lines).

Per split and predictor: pooled Pearson r on log10 IC50, the exact split of explained variance
(between drug / identification flag / extrapolated tail / potency on identified curves), median
within-drug r, detection AUROC and potency Spearman against the profile-likelihood IC50 on
identified curves. Baselines fitted on the same folds: E7's drug mean, drug + cell-line mean and
gradient boosting; per-drug ridge (205 features, alpha 200); and a general-sensitivity score built
only from training rows (a line's mean within-drug rank over other drugs, the drug's pathway and
name excluded; no features). Under held-out cells that score does not exist for a new line, so
ridge predicts it from the 205 features (E11's construction).

Identification states: `primary` (default) = the Hill-sigma classification used for the headline
77.6% and the released table (GDSC2_rescored); `linear` = the stricter linear-sigma classification
stored in classified.parquet, which E7, E8, docs/04 and docs/12 used. Both are reported.

Run from data/work/:
  uv run --with pandas --with numpy --with pyarrow --with scipy --with scikit-learn python ../../tools/e17_evaluate.py [primary|linear]
"""
import glob
import json
import sys
import warnings

import numpy as np
import pandas as pd
from scipy import stats as st
from sklearn.linear_model import Ridge
from sklearn.metrics import roc_auc_score

warnings.filterwarnings("ignore")
Z = np.load("e17_inputs.npz", allow_pickle=True)
use = Z["use"]
N = len(use)
y = Z["ln_ic50"].astype(np.float64) / np.log(10)           # log10 uM, E7's scale
CLS = sys.argv[1] if len(sys.argv) > 1 else "primary"
if CLS == "linear":
    ident = Z["ident"].astype(bool)
    true_l = Z["true_l"].astype(np.float64)
else:                                   # rebuild E7's row order and attach the primary states
    _X0 = pd.read_parquet("features.parquet"); _P = pd.read_parquet("expr_pcs.parquet")
    _c = pd.read_parquet("classified.parquet", columns=["SANGER_MODEL_ID", "DRUG_ID", "LN_IC50"])
    _c = _c[_c.SANGER_MODEL_ID.isin(_X0.join(_P, how="inner").index)].reset_index(drop=True)
    assert np.allclose(_c.LN_IC50.to_numpy(np.float32), Z["ln_ic50"]), "row order differs from e17_inputs"
    _r = pd.read_parquet("GDSC2_rescored.parquet", columns=["SANGER_MODEL_ID", "DRUG_ID", "ic50_is_concentration",
                                                            "ic50_log10_lo", "ic50_log10_hi"])
    _c = _c.merge(_r, on=["SANGER_MODEL_ID", "DRUG_ID"], how="left")
    assert len(_c) == len(Z["use"])
    ident = _c.ic50_is_concentration.fillna(False).to_numpy(bool)
    true_l = (0.5 * (_c.ic50_log10_lo + _c.ic50_log10_hi)).to_numpy(np.float64)
print(f"classification: {CLS}; identified share on E17 rows {ident[Z['use']].mean():.3f}")
line, drug = Z["line"], Z["drug"]
lines, drugs = Z["lines"], Z["drugs"]
FOLD = {"random": Z["fold_random"], "cells": Z["fold_cells"], "drugs": Z["fold_drugs"]}
E7TAG = {"random": "random_pairs", "cells": "held-out_cell_lines", "drugs": "held-out_drugs"}
NAME = {"graphdrp": "GraphDRP", "tcnns": "tCNNS", "deepcdr": "DeepCDR"}

R = pd.read_parquet("GDSC2_rescored.parquet", columns=["DRUG_ID", "DRUG_NAME", "PATHWAY_NAME"]).drop_duplicates("DRUG_ID")
dinfo = R.set_index("DRUG_ID").reindex(drugs)

# ---------------- published-model predictions ----------------
pred = {}
logs = []
for f in sorted(glob.glob("e17_preds/*.npz")):
    z = np.load(f, allow_pickle=True)
    lg = json.loads(str(z["log"]))
    key = (lg["model"], lg["split"])
    pred.setdefault(key, np.full(N, np.nan))
    pred[key][z["te"]] = z["pred_ln"] / np.log(10)
    logs.append({k: v for k, v in lg.items() if k != "hist"})
L = pd.DataFrame(logs)
if len(L):
    print("runs found:", len(L), "\n", L.groupby(["model", "split"]).agg(folds=("k", "size"), epochs=("epochs_run", "median"),
      best=("best_epoch", "median"), minutes=("minutes", "sum")).to_string())

# ---------------- baselines on the same folds ----------------
X0 = pd.read_parquet("features.parquet"); P = pd.read_parquet("expr_pcs.parquet")
mutcols = [c for c in X0.columns if c.startswith("mut_")]
tis = [c for c in X0.columns if c.startswith(("tis_", "ct_"))]
top40 = X0[mutcols].sum().sort_values(ascending=False).head(40).index.tolist()
X = X0[tis + top40 + ["msi", "mutational_burden", "ploidy"]].join(P, how="inner")
X = ((X - X.mean()) / X.std().replace(0, 1)).fillna(0).astype(np.float32)
XL = X.reindex(lines).to_numpy()                              # lines x 205, same order as line index

for split in FOLD:
    for b in ("DRUG", "ADD", "GBM"):         # E7 saved no DRUG/ADD for held-out drugs (undefined there)
        fn = f"e7_pred_{E7TAG[split]}_{b}.npy"
        if glob.glob(fn):
            pred[(b, split)] = np.load(fn)


def within_drug_rank(rows):
    """percentile rank of log IC50 within drug among `rows` (0 = most sensitive) -> lines x drugs."""
    s = pd.DataFrame({"l": line[rows], "d": drug[rows], "y": y[rows]})
    s["rk"] = s.groupby("d").y.rank(pct=True)
    W = np.full((len(lines), len(drugs)), np.nan)
    W[s.l.to_numpy(), s.d.to_numpy()] = s.rk.to_numpy()
    return W


def gs_for(W, d):
    """mean rank over drugs outside d's pathway and name."""
    keep = ~((dinfo.PATHWAY_NAME.to_numpy() == dinfo.PATHWAY_NAME.iloc[d]) |
             (dinfo.DRUG_NAME.to_numpy() == dinfo.DRUG_NAME.iloc[d]))
    return np.nanmean(W[:, keep], axis=1)


eval_drugs = [d for d in np.unique(drug[use])
              if (use & (drug == d)).sum() >= 250 and (use & (drug == d) & ident).sum() >= 60]
print(f"\nE8-style evaluation drugs (>= 250 curves, >= 60 identified, E17 rows): {len(eval_drugs)}")
for split, f in FOLD.items():
    gs = np.full(N, np.nan)
    rg = np.full(N, np.nan)
    for k in range(5):
        tr = np.where(use & (f != k))[0]
        te = np.where(use & (f == k))[0]
        W = within_drug_rank(tr)
        if split in ("random", "drugs"):
            for d in np.unique(drug[te]):
                t = te[drug[te] == d]
                gs[t] = gs_for(W, d)[line[t]]
        else:                       # held-out cells: GS of training lines -> ridge from features
            trl = np.unique(line[tr])
            for d in np.unique(drug[te]):
                t = te[drug[te] == d]
                g = gs_for(W, d)
                ok = trl[np.isfinite(g[trl])]
                gs[t] = Ridge(alpha=200.0).fit(XL[ok], g[ok]).predict(XL[line[t]])
            for d in eval_drugs:    # per-drug ridge on 205 features (docs/12 winner)
                s_tr = tr[drug[tr] == d]; s_te = te[drug[te] == d]
                if len(s_te):
                    rg[s_te] = Ridge(alpha=200.0).fit(XL[line[s_tr]], y[s_tr]).predict(XL[line[s_te]])
    pred[("GS", split)] = gs
    if split == "cells":
        pred[("RIDGE", split)] = rg

np.savez_compressed(f"e17_allpreds_{CLS}.npz", use=use, **{f"{n}__{s}": v for (n, s), v in pred.items()})  # for E23

# ---------------- target decomposition on these rows ----------------
idx = np.where(use)[0]
yy = y[idx]
dm = pd.Series(yy).groupby(drug[idx]).transform("mean").to_numpy()
dsm = pd.Series(yy).groupby([drug[idx], ident[idx]]).transform("mean").to_numpy()
sst = ((yy - yy.mean()) ** 2).sum()
print("\nVARIANCE OF log10 IC50 ON E17 ROWS: between drugs {:.1%}, flag {:.1%}, tail {:.1%}, potency {:.1%}".format(
    ((dm - yy.mean()) ** 2).sum() / sst, ((dsm - dm) ** 2).sum() / sst,
    ((yy - dsm)[~ident[idx]] ** 2).sum() / sst, ((yy - dsm)[ident[idx]] ** 2).sum() / sst))


def score(p, split, name):
    ok = use & np.isfinite(p)
    if ok.sum() < 0.5 * use.sum():
        return None
    i = np.where(ok)[0]
    out = dict(split=split, predictor=name, n_pairs=len(i))
    wd, det, pot, per = [], [], [], []
    for d in np.unique(drug[i]):
        j = i[drug[i] == d]
        if np.std(p[j]) == 0:
            continue
        wd.append(st.pearsonr(y[j], p[j]).statistic)
        a = det_ = pot_ = np.nan
        if 10 <= ident[j].sum() <= len(j) - 10:
            det_ = roc_auc_score(ident[j], -p[j]); det.append(det_)
        jj = j[ident[j]]
        if len(jj) >= 20:
            pot_ = st.spearmanr(p[jj], true_l[jj]).statistic; pot.append(pot_)
        per.append(dict(split=split, predictor=name, drug=int(drugs[d]), pot=pot_, det=det_))
    out.update(within_drug_r=np.nanmedian(wd), detection_auroc=np.nanmedian(det),
               potency_rho=np.nanmedian(pot), n_drugs_pot=len(pot))
    if name != "GS":                # GS is a rank score, not on the IC50 scale
        yy, pp = y[i], p[i]
        out["pooled_r"] = np.corrcoef(yy, pp)[0, 1]
        e = yy - pp
        dd, ii = drug[i], ident[i]
        dmy = pd.Series(yy).groupby(dd).transform("mean").to_numpy()
        dme = pd.Series(e).groupby(dd).transform("mean").to_numpy()
        smy = pd.Series(yy).groupby([dd, ii]).transform("mean").to_numpy()
        sme = pd.Series(e).groupby([dd, ii]).transform("mean").to_numpy()
        comp = {"between_drug": ((dmy - yy.mean()) ** 2).sum() - ((dme - e.mean()) ** 2).sum(),
                "flag": ((smy - dmy) ** 2).sum() - ((sme - dme) ** 2).sum()}
        wy, we = yy - smy, e - sme
        comp["potency_identified"] = (wy[ii] ** 2).sum() - (we[ii] ** 2).sum()
        comp["tail_unidentified"] = (wy[~ii] ** 2).sum() - (we[~ii] ** 2).sum()
        tot = sum(comp.values())
        out.update({f"share_{k}": v / tot for k, v in comp.items()})
    return out, per


rows, perdrug = [], []
order = ["DRUG", "ADD", "GBM", "RIDGE", "GS", "graphdrp", "tcnns", "deepcdr"]
for split in FOLD:
    for name in order:
        if (name, split) in pred:
            r = score(pred[(name, split)], split, NAME.get(name, name))
            if r:
                rows.append(r[0]); perdrug += r[1]
T = pd.DataFrame(rows)
PD = pd.DataFrame(perdrug)
pd.set_option("display.width", 250)
cols = ["split", "predictor", "pooled_r", "share_between_drug", "share_flag", "share_tail_unidentified",
        "share_potency_identified", "within_drug_r", "detection_auroc", "potency_rho", "n_drugs_pot"]
print("\n" + T[cols].to_string(index=False, float_format=lambda v: f"{v:.3f}"))
T.to_csv(f"e17_results_{CLS}.csv", index=False)
PD.to_csv(f"e17_perdrug_{CLS}.csv", index=False)

# ---------------- pre-registered verdicts ----------------
pub = [m for m in ["GraphDRP", "tCNNS", "DeepCDR"] if m in set(T.predictor)]
if not pub:
    sys.exit("no published-model predictions found in e17_preds/; baselines only")
print("\nPRE-REGISTERED (docs/13 E17)")
a = T[(T.split == "random") & T.predictor.isin(pub)]
for _, r in a.iterrows():
    print(f"  E17a {r.predictor:<9} pooled r {r.pooled_r:.3f} (bar >= 0.85)  potency share "
          f"{100*r.share_potency_identified:.1f}% (bar < 10%)  -> "
          f"{'PASS' if r.pooled_r >= 0.85 and r.share_potency_identified < 0.10 else 'FAIL'}")
c8 = PD[(PD.split == "cells") & PD.drug.isin(drugs[eval_drugs])]
piv = c8.pivot_table(index="drug", columns="predictor", values="pot")
for m in pub + ["GS"]:
    if m in piv:
        dlt = (piv[m] - piv["RIDGE"]).dropna()
        tag = f"-> {'PASS' if dlt.median() <= 0.03 else 'FAIL'}" if m in pub else "(baseline)"
        print(f"  E17b {m:<9} held-out cells, {len(dlt)} drugs: potency {piv[m].median():.3f} vs ridge "
              f"{piv['RIDGE'].median():.3f}  diff {dlt.median():+.3f} (Wilcoxon p = {st.wilcoxon(dlt).pvalue:.2g}) {tag}")
dd = PD[PD.split == "drugs"].pivot_table(index="drug", columns="predictor", values="pot")
best = max(pub, key=lambda m: dd[m].median() if m in dd else -1)
dl = (dd[best] - dd["GS"]).dropna()
print(f"  E17c best published on held-out drugs = {best}: potency {dd[best].median():.3f} vs training-only GS "
      f"{dd['GS'].median():.3f}  diff {dl.median():+.3f} (Wilcoxon p = {st.wilcoxon(dl).pvalue:.2g}, "
      f"{len(dl)} drugs) -> {'PASS' if dl.median() < 0.05 else 'FAIL'}")
rr = PD[PD.split == "random"].pivot_table(index="drug", columns="predictor", values="pot")
for m in pub:
    dl = (rr[m] - rr["GS"]).dropna()
    print(f"  (report) random pairs {m:<9} potency {rr[m].median():.3f} vs training-only GS {rr['GS'].median():.3f}: "
          f"diff {dl.median():+.3f} (p = {st.wilcoxon(dl).pvalue:.2g})")
print(f"\nwrote e17_results_{CLS}.csv, e17_perdrug_{CLS}.csv")
