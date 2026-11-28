"""E11 (lead from E7 and E8): how much of within-drug "potency" is a drug-agnostic property of
the cell line?

E7's gradient boosting and E8's network both ranked cell lines better for drugs they had NEVER
seen (held-out drugs, rho 0.39-0.41) than for cell lines they had never seen (held-out cells,
0.26-0.31). A model that has seen a cell line knows how sensitive it is in general. Geeleher et
al. (Genome Biol 2016) called this the general level of drug sensitivity.

1. GS oracle: each line's mean within-drug response rank over OTHER drugs, leaving out every
   drug with the same name and, in a stricter version, every drug in the same pathway.
   Scored like any model: potency Spearman on identified pairs vs the profile-likelihood IC50,
   and detection AUROC.
2. Predicted GS: ridge from the 205 features to the GS score, held-out cell lines. Used as a
   drug-agnostic predictor and compared with per-drug ridge on the same folds.
3. How similar are per-drug ridge predictions to each other? (mean correlation across drugs of
   the held-out predictions, and their correlation with predicted GS)

Run from data/work/.
"""
import warnings

import numpy as np
import pandas as pd
from scipy import stats as st
from sklearn.linear_model import Ridge
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold

warnings.filterwarnings("ignore")
X0 = pd.read_parquet("features.parquet"); P = pd.read_parquet("expr_pcs.parquet")
mutcols = [c for c in X0.columns if c.startswith("mut_")]
tis = [c for c in X0.columns if c.startswith(("tis_", "ct_"))]
top40 = X0[mutcols].sum().sort_values(ascending=False).head(40).index.tolist()
X = X0[tis + top40 + ["msi", "mutational_burden", "ploidy"]].join(P, how="inner")
X = ((X - X.mean()) / X.std().replace(0, 1)).fillna(0).astype(np.float32)

R = pd.read_parquet("GDSC2_rescored.parquet")
R = R[R.SANGER_MODEL_ID.isin(X.index)].copy()
R["lic"] = np.log10(R.gdsc_ic50_uM)
R["pot"] = 0.5 * (R.ic50_log10_lo + R.ic50_log10_hi)
R["ident"] = R.ic50_is_concentration
# within-drug percentile rank of LN_IC50 (0 = most sensitive)
R["rk"] = R.groupby("DRUG_ID").lic.rank(pct=True)
R["rk_emax"] = R.groupby("DRUG_ID").emax_obs.rank(pct=True, ascending=False)

lines = pd.Index(sorted(R.SANGER_MODEL_ID.unique()))
W = R.pivot_table(index="SANGER_MODEL_ID", columns="DRUG_ID", values="rk").reindex(lines)
We = R.pivot_table(index="SANGER_MODEL_ID", columns="DRUG_ID", values="rk_emax").reindex(lines)
dinfo = R.drop_duplicates("DRUG_ID").set_index("DRUG_ID")[["DRUG_NAME", "PATHWAY_NAME"]]


def gs_excluding(Wm, exclude_cols):
    m = Wm.drop(columns=[c for c in exclude_cols if c in Wm.columns])
    return m.mean(axis=1)


drugs = [d for d, s in R.groupby("DRUG_ID") if len(s) >= 250 and s.ident.sum() >= 60]
print(f"drugs {len(drugs)}, lines {len(lines)}")

folds = list(GroupKFold(5).split(lines, groups=lines))
rows = []
for d in drugs:
    s = R[R.DRUG_ID == d]
    name, path = dinfo.loc[d]
    same_name = dinfo.index[dinfo.DRUG_NAME == name]
    same_path = dinfo.index[dinfo.PATHWAY_NAME == path]
    gs_name = gs_excluding(W, same_name)                  # leave the drug (and duplicates) out
    gs_path = gs_excluding(W, same_path.union(same_name))  # also leave its pathway out
    gs_emax = gs_excluding(We, same_path.union(same_name))  # bounded response, pathway left out
    # predicted GS for held-out lines (ridge from features; the GS target itself excludes this
    # drug's pathway, so no information about this drug's response enters)
    gpred = pd.Series(np.nan, index=lines)
    rpred = pd.Series(np.nan, index=lines)
    yl = s.set_index("SANGER_MODEL_ID").lic
    for tr, te in folds:
        ltr, lte = lines[tr], lines[te]
        xt = X.loc[ltr].to_numpy(); xe = X.loc[lte].to_numpy()
        gtr = gs_path.loc[ltr]
        ok = gtr.notna().to_numpy()
        gpred.loc[lte] = Ridge(alpha=200.0).fit(xt[ok], gtr[ok]).predict(xe)
        ytr = yl.reindex(ltr); ok2 = ytr.notna().to_numpy()
        if ok2.sum() > 50:
            rpred.loc[lte] = Ridge(alpha=200.0).fit(xt[ok2], ytr[ok2]).predict(xe)
    idn = s.ident.to_numpy()
    li = s.SANGER_MODEL_ID
    row = {"drug": name, "pathway": path, "n": len(s), "n_ident": int(idn.sum())}
    for lab, score in (("GS_drug_out", gs_name), ("GS_pathway_out", gs_path),
                       ("GS_emax_pathway_out", gs_emax), ("GS_predicted", gpred),
                       ("RIDGE_per_drug", rpred)):
        v = score.reindex(li).to_numpy()
        ok = np.isfinite(v)
        row[f"pot_{lab}"] = st.spearmanr(v[idn & ok], s.pot.to_numpy()[idn & ok]).statistic
        row[f"det_{lab}"] = roc_auc_score(idn[ok], -v[ok])
    rv = rpred.reindex(li).to_numpy(); gv = gpred.reindex(li).to_numpy()
    ok = np.isfinite(rv) & np.isfinite(gv)
    row["corr_ridge_vs_GSpred"] = st.spearmanr(rv[ok], gv[ok]).statistic
    rows.append(row)

D = pd.DataFrame(rows)
print(f"\n{'predictor':<22}{'potency rho':>13}{'detection':>11}   (median over {len(D)} drugs)")
for lab in ("GS_drug_out", "GS_pathway_out", "GS_emax_pathway_out", "GS_predicted", "RIDGE_per_drug"):
    print(f"{lab:<22}{D[f'pot_{lab}'].median():>13.3f}{D[f'det_{lab}'].median():>11.3f}")
dd = D.pot_RIDGE_per_drug - D.pot_GS_predicted
print(f"\nper-drug ridge minus predicted GS (same folds): median {dd.median():+.3f}, "
      f"Wilcoxon p = {st.wilcoxon(dd.dropna()).pvalue:.2g}; ridge better in {100*(dd>0).mean():.0f}% of drugs")
print(f"Spearman between a drug's ridge predictions and predicted GS: median "
      f"{D.corr_ridge_vs_GSpred.median():.3f} (IQR {D.corr_ridge_vs_GSpred.quantile(.25):.3f}"
      f"-{D.corr_ridge_vs_GSpred.quantile(.75):.3f})")
print("\ndrugs where per-drug ridge beats predicted GS the most (drug-specific signal):")
D["gain"] = dd
print(D.sort_values("gain", ascending=False).head(15)[["drug", "pathway", "pot_RIDGE_per_drug",
      "pot_GS_predicted", "gain"]].to_string(index=False, float_format=lambda v: f"{v:.3f}"))
print("\nby pathway (median gain of per-drug ridge over predicted GS):")
print(D.groupby("pathway").agg(n=("gain", "size"), gain=("gain", "median"),
      ridge=("pot_RIDGE_per_drug", "median"), gs=("pot_GS_predicted", "median"))
      .sort_values("gain").to_string(float_format=lambda v: f"{v:.3f}"))
D.to_csv("e11_general_sensitivity.csv", index=False)
