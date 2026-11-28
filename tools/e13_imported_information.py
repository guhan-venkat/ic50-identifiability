"""E13: whether the ordinal information in GDSC's extrapolated IC50 is imported from other drugs.

GDSC fits IC50s with a multilevel model (Vis et al. 2016) that fixes the asymptotes at 1 and 0 and
gives each cell line a position effect shared across all drugs. For a curve that never reaches 50%,
the data say little about position, so the published IC50 should be pulled toward the cell line's
behaviour on other drugs. If so, the extrapolated value's "ordinal information" (docs/05) is partly
the cell line's general sensitivity (E11), borrowed from other experiments.

Tests, within drug, on unidentified curves (and on identified curves for contrast):
 1. Spearman of each response encoding with GS, the line's mean within-drug rank over other drugs
    (drug name and pathway excluded). Encodings: GDSC's published IC50 (pooled, extrapolated), an
    unpooled per-curve extrapolation (2-parameter logistic, bottom fixed at 0, fitted to this curve
    alone), observed Emax, 1 - AUC, viability at the top dose.
 2. Cross-screen replication (GDSC2 vs GDSC1, pairs unidentified in both): Spearman of the published
    IC50 before and after partialling out GS, against AUC.
Run from data/work/.
"""
import numpy as np
import pandas as pd
from scipy import stats as st

R = pd.read_parquet("GDSC2_rescored.parquet")
R["neg_lic"] = -np.log10(R.gdsc_ic50_uM)
R["auc_resp"] = R.auc_response
R["neg_viabmax"] = -R.viab_at_max
R["rk"] = R.groupby("DRUG_ID").gdsc_ic50_uM.rank(pct=True)

# unpooled per-curve extrapolation from the replicate-averaged raw curves
cur = pd.read_parquet("curves.parquet").sort_values(["SANGER_MODEL_ID", "DRUG_ID", "CONC"])
g = cur.groupby(["SANGER_MODEL_ID", "DRUG_ID"], sort=True)
keys = g.size().index.to_frame(index=False)
n_per = g.size().to_numpy(); starts = np.concatenate([[0], np.cumsum(n_per)[:-1]])
take = np.minimum(n_per, 12); n = len(keys)
C = np.full((n, 12), np.nan); V = np.full((n, 12), np.nan)
ac, av = cur.CONC.to_numpy(), cur.viab.to_numpy()
for i, (s0, t) in enumerate(zip(starts, take)):
    C[i, :t], V[i, :t] = ac[s0:s0 + t], av[s0:s0 + t]
lc = np.log10(np.nan_to_num(C, nan=1.0)); w = np.isfinite(C).astype(float); Vf = np.nan_to_num(V)
lmin, lmax = np.nanmin(np.log10(C), 1), np.nanmax(np.log10(C), 1)
best = np.full(n, np.inf); lic = np.zeros(n)
for off in np.linspace(-3, 5, 97):
    for h in (0.5, 0.75, 1.0, 1.5, 2.0, 3.0):
        e = (lmin + lmax) / 2 + off * (lmax - lmin) / 2
        sse = (w * (Vf - 1 / (1 + 10 ** (h * (lc - e[:, None])))) ** 2).sum(1)
        imp = sse < best; best[imp] = sse[imp]; lic[imp] = e[imp]
keys["neg_lic_unpooled"] = -lic
R = R.merge(keys, on=["SANGER_MODEL_ID", "DRUG_ID"], how="left")

W = R.pivot_table(index="SANGER_MODEL_ID", columns="DRUG_ID", values="rk")
dinfo = R.drop_duplicates("DRUG_ID").set_index("DRUG_ID")[["DRUG_NAME", "PATHWAY_NAME"]]
ENC = {"GDSC IC50 (pooled, extrapolated)": "neg_lic", "unpooled extrapolated IC50": "neg_lic_unpooled",
       "observed Emax": "emax_obs", "1 - AUC": "auc_resp", "viability at top dose": "neg_viabmax"}
rows = []
R["GS"] = np.nan
for d, s in R.groupby("DRUG_ID"):
    name, path = dinfo.loc[d]
    excl = dinfo.index[(dinfo.DRUG_NAME == name) | (dinfo.PATHWAY_NAME == path)]
    gs = -W.drop(columns=[c for c in excl if c in W.columns]).mean(axis=1)   # higher = more sensitive
    R.loc[s.index, "GS"] = gs.reindex(s.SANGER_MODEL_ID).to_numpy()
    s = R.loc[s.index]
    for state, ss in (("unidentified", s[~s.ic50_is_concentration]), ("identified", s[s.ic50_is_concentration])):
        if len(ss) < 40:
            continue
        r = {"drug": name, "state": state, "n": len(ss)}
        for lab, col in ENC.items():
            ok = ss[[col, "GS"]].dropna()
            r[lab] = st.spearmanr(ok[col], ok.GS).statistic if len(ok) >= 30 else np.nan
        rows.append(r)
D = pd.DataFrame(rows)
print("Within-drug Spearman with the line's general sensitivity (other drugs, pathway excluded):")
print(D.groupby("state")[list(ENC)].median().T.to_string(float_format=lambda v: f"{v:.3f}"))
print(D.groupby("state").size().rename("drugs").to_string())
u = D[D.state == "unidentified"]
dd = (u["GDSC IC50 (pooled, extrapolated)"] - u["unpooled extrapolated IC50"]).dropna()
print(f"\nunidentified: pooled minus unpooled extrapolation, median {dd.median():+.3f}, "
      f"Wilcoxon p = {st.wilcoxon(dd).pvalue:.2g}, pooled higher in {100*(dd>0).mean():.0f}% of drugs")
dd2 = (u["GDSC IC50 (pooled, extrapolated)"] - u["observed Emax"]).dropna()
print(f"unidentified: pooled IC50 minus Emax, median {dd2.median():+.3f}, p = {st.wilcoxon(dd2).pvalue:.2g}")

# 2. cross-screen replication in the neither stratum, with and without GS
X = pd.read_parquet("replication.parquet")
X = X[(X.state != "POINT") & (~X.ident1)]
X = X.merge(R[["SANGER_MODEL_ID", "DRUG_NAME", "GS"]].drop_duplicates(["SANGER_MODEL_ID", "DRUG_NAME"]),
            on=["SANGER_MODEL_ID", "DRUG_NAME"], how="left")


def partial_rank(a, b, z):
    ra, rb, rz = (st.rankdata(v) for v in (a, b, z))
    res = lambda y: y - np.polyval(np.polyfit(rz, y, 1), rz)
    return st.pearsonr(res(ra), res(rb)).statistic


out = []
for dn, s in X.groupby("DRUG_NAME"):
    s = s.dropna(subset=["l1", "l2", "auc1", "gdsc_auc", "GS"])
    if len(s) < 30:
        continue
    out.append(dict(drug=dn,
                    ic50=st.spearmanr(s.l1, s.l2).statistic,
                    ic50_given_gs=partial_rank(s.l1.to_numpy(), s.l2.to_numpy(), s.GS.to_numpy()),
                    auc=st.spearmanr(s.auc1, s.gdsc_auc).statistic,
                    auc_given_gs=partial_rank(s.auc1.to_numpy(), s.gdsc_auc.to_numpy(), s.GS.to_numpy()),
                    gs_vs_gdsc1=st.spearmanr(-s.l1, s.GS).statistic))
O = pd.DataFrame(out)
print(f"\nGDSC2 vs GDSC1, pairs unidentified in both, {len(O)} drugs (median within-drug correlation):")
print(O.drop(columns="drug").median().to_string(float_format=lambda v: f"{v:.3f}"))
D.to_csv("e13_imported.csv", index=False); O.to_csv("e13_replication.csv", index=False)
