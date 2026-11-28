"""E13b: how much of the extrapolated IC50's extra association power is imported general
sensitivity?

docs/11: the extrapolated IC50 finds 713 drug x gene associations (q < 0.05, Mann-Whitney) against
450 for observed Emax. E13 showed that for unidentified curves the published IC50 is pulled toward
the cell line's behaviour on other drugs. A mutation that makes lines generally more or less
sensitive (TP53, for example) would then produce associations with many drugs through the fitting
model rather than through the drug.

For every drug (>= 250 curves) x driver gene (>= 15 mutant lines overall, >= 8 among the screened
lines), test mutant vs wild type on:
  raw         the within-drug rank of the response
  GS-adjusted the rank residualised on the line's general sensitivity (Geeleher et al. 2016),
              GS computed from OTHER drugs' bounded responses (Emax ranks, pathway excluded) so the
              covariate itself contains no extrapolation
for the published IC50 and for observed Emax. Report hits, retention after adjustment, the split by
drug censoring, and the canonical pairs.
Run from data/work/.
"""
import numpy as np
import pandas as pd
from scipy import stats as st

R = pd.read_parquet("GDSC2_rescored.parquet")
drv = pd.read_parquet("drivers.parquet")
cnt = drv.gene_symbol.value_counts()
genes = cnt[cnt >= 15].index.tolist()
mut = pd.crosstab(drv.model_id, drv.gene_symbol).clip(upper=1).reindex(columns=genes, fill_value=0)
R = R[R.SANGER_MODEL_ID.isin(mut.index)].copy()
R["sens_ic50"] = -np.log10(R.gdsc_ic50_uM)                     # higher = more sensitive
R["sens_emax"] = R.emax_obs
R["rk_emax"] = R.groupby("DRUG_ID").emax_obs.rank(pct=True)
W = R.pivot_table(index="SANGER_MODEL_ID", columns="DRUG_ID", values="rk_emax")
dinfo = R.drop_duplicates("DRUG_ID").set_index("DRUG_ID")[["DRUG_NAME", "PATHWAY_NAME"]]

rows = []
for d, s in R.groupby("DRUG_ID"):
    if len(s) < 250:
        continue
    name, path = dinfo.loc[d]
    excl = dinfo.index[(dinfo.DRUG_NAME == name) | (dinfo.PATHWAY_NAME == path)]
    gs = W.drop(columns=[c for c in excl if c in W.columns]).mean(axis=1).reindex(s.SANGER_MODEL_ID).to_numpy()
    ok = np.isfinite(gs)
    s = s[ok]; gs = gs[ok]
    M = mut.reindex(s.SANGER_MODEL_ID).fillna(0).to_numpy()
    nm = M.sum(0)
    rg = st.rankdata(gs)
    enc = {}
    for lab in ("ic50", "emax"):
        y = st.rankdata(s[f"sens_{lab}"].to_numpy())
        b = np.polyfit(rg, y, 1)
        enc[lab] = (y, y - np.polyval(b, rg))
    cens = 1 - s.ic50_is_concentration.mean()
    for j in np.nonzero((nm >= 8) & (nm <= len(s) - 8))[0]:
        v = M[:, j].astype(bool)
        r = {"drug": name, "drug_id": d, "gene": genes[j], "n_mut": int(nm[j]), "censored": cens}
        for lab, (raw, adj) in enc.items():
            for kind, y in (("raw", raw), ("adj", adj)):
                u = st.mannwhitneyu(y[v], y[~v])
                r[f"p_{lab}_{kind}"] = u.pvalue
                r[f"A_{lab}_{kind}"] = u.statistic / (v.sum() * (~v).sum())   # > 0.5: mutant more sensitive
        rows.append(r)
T = pd.DataFrame(rows)
for c in [c for c in T.columns if c.startswith("p_")]:
    T["q" + c[1:]] = st.false_discovery_control(T[c].to_numpy())
print(f"tests: {len(T):,}  drugs {T.drug_id.nunique()}  genes {T.gene.nunique()}")
print(f"\n{'encoding':<10}{'raw hits':>10}{'GS-adjusted':>13}{'retained':>10}{'new after adj':>15}")
for lab in ("ic50", "emax"):
    a, b = T[f"q_{lab}_raw"] < 0.05, T[f"q_{lab}_adj"] < 0.05
    print(f"{lab:<10}{a.sum():>10}{b.sum():>13}{100*(a & b).sum()/max(a.sum(),1):>9.0f}%{(b & ~a).sum():>15}")
print("\nhits by drug censoring (raw -> GS-adjusted):")
T["cbin"] = pd.cut(T.censored, [0, 0.5, 0.75, 0.9, 1.0])
for cb, s in T.groupby("cbin", observed=True):
    line = f"  censored {str(cb):<12} drugs {s.drug_id.nunique():>3}:"
    for lab in ("ic50", "emax"):
        line += f"  {lab} {(s[f'q_{lab}_raw']<0.05).sum():>4} -> {(s[f'q_{lab}_adj']<0.05).sum():>4}"
    print(line)
print("\ngenes contributing most IC50 hits that vanish after adjustment:")
lost = T[(T.q_ic50_raw < 0.05) & (T.q_ic50_adj >= 0.05)]
print(lost.gene.value_counts().head(8).to_string())
print(f"  share of lost hits where mutants look MORE sensitive: {100*(lost.A_ic50_raw>0.5).mean():.0f}%")
CANON = [("BRAF", "Dabrafenib"), ("BRAF", "Trametinib"), ("BRAF", "PLX-4720"), ("EGFR", "Afatinib"),
         ("EGFR", "Gefitinib"), ("PIK3CA", "Alpelisib"), ("PIK3CA", "Pictilisib"), ("TP53", "Nutlin-3a (-)"),
         ("ERBB2", "Lapatinib"), ("KRAS", "Trametinib")]
print("\ncanonical pairs (q, raw -> adjusted):")
for g, dn in CANON:
    r = T[(T.gene == g) & (T.drug == dn)].sort_values("p_ic50_raw").head(1)
    for _, x in r.iterrows():
        print(f"  {g:<7}{dn:<15} IC50 {x.q_ic50_raw:.1e} -> {x.q_ic50_adj:.1e}   Emax {x.q_emax_raw:.1e} -> {x.q_emax_adj:.1e}")
T.to_csv("e13b_biomarkers_gs.csv", index=False)
