"""Does the correction change the BIOMARKER associations GDSC is actually used for?

Model metrics are one thing; the field's real use of GDSC is pharmacogenomic discovery -
"cell lines with mutation G are more sensitive to drug D". Recompute those associations two ways
and ask which better recovers associations known to be true.

  UNCORRECTED : t-test on GDSC's LN_IC50, mutant vs wild-type          (what the field does)
  CORRECTED   : Fisher test on the binary RESPONDER label + a weighted
                test on potency among identified pairs, combined

Ground truth, two independent sources:
  (a) AUTOMATIC  - a drug whose PUTATIVE_TARGET is gene G should be more active in G-mutant
                   lines. No hand curation; the rank of these self-target hits among all
                   drug x gene tests is the metric.
  (b) CURATED    - a small canonical set, including NUTLIN-3a/TP53 where the direction is
                   INVERTED (wild-type TP53 is the sensitive genotype). A method that recovers
                   the inverted case is not just matching gene names.
"""
import warnings

import numpy as np
import pandas as pd
from scipy import stats as st

warnings.filterwarnings("ignore")

cls = pd.read_parquet("classified.parquet")
drv = pd.read_parquet("drivers.parquet")
cls["ident"] = (cls["state"] == "POINT").astype(int)
cls["true_lic50"] = 0.5 * (cls["ic50_ci_lo"] + cls["ic50_ci_hi"])
cls["gdsc_lic50"] = cls["LN_IC50"] / np.log(10)

cnt = drv.gene_symbol.value_counts()
genes = cnt[cnt >= 15].index.tolist()
mut = pd.crosstab(drv.model_id, drv.gene_symbol).clip(upper=1)
mut = mut.reindex(columns=genes, fill_value=0)
print(f"genes tested: {len(genes)}   cell lines with calls: {len(mut):,}")

drugs = [d for d, s in cls.groupby("DRUG_NAME") if len(s) >= 300 and 30 <= s.ident.sum()]
print(f"drugs tested: {len(drugs)}")

rows = []
for d in drugs:
    s = cls[cls.DRUG_NAME == d]
    m = mut.reindex(s.SANGER_MODEL_ID).fillna(0)
    y = s["gdsc_lic50"].to_numpy()
    resp = s["ident"].to_numpy()
    pot = s["true_lic50"].to_numpy()
    for g in genes:
        v = m[g].to_numpy()
        n1 = int(v.sum())
        if n1 < 8 or n1 > len(s) - 8:
            continue
        # UNCORRECTED: t-test on LN_IC50 (lower = more sensitive)
        t_un = st.ttest_ind(y[v == 1], y[v == 0], equal_var=False)
        # CORRECTED part 1: responder rate
        a, b = int(resp[v == 1].sum()), int((1 - resp[v == 1]).sum())
        c, e = int(resp[v == 0].sum()), int((1 - resp[v == 0]).sum())
        orr, p_f = st.fisher_exact([[a, b], [c, e]])
        # CORRECTED part 2: potency among identified only
        i1 = (v == 1) & (resp == 1); i0 = (v == 0) & (resp == 1)
        if i1.sum() >= 5 and i0.sum() >= 5:
            t_pot = st.ttest_ind(pot[i1], pot[i0], equal_var=False)
            p_pot, d_pot = t_pot.pvalue, np.nanmean(pot[i1]) - np.nanmean(pot[i0])
        else:
            p_pot, d_pot = 1.0, 0.0
        # combine the two corrected signals (Fisher's method)
        chi = -2 * (np.log(max(p_f, 1e-300)) + np.log(max(p_pot, 1e-300)))
        p_corr = st.chi2.sf(chi, 4)
        rows.append(dict(drug=d, gene=g, n_mut=n1,
                         p_uncorr=t_un.pvalue,
                         d_uncorr=np.nanmean(y[v == 1]) - np.nanmean(y[v == 0]),
                         p_corr=p_corr, or_resp=orr, p_resp=p_f,
                         p_pot=p_pot, d_pot=d_pot))

R = pd.DataFrame(rows)
print(f"drug x gene tests: {len(R):,}\n")
for c in ["p_uncorr", "p_corr"]:
    R[f"q_{c[2:]}"] = np.minimum.accumulate(
        (np.sort(R[c]) * len(R) / np.arange(1, len(R) + 1))[::-1])[::-1][
        np.argsort(np.argsort(R[c]))]

# ---------- (a) automatic self-target ground truth ----------
tg = cls[["DRUG_NAME", "PUTATIVE_TARGET"]].drop_duplicates()
tg["PUTATIVE_TARGET"] = tg["PUTATIVE_TARGET"].fillna("")
pairs = set()
for _, r_ in tg.iterrows():
    for t in str(r_["PUTATIVE_TARGET"]).replace(";", ",").split(","):
        t = t.strip()
        if t:
            pairs.add((r_["DRUG_NAME"], t))
R["self_target"] = [(d, g) in pairs for d, g in zip(R.drug, R.gene)]
print(f"self-target drug x gene tests available: {int(R.self_target.sum())}")

print("\n" + "=" * 74)
print("(a) Do self-target associations rank higher, uncorrected vs corrected?")
print("=" * 74)
for lab, col in [("UNCORRECTED", "p_uncorr"), ("CORRECTED", "p_corr")]:
    rk = R[col].rank(pct=True)
    st_rank = rk[R.self_target].median()
    auc = st.mannwhitneyu(rk[R.self_target], rk[~R.self_target], alternative="less")
    print(f"  {lab:<12} median percentile rank of self-target hits: {st_rank:.4f}"
          f"   (lower is better)   Mann-Whitney p={auc.pvalue:.3g}")
top = 200
for lab, col in [("UNCORRECTED", "p_uncorr"), ("CORRECTED", "p_corr")]:
    sel = R.nsmallest(top, col)
    print(f"  {lab:<12} self-target hits in top {top}: {int(sel.self_target.sum())}")

# ---------- (b) curated canonical set ----------
CANON = [
    ("BRAF", ["Dabrafenib", "PLX-4720", "SB590885", "Vemurafenib", "AZ628", "Trametinib",
              "Selumetinib", "PD0325901", "Refametinib"], "sensitive"),
    ("EGFR", ["Erlotinib", "Gefitinib", "Afatinib", "Osimertinib", "Lapatinib", "Sapitinib"], "sensitive"),
    ("PIK3CA", ["Pictilisib", "Taselisib", "Alpelisib", "GNE-317", "Buparlisib"], "sensitive"),
    ("TP53", ["Nutlin-3a (-)", "Nutlin-3a", "MDM2 inhibitor", "RG7112", "Idasanutlin"], "resistant"),
]
print("\n" + "=" * 74)
print("(b) Curated canonical associations (TP53/Nutlin direction is INVERTED)")
print("=" * 74)
print(f"  {'gene/drug':<34}{'uncorr p':>12}{'uncorr dir':>12}{'corr p':>12}{'resp OR':>10}")
for gene, dl, direction in CANON:
    for dn in dl:
        sub = R[(R.gene == gene) & (R.drug == dn)]
        if len(sub) == 0:
            continue
        r_ = sub.iloc[0]
        dirn = "sens" if r_.d_uncorr < 0 else "resist"
        ok = "OK" if ((direction == "sensitive") == (r_.d_uncorr < 0)) else "WRONG"
        print(f"  {gene+'/'+dn[:24]:<34}{r_.p_uncorr:>12.2e}{dirn+' '+ok:>12}"
              f"{r_.p_corr:>12.2e}{r_.or_resp:>10.2f}")

R.to_csv("biomarker_assoc.csv", index=False)
print(f"\n  significant at q<0.05  uncorrected {int((R.q_uncorr<0.05).sum()):,}"
      f"   corrected {int((R.q_corr<0.05).sum()):,}")
print("wrote biomarker_assoc.csv")
