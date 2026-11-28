"""Fix the direction estimator before judging capping.

cap_recovery_rank.py judged effect direction by a MEDIAN difference. Under capping, >50% of both
groups can sit exactly at the cap, so both medians equal MAX_CONC, the difference is 0, and the
direction is recorded as 'wrong' when it is really UNDEFINED. That would overstate capping's
failure.

Use the rank-based effect size that pairs with Mann-Whitney:
    A = P(mutant more sensitive than wild-type) + 0.5 * P(tie)  =  U / (n1*n2)
well defined under arbitrary ties. A > 0.5 means mutants are more sensitive.
Also report the fraction of each comparison sitting exactly at the cap, so the degeneracy is
visible rather than inferred.
"""
import warnings

import numpy as np
import pandas as pd
from scipy import stats as st

warnings.filterwarnings("ignore")

R = pd.read_parquet("GDSC2_rescored.parquet")
drv = pd.read_parquet("drivers.parquet")
R["extrap"] = np.log10(R.gdsc_ic50_uM)
R["cap"] = np.log10(np.minimum(R.gdsc_ic50_uM, R.max_conc_uM))
R["emaxobs"] = R.emax_obs

cnt = drv.gene_symbol.value_counts()
genes = cnt[cnt >= 15].index.tolist()
mut = pd.crosstab(drv.model_id, drv.gene_symbol).clip(upper=1).reindex(columns=genes, fill_value=0)
ARMS = [("EXTRAP", "extrap", -1), ("CAP", "cap", -1), ("EMAXOBS", "emaxobs", +1)]
CANON = [("BRAF", ["Dabrafenib", "PLX-4720", "Trametinib", "Selumetinib", "PD0325901"], +1),
         ("EGFR", ["Afatinib", "Osimertinib", "Gefitinib", "Erlotinib"], +1),
         ("PIK3CA", ["Pictilisib", "Taselisib", "Alpelisib", "Buparlisib", "GNE-317"], +1),
         ("TP53", ["Nutlin-3a (-)"], -1)]


def rank_effect(a, b, sign):
    """A = U/(n1*n2) for 'a more sensitive than b', tie-aware. >0.5 = a more sensitive."""
    if sign < 0:                      # lower value = more sensitive
        u = st.mannwhitneyu(a, b, alternative="two-sided").statistic
        A = 1.0 - u / (len(a) * len(b))
    else:                             # higher value = more sensitive
        u = st.mannwhitneyu(a, b, alternative="two-sided").statistic
        A = u / (len(a) * len(b))
    return A


print("=" * 100)
print("CANONICAL RECOVERY, Mann-Whitney p with a TIE-AWARE rank effect size (A > 0.5 = sensitive)")
print("=" * 100)
print(f"  {'gene/drug':<26}" + "".join(f"{a[0]+' p':>13}{'A':>7}" for a in ARMS) + "   %at cap")
score = {a[0]: [] for a in ARMS}
ndir = {a[0]: 0 for a in ARMS}
for gene, dl, want in CANON:
    for dn in dl:
        s = R[R.DRUG_NAME == dn]
        if len(s) < 100:
            continue
        m = mut.reindex(s.SANGER_MODEL_ID).fillna(0)
        v = m[gene].to_numpy()
        if v.sum() < 8 or v.sum() > len(s) - 8:
            continue
        line = f"  {gene+'/'+dn[:16]:<26}"
        atcap = np.mean(np.isclose(s["cap"], np.log10(s["max_conc_uM"])))
        for lab, col, sign in ARMS:
            y = s[col].to_numpy(float)
            ok = np.isfinite(y)
            a, b = y[(v == 1) & ok], y[(v == 0) & ok]
            p = st.mannwhitneyu(a, b, alternative="two-sided").pvalue
            A = rank_effect(a, b, sign)
            good = (A > 0.5) == (want > 0)
            ndir[lab] += good
            score[lab].append(-np.log10(max(p, 1e-300)) * (1 if good else -1))
            line += f"{p:>13.1e}{A:>6.2f}{'*' if good else ' '}"
        line += f"{100*atcap:>9.0f}%"
        print(line)
n = len(score["EXTRAP"])
print("-" * 100)
print(f"  {'mean signed -log10(p)':<26}" + "".join(f"{np.mean(score[a[0]]):>20.2f}" for a in ARMS))
print(f"  {'correct direction':<26}" + "".join(f"{ndir[a[0]]:>17}/{n}" for a in ARMS))

e, c, em = (np.mean(score[k]) for k in ("EXTRAP", "CAP", "EMAXOBS"))
print("\n" + "=" * 100)
print(f"  EXTRAP {e:.2f}   CAP {c:.2f} ({c/e:.2f}x)   EMAXOBS {em:.2f} ({em/e:.2f}x)")
print(f"  correct direction: EXTRAP {ndir['EXTRAP']}/{n}, CAP {ndir['CAP']}/{n}, "
      f"EMAXOBS {ndir['EMAXOBS']}/{n}")
if c < 0.8 * e:
    print("\n  => Even with a tie-aware effect size and a calibrated test, capping recovers known")
    print("     biology worse. The loss is informational, not statistical.")
else:
    print("\n  => With a proper tie-aware effect size capping is competitive; its earlier deficit")
    print("     was an artefact of the median-based direction estimator.")
