"""Two separable questions about capping, now that a rank test is known to fix the FPR:

  (A) STATISTICAL  - does capping inflate false positives?  ANSWERED: yes with a t-test
                     (1.80x), no with Mann-Whitney (1.02x).
  (B) INFORMATIONAL - does capping recover TRUE associations worse?  If capping still loses
                     under Mann-Whitney, the loss is information, not statistics, and no choice
                     of test repairs it.

Redo canonical-association recovery with Mann-Whitney, so the two conventions are compared on
a footing where both are calibrated.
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

# sign: for extrap/cap a LOWER value = more sensitive; for emaxobs HIGHER = more sensitive
ARMS = [("EXTRAP", "extrap", -1), ("CAP", "cap", -1), ("EMAXOBS", "emaxobs", +1)]
CANON = [("BRAF", ["Dabrafenib", "PLX-4720", "Trametinib", "Selumetinib", "PD0325901"], +1),
         ("EGFR", ["Afatinib", "Osimertinib", "Gefitinib", "Erlotinib"], +1),
         ("PIK3CA", ["Pictilisib", "Taselisib", "Alpelisib", "Buparlisib", "GNE-317"], +1),
         ("TP53", ["Nutlin-3a (-)"], -1)]

print("=" * 86)
print("CANONICAL RECOVERY under MANN-WHITNEY (both conventions calibrated at 5%)")
print("=" * 86)
print(f"  {'gene/drug':<28}" + "".join(f"{a[0]:>18}" for a in ARMS))
score = {a[0]: [] for a in ARMS}
for gene, dl, want in CANON:
    for dn in dl:
        s = R[R.DRUG_NAME == dn]
        if len(s) < 100:
            continue
        m = mut.reindex(s.SANGER_MODEL_ID).fillna(0)
        v = m[gene].to_numpy()
        if v.sum() < 8 or v.sum() > len(s) - 8:
            continue
        line = f"  {gene+'/'+dn[:18]:<28}"
        for lab, col, sign in ARMS:
            y = s[col].to_numpy(float)
            ok = np.isfinite(y)
            a, b = (v == 1) & ok, (v == 0) & ok
            p = st.mannwhitneyu(y[a], y[b], alternative="two-sided").pvalue
            eff = sign * (np.median(y[a]) - np.median(y[b]))
            good = (eff > 0) == (want > 0)
            line += f"{p:>16.1e}{'*' if good else ' ':>2}"
            score[lab].append(-np.log10(max(p, 1e-300)) * (1 if good else -1))
        print(line)
print("-" * 86)
print(f"  {'mean signed -log10(p)':<28}" + "".join(f"{np.mean(score[a[0]]):>18.2f}" for a in ARMS))
print(f"  {'hits p<0.01, right direction':<28}"
      + "".join(f"{sum(1 for x in score[a[0]] if x>2):>18d}" for a in ARMS))

e, c = np.mean(score["EXTRAP"]), np.mean(score["CAP"])
print("\n" + "=" * 86)
print("VERDICT on question (B)")
print("=" * 86)
print(f"  EXTRAP {e:.2f}  vs  CAP {c:.2f}   ratio {c/e:.2f}")
if c < 0.8 * e:
    print("  => Capping still recovers known biology WORSE under a calibrated test.")
    print("     The loss is INFORMATIONAL - collapsing the censored set destroys its ordering -")
    print("     and no choice of statistic repairs it.")
else:
    print("  => Under a calibrated test the two conventions recover known biology comparably;")
    print("     capping's earlier deficit was largely a test-choice artefact.")

# how much ordering is destroyed?
print("\n  How much ordering does capping destroy, directly?")
rows = []
for d, s in R.groupby("DRUG_NAME"):
    cen = ~s.ic50_is_concentration
    if cen.sum() >= 30:
        rows.append((d, cen.sum(), s.loc[cen, "extrap"].std()))
T = pd.DataFrame(rows, columns=["drug", "n_cens", "sd_within_censored"])
print(f"    among CENSORED curves only, median SD of extrapolated log10 IC50 = "
      f"{T.sd_within_censored.median():.3f} log10 "
      f"({10**T.sd_within_censored.median():.1f}-fold spread)")
print(f"    capping sets every one of them to a single value, i.e. SD = 0.")
print(f"    docs/07 showed that ordering is real: it replicates across screens at r = 0.605.")
