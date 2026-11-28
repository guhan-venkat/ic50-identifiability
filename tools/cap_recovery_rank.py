"""Recovery of canonical associations under Mann-Whitney, for capped and extrapolated IC50s.

Two questions about capping, given that a rank test fixes the false-positive rate:

  (A) statistical: does capping inflate false positives? Yes with a t-test (1.80x), no with
      Mann-Whitney (1.02x).
  (B) informational: does capping recover true associations worse? If it still does under
      Mann-Whitney, the loss is one of information and no choice of test repairs it.

This addresses (B) by repeating the canonical-association recovery with Mann-Whitney, under
which both conventions are calibrated.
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

# sign: for extrap/cap a lower value = more sensitive; for emaxobs a higher one
ARMS = [("EXTRAP", "extrap", -1), ("CAP", "cap", -1), ("EMAXOBS", "emaxobs", +1)]
CANON = [("BRAF", ["Dabrafenib", "PLX-4720", "Trametinib", "Selumetinib", "PD0325901"], +1),
         ("EGFR", ["Afatinib", "Osimertinib", "Gefitinib", "Erlotinib"], +1),
         ("PIK3CA", ["Pictilisib", "Taselisib", "Alpelisib", "Buparlisib", "GNE-317"], +1),
         ("TP53", ["Nutlin-3a (-)"], -1)]

print("canonical recovery under Mann-Whitney (both conventions calibrated at 5%)")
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
print(f"\nquestion (B), mean signed -log10(p): EXTRAP {e:.2f}  vs  CAP {c:.2f}   ratio {c/e:.2f}")
if c < 0.8 * e:
    print("  CAP is below 0.8 of EXTRAP under a calibrated test")
else:
    print("  CAP is within 0.8 of EXTRAP under a calibrated test")

# spread of the extrapolated values among censored curves. Capping sets it to zero; docs/07
# found that this ordering replicates across screens at r = 0.605
print("\n  ordering removed by capping:")
rows = []
for d, s in R.groupby("DRUG_NAME"):
    cen = ~s.ic50_is_concentration
    if cen.sum() >= 30:
        rows.append((d, cen.sum(), s.loc[cen, "extrap"].std()))
T = pd.DataFrame(rows, columns=["drug", "n_cens", "sd_within_censored"])
print(f"    among censored curves only, median SD of extrapolated log10 IC50 = "
      f"{T.sd_within_censored.median():.3f} log10 "
      f"({10**T.sd_within_censored.median():.1f}-fold spread)")
