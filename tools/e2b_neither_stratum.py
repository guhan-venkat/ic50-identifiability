"""E2b: when neither screen identifies the IC50, is the extrapolated value's failure to replicate
specific to extrapolation, or is there simply no reproducible signal among resistant lines?

Range restriction would depress ANY measure in that stratum. So for every lab pair, within the
'neither identified' and 'both identified' strata, compare the within-drug cross-lab Spearman of the
extrapolated log IC50 with that of bounded measures computed from the same curves (observed Emax,
in-window AUC, PharmacoGx AAC, viability at 1 and 10 uM).
Also E9 pooled: rescue by a higher top concentration, net of the similar-dose baseline.
Run from data/work/ after e2_crosslab.py (needs e1_pairs.parquet, e9_higher_dose.csv).
"""
import itertools

import numpy as np
import pandas as pd
from scipy import stats as st

P = pd.read_parquet("e1_pairs.parquet")
SCREENS = ["GDSC2", "GDSC1", "CTRPv2", "CCLE", "gCSI", "FIMM", "PRISM"]
MEAS = ["lic", "emax", "auc_window", "aac", "viab_1uM", "viab_10uM"]
SIGN = {"lic": -1, "emax": 1, "auc_window": -1, "aac": 1, "viab_1uM": -1, "viab_10uM": -1}


def wd(df, m):
    rs = []
    for _, s in df.groupby("compound_id"):
        s = s[[f"{m}_a", f"{m}_b"]].dropna()
        if len(s) >= 20 and s.iloc[:, 0].nunique() > 2 and s.iloc[:, 1].nunique() > 2:
            rs.append(st.spearmanr(s.iloc[:, 0], s.iloc[:, 1]).statistic)
    return np.nanmedian(rs) if rs else np.nan


rows = []
for A, B in itertools.combinations(SCREENS, 2):
    J = P[P.dataset == A].merge(P[P.dataset == B], on=["cell_uid", "compound_id"], suffixes=("_a", "_b"))
    if len(J) < 500:
        continue
    for name, s in (("neither", J[~J.ident_a & ~J.ident_b]), ("both", J[J.ident_a & J.ident_b])):
        r = {"A": A, "B": B, "stratum": name, "n": len(s)}
        for m in MEAS:
            r[m] = wd(s, m)
        # spread of the bounded response in this stratum (range restriction diagnostic)
        r["emax_iqr_a"] = s.emax_a.quantile(.75) - s.emax_a.quantile(.25)
        rows.append(r)
D = pd.DataFrame(rows)
pd.set_option("display.width", 200)
print(D.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
print("\nmedian over lab pairs:")
print(D.groupby("stratum")[MEAS + ["emax_iqr_a"]].median().to_string(float_format=lambda v: f"{v:.3f}"))
D.to_csv("e2b_neither.csv", index=False)

E = pd.read_csv("e9_higher_dose.csv").dropna()
E = E[(E.n_higher >= 100) & (E.n_similar >= 100)]
E["net"] = E.ident_when_other_higher - E.ident_when_other_similar
print(f"\nE9, lab pairs with >= 100 pairs in both arms ({len(E)}):")
print(E[["unidentified_in", "other", "n_higher", "ident_when_other_higher", "ident_when_other_similar",
         "net", "median_top_ratio"]].to_string(index=False, float_format=lambda v: f"{v:.3f}"))
w = lambda c, n: (E[c] * E[n]).sum() / E[n].sum()
print(f"pooled: identified with a higher top dose {100*w('ident_when_other_higher','n_higher'):.1f}% vs "
      f"similar dose {100*w('ident_when_other_similar','n_similar'):.1f}%; median net rescue "
      f"{100*E.net.median():.1f} points; median top-dose ratio {E.median_top_ratio.median():.1f}x")
noP = E[(E.unidentified_in != "PRISM") & (E.other != "PRISM")]
print(f"excluding PRISM (different assay: pooled barcodes, 5 days): higher {100*(noP.ident_when_other_higher*noP.n_higher).sum()/noP.n_higher.sum():.1f}% "
      f"vs similar {100*(noP.ident_when_other_similar*noP.n_similar).sum()/noP.n_similar.sum():.1f}%, median net {100*noP.net.median():.1f} points")
