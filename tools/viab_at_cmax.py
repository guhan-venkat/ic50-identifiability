"""The measure the whole project has been pointing at: viability at the drug's own clinical Cmax.

A global 1 uM reference is arbitrary - these drugs span nanomolar (Bortezomib) to millimolar
(Temozolomide). The principled reference is each drug's OWN clinically achievable concentration:

    VIAB@Cmax = observed viability, interpolated, at the drug's clinical Cmax

It is semantically exact ("what fraction of cells survive at the concentration a patient achieves"),
bounded, needs no extrapolation, and is comparable across screens. It also answers the question
the field actually cares about, which an IC50 does not.

Its cost is honest and already quantified: it is undefined when the screen never reached Cmax -
16 of 40 approved drugs (docs/05 Section 3.1).
"""
import warnings

import numpy as np
import pandas as pd
from scipy import stats as st

warnings.filterwarnings("ignore")

CMAX = {
    "Gefitinib": 0.8, "Erlotinib": 4.0, "Osimertinib": 0.5, "Afatinib": 0.05,
    "Lapatinib": 4.0, "Dabrafenib": 2.5, "Trametinib": 0.03, "Selumetinib": 4.0,
    "Crizotinib": 0.8, "Olaparib": 15.0, "Talazoparib": 0.05, "Niraparib": 2.0,
    "Rucaparib": 5.0, "Palbociclib": 0.2, "Ribociclib": 2.0, "Venetoclax": 3.0,
    "Dasatinib": 0.2, "Nilotinib": 3.0, "Bosutinib": 0.3, "Axitinib": 0.07,
    "Sorafenib": 20.0, "Vorinostat": 1.5, "Bortezomib": 0.1, "Temozolomide": 60.0,
    "Docetaxel": 3.5, "Paclitaxel": 5.0, "Vinorelbine": 1.0, "Vinblastine": 0.5,
    "Epirubicin": 7.0, "Irinotecan": 4.0, "Oxaliplatin": 4.0, "5-Fluorouracil": 150.0,
    "Cyclophosphamide": 150.0, "Tamoxifen": 0.4, "Alpelisib": 5.0, "Ibrutinib": 0.3,
    "Temsirolimus": 1.0, "Rapamycin": 0.05, "Lenalidomide": 2.0, "Vismodegib": 25.0,
}

cur = pd.read_parquet("curves.parquet").sort_values(["SANGER_MODEL_ID", "DRUG_ID", "CONC"])
R = pd.read_parquet("GDSC2_rescored.parquet")
name = R[["DRUG_ID", "DRUG_NAME"]].drop_duplicates()
cur = cur.merge(name, on="DRUG_ID", how="left")
cur = cur[cur.DRUG_NAME.isin(CMAX)]
cur["cmax"] = cur.DRUG_NAME.map(CMAX)
print(f"curves for the {cur.DRUG_NAME.nunique()} drugs with clinical PK: "
      f"{cur.groupby(['SANGER_MODEL_ID','DRUG_ID'],observed=True).ngroups:,}")

rows = {}
for (m, d), s in cur.groupby(["SANGER_MODEL_ID", "DRUG_ID"], observed=True):
    x = np.log10(s["CONC"].to_numpy()); y = s["viab"].to_numpy()
    c = np.log10(s["cmax"].iloc[0])
    rows[(m, d)] = float(np.interp(c, x, y)) if x[0] <= c <= x[-1] else np.nan
V = pd.Series(rows, name="viab_at_cmax")
V.index = pd.MultiIndex.from_tuples(V.index, names=["SANGER_MODEL_ID", "DRUG_ID"])
M = R.merge(V.reset_index(), on=["SANGER_MODEL_ID", "DRUG_ID"], how="inner")
print(f"  defined (Cmax inside the tested range): {int(M.viab_at_cmax.notna().sum()):,}"
      f" = {100*M.viab_at_cmax.notna().mean():.1f}%")

print("\n" + "=" * 84)
print("WHAT IT SAYS: survival at clinically achievable exposure, per drug")
print("=" * 84)
g = (M.dropna(subset=["viab_at_cmax"]).groupby("DRUG_NAME")
       .agg(n=("viab_at_cmax", "size"), med=("viab_at_cmax", "median"),
            frac_killed=("viab_at_cmax", lambda s: (s < 0.5).mean()),
            usable_ic50=("ic50_is_concentration", "mean"))
       .sort_values("med"))
print(f"  {'drug':<20}{'n':>6}{'median viab@Cmax':>19}{'% lines <50% viab':>20}{'% usable IC50':>15}")
for k, r in g.iterrows():
    print(f"  {k[:19]:<20}{int(r.n):>6}{r.med:>19.3f}{100*r.frac_killed:>19.0f}%{100*r.usable_ic50:>14.1f}%")

print(f"\n  drugs where the screen never reached Cmax (measure undefined): "
      f"{len(CMAX) - len(g)} of {len(CMAX)}")

print("\n" + "=" * 84)
print("IS IT MORE INFORMATIVE THAN THE IC50? — canonical associations")
print("=" * 84)
drv = pd.read_parquet("drivers.parquet")
cnt = drv.gene_symbol.value_counts()
genes = cnt[cnt >= 15].index.tolist()
mut = pd.crosstab(drv.model_id, drv.gene_symbol).clip(upper=1).reindex(columns=genes, fill_value=0)
M["extrap"] = np.log10(M.gdsc_ic50_uM)
CANON = [("BRAF", ["Dabrafenib", "Trametinib", "Selumetinib"], +1),
         ("EGFR", ["Afatinib", "Osimertinib", "Gefitinib", "Erlotinib"], +1),
         ("PIK3CA", ["Alpelisib"], +1), ("TP53", [], -1)]
ARMS = [("EXTRAP", "extrap", -1), ("VIAB@Cmax", "viab_at_cmax", -1)]
print(f"  {'gene/drug':<26}" + "".join(f"{a[0]:>16}" for a in ARMS))
sc = {a[0]: [] for a in ARMS}
for gene, dl, want in CANON:
    for dn in dl:
        s = M[M.DRUG_NAME == dn]
        if len(s) < 100:
            continue
        mm = mut.reindex(s.SANGER_MODEL_ID).fillna(0)
        v = mm[gene].to_numpy()
        line = f"  {gene+'/'+dn[:16]:<26}"
        okrow = True
        for lab, col, sign in ARMS:
            y = s[col].to_numpy(float)
            ok = np.isfinite(y)
            a, b = y[(v == 1) & ok], y[(v == 0) & ok]
            if len(a) < 8 or len(b) < 8:
                line += f"{'n/a':>16}"; okrow = False; continue
            u = st.mannwhitneyu(a, b, alternative="two-sided")
            A = 1 - u.statistic / (len(a) * len(b))
            good = (A > 0.5) == (want > 0)
            sc[lab].append(-np.log10(max(u.pvalue, 1e-300)) * (1 if good else -1))
            line += f"{u.pvalue:>14.1e}{'*' if good else ' ':>2}"
        if okrow:
            print(line)
for lab, _, _ in ARMS:
    if sc[lab]:
        print(f"  {lab:<12} mean signed -log10(p) = {np.mean(sc[lab]):.2f}  (n={len(sc[lab])})")
M.to_parquet("viab_at_cmax.parquet", index=False)
print("\nwrote viab_at_cmax.parquet")
