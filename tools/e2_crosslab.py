"""E2, E3, E9 (docs/13): cross-laboratory replication, measured through one processing pipeline.

Input: e1_fits.parquet (every curve of nine screens, refit with the docs/03 profile likelihood).
PharmacoDB maps cell lines and compounds to shared identifiers, so a (cell line, drug) pair can
be matched across studies without name heuristics.

E2  For every pair of screens: agreement of log10 IC50 within drug, split by identification in
    each screen (both / one / neither). IC50 = PharmacoGx's fitted value, which (like GDSC's)
    is extrapolated when the curve does not reach 50%.
E3  Bounded measures across laboratories: PharmacoGx AAC (integrated over each screen's own
    window), observed Emax, and viability interpolated at fixed concentrations. Split by whether
    the two screens used the same concentration window.
E9  For pairs unidentified in one screen and tested to a higher top concentration in the other:
    how often does the higher-dose screen establish an IC50?

Run from data/work/.
"""
import itertools
import warnings

import numpy as np
import pandas as pd
from scipy import stats as st

warnings.filterwarnings("ignore")
F = pd.read_parquet("e1_fits.parquet")
F["ident"] = (F.state == "POINT").astype(float)
F["lic"] = np.log10(F.IC50.where(F.IC50 > 0))
F["lic_pl"] = 0.5 * (F.ci_lo + F.ci_hi)
F["emax"] = 1 - F.minviab.clip(-0.2, 1.5)
F["aac"] = F.AAC
MEAS = ["lic", "aac", "emax", "viab_0.1uM", "viab_1uM", "viab_10uM", "auc_window"]
agg = {m: "median" for m in MEAS + ["lic_pl", "max_conc", "min_conc"]}
agg["ident"] = "mean"
P = F.groupby(["dataset", "cell_uid", "compound_id"]).agg(agg).reset_index()
P["ident"] = P["ident"] >= 0.5
print("pair-level rows per screen:")
print(P.groupby("dataset").agg(pairs=("ident", "size"), identified=("ident", "mean"))
      .to_string(float_format=lambda x: f"{x:.3f}"))

SCREENS = ["GDSC2", "GDSC1", "CTRPv2", "CCLE", "gCSI", "FIMM", "PRISM"]
MIN_PER_DRUG = 20


def within_drug(df, a, b):
    """median per-drug Spearman, n drugs, and pooled Spearman of drug-centred ranks."""
    rs = []
    for _, s in df.groupby("compound_id"):
        s = s[[a, b]].dropna()
        if len(s) >= MIN_PER_DRUG and s[a].nunique() > 2 and s[b].nunique() > 2:
            rs.append(st.spearmanr(s[a], s[b]).statistic)
    return (np.nanmedian(rs) if rs else np.nan), len(rs)


rows, trans, e9 = [], [], []
for A, B in itertools.combinations(SCREENS, 2):
    J = P[P.dataset == A].merge(P[P.dataset == B], on=["cell_uid", "compound_id"],
                                suffixes=("_a", "_b"))
    if len(J) < 500 or J.compound_id.nunique() < 5:
        continue
    J["stratum"] = np.select([J.ident_a & J.ident_b, J.ident_a & ~J.ident_b,
                              ~J.ident_a & J.ident_b], ["both", "A only", "B only"], "neither")
    for sname, s in [("all", J)] + list(J.groupby("stratum")):
        ok = s[["lic_a", "lic_b"]].dropna()
        d = (ok.lic_a - ok.lic_b).abs()
        rho, nd = within_drug(s, "lic_a", "lic_b")
        rows.append(dict(A=A, B=B, stratum=sname, n=len(s), drugs=s.compound_id.nunique(),
                         pooled_r=ok.corr().iloc[0, 1] if len(ok) > 10 else np.nan,
                         within_drug_rho=rho, n_drugs_rho=nd,
                         median_fold=10 ** d.median() if len(d) else np.nan,
                         frac_gt10x=(d > 1).mean() if len(d) else np.nan))
    both = J[J.stratum == "both"]
    rho_pl, nd_pl = within_drug(both, "lic_pl_a", "lic_pl_b")
    rows.append(dict(A=A, B=B, stratum="both (profile-likelihood IC50)", n=len(both),
                     drugs=both.compound_id.nunique(), within_drug_rho=rho_pl, n_drugs_rho=nd_pl,
                     pooled_r=both[["lic_pl_a", "lic_pl_b"]].corr().iloc[0, 1]))
    # E3: transport of bounded measures, same vs different concentration window
    same = ((J.max_conc_a / J.max_conc_b).between(1 / 1.5, 1.5) &
            (J.min_conc_a / J.min_conc_b).between(1 / 3, 3))
    for m in MEAS:
        for wname, s in (("same window", J[same]), ("different window", J[~same]), ("all", J)):
            rho, nd = within_drug(s, f"{m}_a", f"{m}_b")
            trans.append(dict(A=A, B=B, measure=m, window=wname, n=len(s), rho=rho, n_drugs=nd))
    # E9: higher top dose in the other screen
    for X, Y in ((A, B), (B, A)):
        x, y = ("_a", "_b") if X == A else ("_b", "_a")
        un = J[~J[f"ident{x}"]]
        hi = un[un[f"max_conc{y}"] >= 3 * un[f"max_conc{x}"]]
        lo = un[un[f"max_conc{y}"] <= un[f"max_conc{x}"] * 1.5]
        e9.append(dict(unidentified_in=X, other=Y, n_higher=len(hi),
                       ident_when_other_higher=hi[f"ident{y}"].mean() if len(hi) else np.nan,
                       n_similar=len(lo),
                       ident_when_other_similar=lo[f"ident{y}"].mean() if len(lo) else np.nan,
                       median_top_ratio=(hi[f"max_conc{y}"] / hi[f"max_conc{x}"]).median()
                       if len(hi) else np.nan))

R = pd.DataFrame(rows); T = pd.DataFrame(trans); E = pd.DataFrame(e9)
pd.set_option("display.width", 220); pd.set_option("display.max_rows", 500)
f3 = lambda x: f"{x:.3f}"
print("\n=== E2: log10 IC50 agreement across screens, by identification ===")
print(R.to_string(index=False, float_format=f3))
print("\n=== E2 summary: within-drug rho, both-identified vs neither ===")
piv = R[R.stratum.isin(["both", "neither", "all"])].pivot_table(
    index=["A", "B"], columns="stratum", values="within_drug_rho")
piv["both_minus_neither"] = piv["both"] - piv["neither"]
print(piv.to_string(float_format=f3))
print(f"lab pairs where both > neither: {(piv.both_minus_neither > 0).sum()} / {piv.both_minus_neither.notna().sum()}")

print("\n=== E3: transport of each measure (median within-drug Spearman) ===")
tp = T.pivot_table(index=["A", "B", "measure"], columns="window", values="rho")
tp["drop"] = tp["same window"] - tp["different window"]
print(tp.to_string(float_format=f3))
print("\nmedian over lab pairs:")
print(tp.groupby("measure")[["all", "same window", "different window", "drop"]].median()
      .to_string(float_format=f3))

print("\n=== E9: does a higher top concentration rescue unidentified curves? ===")
print(E.to_string(index=False, float_format=f3))
tot = E.dropna(subset=["ident_when_other_higher"])
w = (tot.ident_when_other_higher * tot.n_higher).sum() / tot.n_higher.sum()
w2 = (E.dropna().ident_when_other_similar * E.dropna().n_similar).sum() / E.dropna().n_similar.sum()
print(f"pooled: identified in the higher-dose screen {100*w:.1f}% (n={tot.n_higher.sum():,}); "
      f"in a similar-dose screen {100*w2:.1f}%")

R.to_csv("e2_crosslab_ic50.csv", index=False)
T.to_csv("e3_transport.csv", index=False)
E.to_csv("e9_higher_dose.csv", index=False)
P.to_parquet("e1_pairs.parquet", index=False)
