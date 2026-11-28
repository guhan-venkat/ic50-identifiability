"""E4 (docs/13): false positives from CCLE's capped IC50s, measured on CCLE's own published data.

docs/10 applied CCLE's rule (IC50 capped at the top concentration) to GDSC curves and found Welch
t-test false positives at 1.80x nominal. Here the same permutation null runs on CCLE's 2015
release itself (24 drugs, 504 lines, IC50 capped at 8 uM), with Cell Model Passports mutations.

Arms, all from the same CCLE curves:
  CAP     CCLE's published IC50 (capped at 8 uM), log10
  EXTRAP  PharmacoGx IC50 for the same CCLE curves (PharmacoDB), log10, not capped
  BOUNDED CCLE's activity area (for GDSC2: 1 - AUC)
Null: shuffle whole mutation profiles across the lines screened for each drug (destroys every
association, keeps the response distribution); both arms see the same shuffled labels.

Run from data/work/. Needs e1_fits_raw.parquet.
"""
import re
import warnings

import numpy as np
import pandas as pd
from scipy import stats as st

warnings.filterwarnings("ignore")
rng = np.random.default_rng(7)

c = pd.read_csv("ext/CCLE_drug_data.csv")
ml = pd.read_csv("model_list.csv.gz")
mp = ml.dropna(subset=["CCLE_ID"]).set_index("CCLE_ID").model_id
c["model_id"] = c["CCLE Cell Line Name"].map(mp)
print(f"CCLE rows {len(c):,}; mapped to Cell Model Passports: {c.model_id.notna().mean():.1%}")
c["CAP"] = np.log10(c["IC50 (uM)"])
c["ACTAREA"] = c["ActArea"]
c["capped"] = c["IC50 (uM)"] >= 7.99
print(f"capped at 8 uM: {c.capped.mean():.1%}")

# extrapolated IC50 for the same curves, from the PharmacoDB re-processing
norm = lambda s: re.sub(r"[^A-Z0-9]", "", str(s).upper())
F = pd.read_parquet("e1_fits_raw.parquet", columns=["dataset", "cell", "compound", "IC50", "state"])  # IC50 does not depend on the sigma model
F = F[F.dataset == "CCLE"].copy()
F["k"] = F.cell.map(norm) + "|" + F.compound.map(norm)
F = F.groupby("k").agg(IC50=("IC50", "median"), state=("state", "first"))
c["k"] = c["Primary Cell Line Name"].map(norm) + "|" + c["Compound"].map(norm)
alias = {"PF2341066": "CRIZOTINIB", "ZD6474": "VANDETANIB", "PD0332991": "PALBOCICLIB",
         "AZD0530": "SARACATINIB", "AEW541": "NVPAEW541", "TAE684": "NVPTAE684",
         "17AAG": "TANESPIMYCIN", "AZD6244": "SELUMETINIB", "TKI258": "DOVITINIB",
         "RAF265": "RAF265CHIR265"}
parts = c["k"].str.split("|", n=1, expand=True)
c["k"] = parts[0] + "|" + parts[1].replace(alias)
c = c.join(F, on="k")
c["EXTRAP"] = np.log10(c["IC50"].where(c["IC50"] > 0))
print(f"matched to PharmacoDB extrapolated IC50: {c.EXTRAP.notna().mean():.1%}")
if c.EXTRAP.notna().mean() < 0.5:
    print("unmatched compounds:", sorted(set(c.loc[c.EXTRAP.isna(), 'Compound']))[:30])

drv = pd.read_parquet("drivers.parquet")
mut = pd.crosstab(drv.model_id, drv.gene_symbol).clip(upper=1)
c = c[c.model_id.isin(mut.index)]
print(f"rows with mutation data: {len(c):,}, drugs {c.Compound.nunique()}, lines {c.model_id.nunique()}")

ARMS = ["CAP", "EXTRAP", "BOUNDED"]
c["BOUNDED"] = c["ACTAREA"]
c["drug"] = c["Compound"]

# the same test on GDSC2, with identical code, so the two screens are directly comparable
G = pd.read_parquet("GDSC2_rescored.parquet")
G = G[G.SANGER_MODEL_ID.isin(mut.index)].copy()
G["model_id"] = G.SANGER_MODEL_ID
G["drug"] = G.DRUG_NAME + "|" + G.DRUG_ID.astype(str)
G["EXTRAP"] = np.log10(G.gdsc_ic50_uM)
G["CAP"] = np.log10(np.minimum(G.gdsc_ic50_uM, G.max_conc_uM))
G["BOUNDED"] = G.auc_response
G["capped"] = G.gdsc_ic50_uM > G.max_conc_uM


def tests(df, labels_of):
    """Welch t and Mann-Whitney per drug x gene, every arm on the rows where it is defined.
    A test with >= 5 lines per group whose p-value is undefined (both groups entirely at the cap,
    zero variance) is scored p = 1: an analyst would report no association."""
    rows = []
    for d, s in df.groupby("drug"):
        M = labels_of(s).to_numpy()
        n = len(s)
        for j in np.nonzero((M.sum(0) >= 8) & (M.sum(0) <= n - 8))[0]:
            v = M[:, j].astype(bool)
            r = {"drug": d, "gene": mut.columns[j]}
            for a in ARMS:
                y = s[a].to_numpy()
                ok = np.isfinite(y)
                if (v & ok).sum() < 5 or (~v & ok).sum() < 5:
                    r[f"t_{a}"] = r[f"u_{a}"] = np.nan
                    continue
                pt = st.ttest_ind(y[v & ok], y[~v & ok], equal_var=False).pvalue
                pu = st.mannwhitneyu(y[v & ok], y[~v & ok]).pvalue
                r[f"t_{a}"] = 1.0 if np.isnan(pt) else pt
                r[f"u_{a}"] = 1.0 if np.isnan(pu) else pu
            rows.append(r)
    return pd.DataFrame(rows)


def run(df, label, nperm):
    bar = "=" * 78
    print(f"\n{label}: {df.drug.nunique()} drugs, {df.model_id.nunique()} lines, "
          f"capped {df.capped.mean():.1%}\n{bar}")
    obs = tests(df, lambda s: mut.reindex(s.model_id).fillna(0))
    null = []
    for _ in range(nperm):
        null.append(tests(df, lambda s: mut.reindex(s.model_id).fillna(0)
                          .iloc[rng.permutation(len(s))]))
    N = pd.concat(null)
    cf = df.groupby("drug").capped.mean()
    unc = df.groupby("drug").capped.apply(lambda x: (~x).sum())
    N["capped"] = N.drug.map(cf)
    N["uncapped_n"] = N.drug.map(unc)
    subsets = [("all drugs", N), ("drugs with >= 30 uncapped curves (docs/10 rule)",
                                  N[N.uncapped_n >= 30])]
    for sname, S in subsets:
        print(f"  {sname}: {len(S):,} null tests over {nperm} permutations")
        for a in ARMS:
            t = (S[f"t_{a}"].dropna() < 0.05).mean(); u = (S[f"u_{a}"].dropna() < 0.05).mean()
            print(f"    {a:<8} Welch t {100*t:6.2f}% ({t/0.05:.2f}x)   Mann-Whitney {100*u:5.2f}%")
    print("  Welch t false-positive rate of CAP by drug capped fraction:")
    bins = pd.cut(N.capped, [-0.01, 0.25, 0.5, 0.75, 0.9, 1.0])
    for b, S in N.groupby(bins, observed=True):
        print(f"    capped {str(b):<14} drugs {S.drug.nunique():>3}  CAP {100*(S.t_CAP<0.05).mean():5.1f}%"
              f"   EXTRAP {100*(S.t_EXTRAP<0.05).mean():5.1f}%")
    pdg = N.groupby("drug").apply(lambda g: (g.t_CAP < 0.05).mean())
    print(f"  Spearman(capped fraction, per-drug CAP FPR) = "
          f"{st.spearmanr(cf.reindex(pdg.index), pdg).statistic:.3f}")
    print("  real associations at q < 0.05:")
    for a in ARMS:
        q = {k: st.false_discovery_control(obs[f"{k}_{a}"].dropna().to_numpy()) for k in "tu"}
        print(f"    {a:<8} Welch t {(q['t']<0.05).sum():>5}   Mann-Whitney {(q['u']<0.05).sum():>5}")
    return obs, N


obs_c, N_c = run(c, "CCLE 2015 release (published IC50 capped at 8 uM)", 20)
obs_g, N_g = run(G, "GDSC2 (docs/10: CCLE's rule applied to GDSC curves)", 3)
N_c.to_csv("e4_ccle_null.csv", index=False); obs_c.to_csv("e4_ccle_real.csv", index=False)
N_g.to_csv("e4_gdsc2_null.csv", index=False)
