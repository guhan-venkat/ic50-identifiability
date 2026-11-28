"""E16 (docs/13): the IC50 conventions measured on PRISM's own curves.

E4 measured CCLE's capping on CCLE's release. PRISM does not cap: through PharmacoDB, a curve that
never reaches 50% mostly has no IC50 at all. The same permutation null as E4 runs here on PRISM.

Arms, all from the same PRISM curves (PharmacoDB processing, e1_fits_raw.parquet):
  CAP     CCLE's rule: log10 IC50 capped at the curve's top concentration, missing set to the cap
  DROP    PharmacoGx log10 IC50 as distributed, missing left missing
  BOUNDED AAC
Null: shuffle whole mutation profiles across the lines screened for each drug; every arm sees the
same shuffled labels. Undefined tests (too few defined values, or zero variance) score p = 1.

Run from data/work/. Needs e1_fits_raw.parquet, model_list.csv.gz, drivers.parquet.
"""
import re
import warnings

import numpy as np
import pandas as pd
from scipy import stats as st

warnings.filterwarnings("ignore")
rng = np.random.default_rng(7)
norm = lambda s: re.sub(r"[^A-Z0-9]", "", str(s).upper())

F = pd.read_parquet("e1_fits_raw.parquet",
                    columns=["dataset", "cell", "compound", "IC50", "AAC", "max_conc", "state"])
P = F[F.dataset == "PRISM"].copy()
print(f"PRISM curves {len(P):,}; unidentified {(P.state != 'POINT').mean():.1%}; "
      f"IC50 missing {P.IC50.isna().mean():.1%} "
      f"(unidentified {P[P.state != 'POINT'].IC50.isna().mean():.1%})")

ml = pd.read_csv("model_list.csv.gz")
mp = {}
for col in [c for c in ["model_name", "CCLE_ID"] if c in ml.columns]:
    k = ml[col].dropna().astype(str)
    if col == "CCLE_ID":
        k = k.str.split("_").str[0]
    for key, mid in zip(k.map(norm), ml.loc[k.index, "model_id"]):
        mp.setdefault(key, mid)
P["model_id"] = P.cell.map(norm).map(mp)
print(f"mapped to Cell Model Passports: {P.model_id.notna().mean():.1%}")

drv = pd.read_parquet("drivers.parquet")
mut = pd.crosstab(drv.model_id, drv.gene_symbol).clip(upper=1)
P = P[P.model_id.isin(mut.index)]

P["capped"] = P.IC50.isna() | (P.IC50 >= P.max_conc)
P["DROP"] = np.log10(P.IC50.where(P.IC50 > 0))
P["CAP"] = np.log10(np.where(P.capped, P.max_conc, P.IC50))
P["BOUNDED"] = P.AAC
P["drug"] = P.compound
# a line screened more than once for a drug: one value per line, the median (missing if all are)
P = P.groupby(["drug", "model_id"], as_index=False).agg(
    CAP=("CAP", "median"), DROP=("DROP", "median"), BOUNDED=("BOUNDED", "median"),
    capped=("capped", "mean"))
P["capped"] = P.capped > 0.5
print(f"rows with mutation data: {len(P):,}, drugs {P.drug.nunique()}, lines {P.model_id.nunique()}; "
      f"capped {P.capped.mean():.1%}; DROP defined {P.DROP.notna().mean():.1%}")

ARMS = ["CAP", "DROP", "BOUNDED"]


def tests(df, labels_of):
    """As in e4_ccle_capping.py: Welch t and Mann-Whitney per drug x gene (>= 8 mutants and
    >= 8 wild-type lines screened), every arm on the rows where it is defined. An arm with < 5
    defined lines in either group, or an undefined p-value, scores p = 1 (no association reported)."""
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
                    r[f"t_{a}"] = r[f"u_{a}"] = 1.0
                    r[f"def_{a}"] = False
                    continue
                pt = st.ttest_ind(y[v & ok], y[~v & ok], equal_var=False).pvalue
                pu = st.mannwhitneyu(y[v & ok], y[~v & ok]).pvalue
                r[f"t_{a}"] = 1.0 if np.isnan(pt) else pt
                r[f"u_{a}"] = 1.0 if np.isnan(pu) else pu
                r[f"def_{a}"] = True
                if a == "BOUNDED":  # AAC: higher = more sensitive
                    r["mut_more_sensitive"] = np.median(y[v & ok]) > np.median(y[~v & ok])
            rows.append(r)
    return pd.DataFrame(rows)


bar = "=" * 78
labels = lambda s: mut.reindex(s.model_id).fillna(0)
obs = tests(P, labels)
NPERM = 3
N = pd.concat([tests(P, lambda s: labels(s).iloc[rng.permutation(len(s))]) for _ in range(NPERM)])
N["capped"] = N.drug.map(P.groupby("drug").capped.mean())

print(f"\n{bar}\nnull: {len(N):,} tests over {NPERM} permutations\n{bar}")
for a in ARMS:
    t = (N[f"t_{a}"] < 0.05).mean(); u = (N[f"u_{a}"] < 0.05).mean()
    print(f"  {a:<8} Welch t {100*t:6.2f}% ({t/0.05:.2f}x)   Mann-Whitney {100*u:5.2f}% ({u/0.05:.2f}x)"
          f"   undefined {100*(~N[f'def_{a}']).mean():5.1f}%")
print("  Welch t false-positive rate of CAP by drug capped fraction:")
for b, S in N.groupby(pd.cut(N.capped, [-0.01, 0.25, 0.5, 0.75, 0.9, 1.0]), observed=True):
    print(f"    capped {str(b):<14} drugs {S.drug.nunique():>4}  CAP {100*(S.t_CAP<0.05).mean():5.1f}%"
          f"   DROP {100*(S.t_DROP<0.05).mean():5.1f}%   BOUNDED {100*(S.t_BOUNDED<0.05).mean():5.1f}%")

print(f"\n{bar}\nreal associations at q < 0.05 (BH over all {len(obs):,} tests, undefined = p 1)\n{bar}")
for a in ARMS:
    for k in "tu":
        obs[f"q{k}_{a}"] = st.false_discovery_control(obs[f"{k}_{a}"].to_numpy())
    print(f"  {a:<8} Welch t {(obs[f'qt_{a}']<0.05).sum():>6}   Mann-Whitney {(obs[f'qu_{a}']<0.05).sum():>6}"
          f"   tests undefined {100*(~obs[f'def_{a}']).mean():5.1f}%")
hit = obs[obs.qu_BOUNDED < 0.05]
print(f"  of {len(hit)} BOUNDED Mann-Whitney hits, DROP Mann-Whitney recovers "
      f"{(hit.qu_DROP < 0.05).mean():.1%}, CAP Mann-Whitney {(hit.qu_CAP < 0.05).mean():.1%}")
for sens, S in hit.groupby("mut_more_sensitive"):
    print(f"    mutants more {'sensitive' if sens else 'resistant':<9} n {len(S):>5}: DROP recovers "
          f"{(S.qu_DROP < 0.05).mean():.1%}, DROP undefined {(~S.def_DROP).mean():.1%}")

N.to_csv("e16_prism_null.csv", index=False)
obs.to_csv("e16_prism_real.csv", index=False)
