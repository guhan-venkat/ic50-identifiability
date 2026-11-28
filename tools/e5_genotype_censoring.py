"""E5 (docs/13): does identification status depend on genotype WITHIN lineage?

docs/02 showed identification varies with cancer type within drug. Cancer type is a proxy for
genotype, so the stronger claim needs a within-lineage test. Per drug x driver gene, a
Cochran-Mantel-Haenszel test of (mutant vs wild type) x (IC50 identified vs not), stratified by
TCGA cancer type. Null: permute cell-line mutation profiles WITHIN cancer type (whole rows, so
co-mutation structure is kept) and rerun every test with identical code.

Run from data/work/.
"""
import numpy as np
import pandas as pd
from scipy import stats as st

rng = np.random.default_rng(20260923)
R = pd.read_parquet("GDSC2_rescored.parquet")
drv = pd.read_parquet("drivers.parquet")
R["ident"] = R["ic50_is_concentration"].astype(int)

cnt = drv.gene_symbol.value_counts()
genes = cnt[cnt >= 15].index.tolist()
mut = pd.crosstab(drv.model_id, drv.gene_symbol).clip(upper=1).reindex(columns=genes, fill_value=0)

lines = pd.Index(sorted(R.SANGER_MODEL_ID.unique()))
M = mut.reindex(lines).fillna(0).to_numpy(np.float64)        # lines x genes
tis = R.drop_duplicates("SANGER_MODEL_ID").set_index("SANGER_MODEL_ID").reindex(lines)["TCGA_DESC"]
tis = tis.fillna("UNCLASSIFIED").to_numpy()
print(f"lines {len(lines)}, genes {len(genes)}")


def cmh_all(Mx):
    """Return DataFrame of CMH chi2, p, MH odds ratio for every eligible drug x gene."""
    out = []
    for dname, s in R.groupby("DRUG_ID"):
        f = s.ident.mean()
        if len(s) < 250 or f < 0.05 or f > 0.95:
            continue
        idx = lines.get_indexer(s.SANGER_MODEL_ID)
        y = s.ident.to_numpy(np.float64)
        X = Mx[idx]                                  # n x g
        strata = tis[idx]
        num = np.zeros(X.shape[1]); var = np.zeros(X.shape[1])
        orn = np.zeros(X.shape[1]); ord_ = np.zeros(X.shape[1])
        nmut = X.sum(0)
        for k in np.unique(strata):
            sel = strata == k
            n = sel.sum()
            if n < 2:
                continue
            yk, Xk = y[sel], X[sel]
            n1 = yk.sum()                            # identified in stratum
            if n1 == 0 or n1 == n:
                continue
            m1 = Xk.sum(0)                           # mutants in stratum
            a = (Xk * yk[:, None]).sum(0)            # mutant & identified
            e = m1 * n1 / n
            v = m1 * (n - m1) * n1 * (n - n1) / (n * n * (n - 1))
            num += a - e
            var += v
            b = m1 - a                               # mutant, not identified
            c = n1 - a                               # wild type, identified
            d = (n - m1) - c                         # wild type, not identified
            orn += a * d / n
            ord_ += b * c / n
        ok = (var > 0) & (nmut >= 10) & (nmut <= len(s) - 10)
        chi = np.where(ok, num ** 2 / np.where(var > 0, var, 1), np.nan)
        p = st.chi2.sf(chi, 1)
        with np.errstate(all="ignore"):
            orr = orn / ord_
        for j in np.nonzero(ok)[0]:
            out.append((dname, s.DRUG_NAME.iat[0], genes[j], int(nmut[j]), chi[j], p[j], orr[j],
                        np.sign(num[j])))
    df = pd.DataFrame(out, columns=["drug_id", "drug", "gene", "n_mut", "chi2", "p", "or_mh", "dir"])
    df["q"] = st.false_discovery_control(df.p.to_numpy())
    return df


obs = cmh_all(M)
print(f"\ntests: {len(obs):,} ({obs.drug_id.nunique()} drugs x up to {len(genes)} genes)")
for thr in (0.05, 0.01):
    print(f"  q<{thr}: {(obs.q < thr).sum():,}  ({100*(obs.q<thr).mean():.2f}%)")
print(f"  nominal p<0.05: {100*(obs.p<0.05).mean():.2f}%")

# ---- permutation null: shuffle whole mutation rows within cancer type ----------------------
null_hits, null_nom = [], []
for seed in range(3):
    Mp = M.copy()
    for k in np.unique(tis):
        ii = np.nonzero(tis == k)[0]
        Mp[ii] = M[rng.permutation(ii)]
    nd = cmh_all(Mp)
    null_hits.append(int((nd.q < 0.05).sum()))
    null_nom.append(100 * (nd.p < 0.05).mean())
    print(f"  null seed {seed}: q<0.05 {null_hits[-1]:,}   nominal p<0.05 {null_nom[-1]:.2f}%")
print(f"NULL mean q<0.05 hits: {np.mean(null_hits):.1f}  nominal {np.mean(null_nom):.2f}%")

print("\nTop 25 within-lineage associations (MH OR > 1 = mutants more often identified):")
print(obs.sort_values("p").head(25)[["drug", "gene", "n_mut", "or_mh", "p", "q"]]
      .to_string(index=False, float_format=lambda x: f"{x:.3g}"))

frac_sens = (obs[obs.q < 0.05].or_mh > 1).mean()
print(f"\nAmong q<0.05 hits, share where mutants are MORE often identified: {100*frac_sens:.1f}%")

CANON = [("BRAF", ["Dabrafenib", "PLX-4720", "Trametinib", "Selumetinib", "PD0325901", "SB590885"]),
         ("EGFR", ["Afatinib", "Osimertinib", "Gefitinib", "Erlotinib", "Sapitinib"]),
         ("ERBB2", ["Lapatinib"]),
         ("PIK3CA", ["Pictilisib", "Taselisib", "Alpelisib", "Buparlisib", "GNE-317"]),
         ("NRAS", ["Trametinib", "Selumetinib", "PD0325901"]),
         ("KRAS", ["Trametinib", "Selumetinib", "PD0325901"]),
         ("TP53", ["Nutlin-3a (-)"])]
print("\nCanonical pairs (direction check only; TP53/Nutlin expected OR < 1):")
for g, dl in CANON:
    for dn in dl:
        r = obs[(obs.gene == g) & (obs.drug == dn)]
        for _, x in r.iterrows():
            print(f"  {g:<7}{dn:<16} n_mut {x.n_mut:>4}  OR {x.or_mh:6.2f}  p {x.p:.1e}  q {x.q:.1e}")

obs.to_csv("e5_genotype_censoring.csv", index=False)
print("\nwrote e5_genotype_censoring.csv")
