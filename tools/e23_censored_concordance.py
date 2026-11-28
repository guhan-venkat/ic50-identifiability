"""E23 (docs/13, pre-registered 2026-11-20): one within-drug, censoring-aware score.

Within each drug, a concordance index over comparable pairs of cell lines:
  identified vs identified    ordered by the profile-likelihood IC50 (interval midpoint); pairs
                              less than one 0.19-log10 grid step apart are not compared
  identified i vs unidentified j   j is the more resistant, compared only when i's IC50 <= j's top
                              tested dose (j was tested past the concentration that halved i)
  unidentified vs unidentified     not compared
Concordant when the prediction orders the pair the same way; prediction ties count 0.5. Reported:
median over drugs with >= 10 identified and >= 10 unidentified scored curves, and the two parts
(identified-identified, identified-unidentified) with the share of comparable pairs of each kind.

No value is imputed for an unidentified curve, so the score does not depend on how a screen fills
them (extrapolation, capping or dropping), and a predictor that knows only the drug scores 0.5.

Scored on every saved prediction: E7/E17 (GDSC2; DRUG, ADD, GBM, ridge, GS, GraphDRP, tCNNS,
DeepCDR; random pairs, held-out cells, held-out drugs) and E22 (GDSC1, CTRPv2). Replicate
reference: plate A's mean viability ordering plate B (E21).

Run from data/work/ after e17_evaluate.py (writes e17_allpreds_primary.npz), e21 and e22.
Writes e23_concordance.csv and e23_perdrug.csv.
"""
import glob

import numpy as np
import pandas as pd
from scipy import stats as st

conc = pd.read_parquet("curves.parquet", columns=["CONC"]).CONC
lcmin, lcmax = np.log10(conc.min()), np.log10(conc.max())
STEP = ((lcmax + 4) - (lcmin - 3)) / 80           # the primary IC50 grid step
print(f"grid step {STEP:.4f} log10")


def cindex(ident, val, ltop, r):
    """r: resistance-oriented prediction (higher = more resistant)."""
    I, U = np.where(ident)[0], np.where(~ident)[0]
    vi, ri = val[I], r[I]
    dv = vi[:, None] - vi[None, :]
    dr = ri[:, None] - ri[None, :]
    comp = dv >= STEP - 1e-9                        # row line more resistant than column line
    n_ii = int(comp.sum())
    c_ii = float(((dr > 0) & comp).sum() + 0.5 * ((dr == 0) & comp).sum())
    comp2 = vi[:, None] <= ltop[U][None, :]
    d2 = r[U][None, :] - ri[:, None]
    n_iu = int(comp2.sum())
    c_iu = float(((d2 > 0) & comp2).sum() + 0.5 * ((d2 == 0) & comp2).sum())
    n = n_ii + n_iu
    return dict(C=(c_ii + c_iu) / n if n else np.nan, C_ii=c_ii / n_ii if n_ii else np.nan,
                C_iu=c_iu / n_iu if n_iu else np.nan, share_iu=n_iu / n if n else np.nan, n_pairs=n)


def score(source, split, name, drug, ident, val, ltop, r, mask):
    per = []
    for d in np.unique(drug[mask]):
        j = np.where(mask & (drug == d))[0]
        j = j[np.isfinite(r[j])]
        if ident[j].sum() < 10 or (~ident[j]).sum() < 10:
            continue
        per.append(dict(source=source, split=split, predictor=name, drug=d, **cindex(ident[j], val[j], ltop[j], r[j])))
    P = pd.DataFrame(per)
    if P.empty:
        return None, P
    out = dict(source=source, split=split, predictor=name, n_drugs=len(P), C_median=P.C.median(), C_mean=P.C.mean(),
               C_ii_median=P.C_ii.median(), C_iu_median=P.C_iu.median(), share_iu_median=P.share_iu.median())
    return out, P


rows, per = [], []

# ---------------- GDSC2: E7 and E17 predictions on E17's rows ----------------
Z = np.load("e17_inputs.npz", allow_pickle=True)
A = np.load("e17_allpreds_primary.npz")
use = A["use"]
X0 = pd.read_parquet("features.parquet"); Pc = pd.read_parquet("expr_pcs.parquet")
c = pd.read_parquet("classified.parquet", columns=["SANGER_MODEL_ID", "DRUG_ID", "LN_IC50"])
c = c[c.SANGER_MODEL_ID.isin(X0.join(Pc, how="inner").index)].reset_index(drop=True)
assert np.allclose(c.LN_IC50.to_numpy(np.float32), Z["ln_ic50"]), "row order differs from e17_inputs"
r = pd.read_parquet("GDSC2_rescored.parquet", columns=["SANGER_MODEL_ID", "DRUG_ID", "ic50_is_concentration",
                                                       "ic50_log10_lo", "ic50_log10_hi", "max_conc_uM"])
c = c.merge(r, on=["SANGER_MODEL_ID", "DRUG_ID"], how="left")
ident = c.ic50_is_concentration.fillna(False).to_numpy(bool)
val = (0.5 * (c.ic50_log10_lo + c.ic50_log10_hi)).to_numpy()
ltop = np.log10(c.max_conc_uM.to_numpy())
drug = Z["drug"]
NAME = {"graphdrp": "GraphDRP", "tcnns": "tCNNS", "deepcdr": "DeepCDR"}
for k in A.files:
    if k == "use":
        continue
    name, split = k.split("__")
    o, P = score("GDSC2", split, NAME.get(name, name), drug, ident, val, ltop, A[k].astype(float), use)
    if o:
        rows.append(o); per.append(P)

# ---------------- GDSC1 and CTRPv2: E22 predictions ----------------
for screen, sgn in (("GDSC1", 1.0), ("CTRPv2", -1.0)):
    fn = f"e22_pairs_{screen}.parquet"
    if not glob.glob(fn):
        continue
    t = pd.read_parquet(fn)
    dk = pd.factorize(t.dkey)[0]
    for f in sorted(glob.glob(f"e22_pred_{screen}_*.npy")):
        tag = f[len(f"e22_pred_{screen}_"):-4]
        split, name = tag.rsplit("_", 1)
        o, P = score(screen, split, name, dk, t.ident.to_numpy(bool), t.true_l.to_numpy(), t.lmax.to_numpy(),
                     sgn * np.load(f), np.ones(len(t), bool))
        if o:
            rows.append(o); per.append(P)

# ---------------- replicate reference (E21) ----------------
if glob.glob("e21_pairs.parquet"):
    t = pd.read_parquet("e21_pairs.parquet")
    o, P = score("GDSC2 plate replicates", "replicate", "plate A mean viability", t.DRUG_ID.to_numpy(),
                 t.ident_B_fine.to_numpy(bool), t.mid_B_fine.to_numpy(), t.ltop_B.to_numpy(),
                 t.meanv_A.to_numpy(), np.ones(len(t), bool))
    if o:
        rows.append(o); per.append(P)

R = pd.DataFrame(rows)
PD = pd.concat(per, ignore_index=True)
pd.set_option("display.width", 250)
print("\n" + R.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
R.to_csv("e23_concordance.csv", index=False)
PD.to_csv("e23_perdrug.csv", index=False)

# ---------------- pre-registered checks ----------------
print("\nPRE-REGISTERED (docs/13 E23)")
g2 = PD[PD.source == "GDSC2"]
dm = g2[g2.predictor == "DRUG"]
const = [cindex(ident[j], val[j], ltop[j], np.zeros(len(j)))["C"]
         for d in np.unique(drug[use]) for j in [np.where(use & (drug == d))[0]]
         if ident[j].sum() >= 10 and (~ident[j]).sum() >= 10]
print(f"  E23a a predictor constant within drug: max |C - 0.5| = {np.abs(np.array(const) - 0.5).max():.1e} over "
      f"{len(const)} drugs -> {'HOLDS' if np.abs(np.array(const) - 0.5).max() < 1e-12 else 'FAILS'}")
print(f"       E7's out-of-fold drug mean (varies slightly by fold): median C {dm.C.median():.3f}, "
      f"range {dm.C.min():.3f} to {dm.C.max():.3f} over {len(dm)} drug x split rows")
cl = g2[g2.split == "cells"].pivot_table(index="drug", columns="predictor", values="C")
common = cl.dropna(subset=["RIDGE"]).index
for m in ("GraphDRP", "tCNNS", "DeepCDR"):
    dl = (cl.loc[common, m] - cl.loc[common, "RIDGE"]).dropna()
    print(f"  E23b held-out cells, {len(dl)} drugs with ridge: {m:<9} C {cl.loc[common, m].median():.3f} vs ridge "
          f"{cl.loc[common, 'RIDGE'].median():.3f} (diff {dl.median():+.3f}, Wilcoxon p = {st.wilcoxon(dl).pvalue:.2g}) -> "
          f"{'PASS' if cl.loc[common, m].median() <= cl.loc[common, 'RIDGE'].median() else 'FAIL'}")
E17 = pd.read_csv("e17_results_primary.csv")
six = ["DRUG", "ADD", "GBM", "GraphDRP", "tCNNS", "DeepCDR"]
pr = E17[E17.split == "random"].set_index("predictor").pooled_r.reindex(six)
cc = R[(R.source == "GDSC2") & (R.split == "cells")].set_index("predictor").C_median.reindex(six)
tau = st.kendalltau(pr, cc)
print("  random-pair pooled r: " + ", ".join(f"{k} {v:.3f}" for k, v in pr.items()))
print("  held-out-cell C:      " + ", ".join(f"{k} {v:.3f}" for k, v in cc.items()))
print(f"  E23c Kendall tau-b = {tau.statistic:.3f} (bar < 0.5) -> {'PASS' if tau.statistic < 0.5 else 'FAIL'}")
print("wrote e23_concordance.csv, e23_perdrug.csv")
