"""E14: two leads opened by E3 and E9.

(a) E3 tested fixed-concentration viability (1 and 10 uM) across laboratories and found it no less
    window-dependent than AUC. The measure docs/11 and E10 recommend uses a PER-DRUG reference
    (the drug's median identified IC50 in GDSC2). Does VIAB@REF transport across laboratories?
(b) E9: ~20 points more unidentified curves are identified by a screen with a higher top dose.
    Can the unidentified curve itself say which ones are right-shifted (worth re-screening)?
    Predictors from the curve: viability at the top dose, minimum viability, the drop over the
    last two doses, and the fitted Hill asymptote. Outcome: identified in the higher-dose screen.
Run from data/work/ after e1_multiscreen_fit.py and e2_crosslab.py.
"""
import glob
import itertools

import numpy as np
import pandas as pd
from scipy import stats as st
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import cross_val_predict

F = pd.read_parquet("e1_fits.parquet")
# ---------- (a) VIAB@REF from the per-dose data ----------------------------------------------
ref = F[(F.dataset == "GDSC2") & (F.state == "POINT")].assign(
    ic=lambda d: 10 ** (0.5 * (d.ci_lo + d.ci_hi))).groupby("compound_id").ic.median()
print(f"compounds with a GDSC2 reference concentration: {len(ref)}")
cols = ["exp_id", "compound_id", "dose", "response"]
D = pd.concat([pd.read_parquet(f, columns=cols) for f in glob.glob("ext/pdb/*.parquet")], ignore_index=True)
D = D[D.compound_id.isin(ref.index) & (D.dose > 0)]
D = D.groupby(["exp_id", "compound_id", "dose"]).response.mean().reset_index().sort_values(["exp_id", "dose"])
D["lc"] = np.log10(D.dose); D["v"] = D.response / 100
D["lref"] = np.log10(D.compound_id.map(ref))


def interp(g):
    x, y, r = g.lc.to_numpy(), g.v.to_numpy(), g.lref.iat[0]
    return np.interp(r, x, y) if x.min() <= r <= x.max() else np.nan


vr = D.groupby("exp_id").apply(interp).rename("viab_ref")
F = F.join(vr, on="exp_id")
print(f"curves with VIAB@REF: {F.viab_ref.notna().sum():,}")
P = F.groupby(["dataset", "cell_uid", "compound_id"]).agg(
    viab_ref=("viab_ref", "median"), aac=("AAC", "median"), auc_window=("auc_window", "median"),
    viab_1uM=("viab_1uM", "median"), lic=("IC50", lambda x: np.log10(x[x > 0]).median()),
    max_conc=("max_conc", "median"), min_conc=("min_conc", "median"),
    ident=("state", lambda x: (x == "POINT").mean() >= 0.5)).reset_index()
SCREENS = ["GDSC2", "GDSC1", "CTRPv2", "CCLE", "gCSI", "FIMM", "PRISM"]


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
    J = J.dropna(subset=["viab_ref_a", "viab_ref_b"])
    if len(J) < 500:
        continue
    same = ((J.max_conc_a / J.max_conc_b).between(1 / 1.5, 1.5) & (J.min_conc_a / J.min_conc_b).between(1 / 3, 3))
    for w, s in (("all", J), ("same", J[same]), ("different", J[~same])):
        r = {"A": A, "B": B, "window": w, "n": len(s)}
        for m in ("viab_ref", "aac", "auc_window", "viab_1uM", "lic"):
            r[m] = wd(s, m)
        rows.append(r)
T = pd.DataFrame(rows)
pv = T.pivot_table(index=["A", "B"], columns="window", values=["viab_ref", "aac", "auc_window", "viab_1uM", "lic"])
print("\n(a) cross-lab within-drug Spearman, restricted to pairs where VIAB@REF exists in both screens")
print(pv.to_string(float_format=lambda v: f"{v:.3f}"))
med = T.groupby("window")[["viab_ref", "aac", "auc_window", "viab_1uM", "lic"]].median()
print("\nmedian over lab pairs:"); print(med.to_string(float_format=lambda v: f"{v:.3f}"))
print("drop same - different:"); print((med.loc["same"] - med.loc["different"]).to_string(float_format=lambda v: f"{v:.3f}"))
T.to_csv("e14_viabref_transport.csv", index=False)

# ---------- (b) which unidentified curves are rescued by a higher dose? ------------------------
X = F.groupby(["dataset", "cell_uid", "compound_id"]).agg(
    viab_at_max=("viab_at_max", "median"), minviab=("minviab", "median"), einf=("einf", "median"),
    max_conc=("max_conc", "median"), ident=("state", lambda x: (x == "POINT").mean() >= 0.5)).reset_index()
# drop over the last two tested doses, from the per-dose data (only for the screens being predicted)
out = []
for A in ("GDSC2", "GDSC1", "CCLE", "gCSI"):
    Ua = X[(X.dataset == A) & ~X.ident]
    for B in SCREENS:
        if B == A:
            continue
        J = Ua.merge(X[X.dataset == B][["cell_uid", "compound_id", "ident", "max_conc"]],
                     on=["cell_uid", "compound_id"], suffixes=("", "_b"))
        J = J[J.max_conc_b >= 3 * J.max_conc]
        if B == "PRISM":
            continue
        J["target"] = A; J["rescuer"] = B
        out.append(J)
Q = pd.concat(out, ignore_index=True)
Q["y"] = Q.ident_b.astype(int)
print(f"\n(b) unidentified curves with a >= 3x higher-dose partner (PRISM excluded): {len(Q):,}; "
      f"rescued {100*Q.y.mean():.1f}%")
for f in ("viab_at_max", "minviab", "einf"):
    print(f"   AUROC of low {f:<12} for rescue: {roc_auc_score(Q.y, -Q[f]):.3f}")
Xf = np.column_stack([Q.viab_at_max, Q.minviab, Q.einf, np.log10(Q.max_conc_b / Q.max_conc)])
pr = cross_val_predict(LogisticRegression(max_iter=2000), Xf, Q.y, cv=5, method="predict_proba")[:, 1]
print(f"   AUROC, logistic on all four (5-fold CV): {roc_auc_score(Q.y, pr):.3f}")
Q["bin"] = pd.cut(Q.viab_at_max, [-1, 0.6, 0.7, 0.8, 0.9, 1.0, 5])
print("   rescue rate by viability at the top tested dose:")
print(Q.groupby("bin", observed=True).agg(n=("y", "size"), rescued=("y", "mean")).to_string(float_format=lambda v: f"{v:.3f}"))
Q.to_csv("e14_rescue.csv", index=False)

# ---------- (a2) the same comparison on IDENTICAL pairs --------------------------------------
# PharmacoGx gives no IC50 for most curves that never reach 50%, so 'lic' above is computed on a
# more responsive subset. Two fair versions: (i) only pairs where every measure exists in both
# screens; (ii) all pairs, with an unreached IC50 ranked as the most resistant value (a tie at +inf).
MS = ["viab_ref", "aac", "auc_window", "viab_1uM", "lic"]
rows = []
for A, B in itertools.combinations(SCREENS, 2):
    J = P[P.dataset == A].merge(P[P.dataset == B], on=["cell_uid", "compound_id"], suffixes=("_a", "_b"))
    base = J.dropna(subset=["viab_ref_a", "viab_ref_b", "aac_a", "aac_b", "auc_window_a", "auc_window_b"])
    if len(base) < 500:
        continue
    common = base.dropna(subset=["lic_a", "lic_b", "viab_1uM_a", "viab_1uM_b"])
    filled = base.copy()
    for sfx in ("_a", "_b"):
        filled["lic" + sfx] = filled["lic" + sfx].fillna(99.0)
    for lab, s in (("common", common), ("unreached=max", filled)):
        r = {"A": A, "B": B, "version": lab, "n": len(s)}
        for m in MS:
            r[m] = wd(s, m)
        rows.append(r)
T2 = pd.DataFrame(rows)
print("\n(a2) fair comparison, median over lab pairs:")
print(T2.groupby("version")[MS + ["n"]].median().to_string(float_format=lambda v: f"{v:.3f}"))
T2.to_csv("e14_transport_fair.csv", index=False)
