"""Recompute the reported numbers in docs/01 to docs/11 from the saved outputs.

One figure in docs/10 (91%) had been written without being computed, so every number that can
be recomputed from saved outputs is checked here. Run from data/work/.
"""
import numpy as np
import pandas as pd
from scipy import stats as st

OK, BAD = [], []


def chk(label, got, want, tol, doc):
    good = abs(got - want) <= tol
    (OK if good else BAD).append((label, got, want, doc))
    print(f"  [{'OK ' if good else 'BAD'}] {label:<52} got {got:>10.4g}  doc {want:>10.4g}   {doc}")


R = pd.read_parquet("GDSC2_rescored.parquet")
print("identifiability (docs/03, 09)")
chk("UNINFORMATIVE share", (R.state == "UNINFORMATIVE").mean(), 0.776, 0.003, "docs/03 section 3.2")
chk("POINT share", (R.state == "POINT").mean(), 0.224, 0.003, "docs/03 section 3.2")
chk("LOWER count", (R.state == "LOWER").sum(), 0, 0, "docs/03 section 3.2")
chk("curves total", len(R), 240324, 0, "docs/03 section 1")
pt = R[R.state == "POINT"]
chk("POINT CI < 10-fold", (pt.ic50_ci_width_log10 < 1).mean(), 0.984, 0.01, "docs/03 section 3.2, corrected")
chk("median CI width (log10)", pt.ic50_ci_width_log10.median(), 0.191, 0.01, "docs/03 section 3.2, corrected")
chk("naive censored (IC50>MAXCONC)", (R.gdsc_ic50_uM > R.max_conc_uM).mean(), 0.723, 0.005, "docs/03 section 1")

d = pd.read_parquet("decomposed.parquet")
print("\nraw-well evidence (docs/03)")
chk("empirically censored (min viab>0.5)", d.cens_empirical.mean(), 0.723, 0.005, "docs/03 section 1")
cen = d[d.cens_fitflag]
chk("censored: median min viability", cen.minviab.median(), 0.825, 0.01, "docs/03 section 1")
chk("censored: median viab at top dose", cen.viab_at_max.median(), 0.888, 0.01, "docs/03 section 1")

print("\nP2 (docs/02)")
p2 = pd.read_csv("p2_results.csv")
chk("drugs tested", len(p2), 188, 0, "docs/02 section 2")
chk("significant q<0.05 share", (p2.q < 0.05).mean(), 0.963, 0.01, "docs/02 section 2")
chk("obs SD / null SD", p2.obs_sd.median() / p2.null_sd.median(), 2.18, 0.03, "docs/02 section 2")

print("\nP3 (docs/04; rescored on the primary states, docs/14)")
p3, p3b = pd.read_csv("p3_results.csv"), pd.read_csv("p3b_results.csv")
chk("AUROC, mutation+tissue (primary states)", p3.auc.median(), 0.706, 0.005, "docs/14 2026-11-19")
chk("AUROC, +expression (primary states)", p3b.auc.median(), 0.740, 0.005, "docs/14 2026-11-19")
chk("rho all pairs (+expr, primary)", p3b.rho_all.median(), 0.527, 0.005, "docs/14 2026-11-19")
chk("rho identified (+expr, primary)", p3b.rho_point.median(), 0.429, 0.005, "docs/14 2026-11-19")
chk("inflation (+expr, primary)", p3b.rho_all.median() - p3b.rho_point.median(), 0.098, 0.005, "docs/14 2026-11-19")

print("\nconventions (docs/10)")
ca = pd.read_csv("cap_attenuation.csv")
sel = ca[(ca.p_EXTRAP < 0.01) | (ca.p_CAP < 0.01)]
chk("tests significant under either", len(sel), 2416, 5, "docs/10 section 2")
chk("attenuation ratio", sel.absA_CAP.median() / sel.absA_EXTRAP.median(), 0.726, 0.01, "docs/10 section 2")
chk("attenuates in fraction", (sel.absA_CAP < sel.absA_EXTRAP).mean(), 0.758, 0.01, "docs/10 section 2")
R["cap"] = np.log10(np.minimum(R.gdsc_ic50_uM, R.max_conc_uM))
ties = R.groupby("DRUG_NAME")["cap"].apply(lambda s: (s == s.max()).mean())
chk("median share at the cap (corrected)", ties.median(), 0.780, 0.01, "docs/10 section 0, corrected")

print("\nreplication (docs/07)")
rep = pd.read_parquet("replication.parquet")
rep["ib"] = (~rep.cens1) & (rep.state == "POINT")
rep["nn"] = rep.cens1 & (rep.state != "POINT")
chk("overlapping pairs", len(rep), 104623, 5, "docs/07 section 0")
chk("r, both established", np.corrcoef(rep[rep.ib].l1, rep[rep.ib].l2)[0, 1], 0.885, 0.01, "docs/07 section 2")
chk("r, neither established", np.corrcoef(rep[rep.nn].l1, rep[rep.nn].l2)[0, 1], 0.605, 0.01, "docs/07 section 2")

print("\nreliability (docs/08)")
ri = pd.read_csv("replicate_ic50.csv")
chk("within-drug IC50 reliability", ri.rho.median(), 0.783, 0.01, "docs/08 section 7")
chk("ceiling sqrt(rho)", np.sqrt(ri.rho.median()), 0.885, 0.01, "docs/08 section 7")

print("\nconstructive (docs/11)")
pr = pd.read_csv("perdrug_ref.csv")
ne = int((pr.q_EXTRAP < 0.05).sum())
chk("EXTRAP significant", ne, 713, 3, "docs/11 section 2")
chk("EMAX / EXTRAP", int((pr.q_EMAX < 0.05).sum()) / ne, 0.63, 0.02, "docs/11 section 2")
chk("REF_MED / EXTRAP", int((pr.q_REF_MED < 0.05).sum()) / ne, 0.60, 0.02, "docs/11 section 2")
chk("VIAB1 / EXTRAP", int((pr.q_VIAB1 < 0.05).sum()) / ne, 0.32, 0.02, "docs/11 section 2")

print(f"\nverified {len(OK)} / {len(OK)+len(BAD)} claims")
if BAD:
    print("mismatches:")
    for l, g, w, doc in BAD:
        print(f"  {l}: got {g:.4g}, doc says {w:.4g}   ({doc})")
else:
    print("no mismatches")
