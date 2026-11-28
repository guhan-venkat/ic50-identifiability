"""Re-verify every headline number in docs/01-11 against the saved data.

One figure (docs/10's "91%") turned out to have been written from assumption rather than from
output. That is exactly the kind of error that survives review, so every claim that CAN be
recomputed from saved artefacts is recomputed here.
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
print("=== identifiability (docs/03, 09) ===")
chk("UNINFORMATIVE share", (R.state == "UNINFORMATIVE").mean(), 0.776, 0.003, "52 §3.2")
chk("POINT share", (R.state == "POINT").mean(), 0.224, 0.003, "52 §3.2")
chk("LOWER count", (R.state == "LOWER").sum(), 0, 0, "52 §3.2")
chk("curves total", len(R), 240324, 0, "52 §1")
pt = R[R.state == "POINT"]
chk("POINT CI < 10-fold", (pt.ic50_ci_width_log10 < 1).mean(), 0.984, 0.01, "52 §3.2 CORRECTED")
chk("median CI width (log10)", pt.ic50_ci_width_log10.median(), 0.191, 0.01, "52 §3.2 CORRECTED")
chk("naive censored (IC50>MAXCONC)", (R.gdsc_ic50_uM > R.max_conc_uM).mean(), 0.723, 0.005, "52 §1")

d = pd.read_parquet("decomposed.parquet")
print("\n=== raw-well evidence (docs/03) ===")
chk("empirically censored (min viab>0.5)", d.cens_empirical.mean(), 0.723, 0.005, "52 §1")
cen = d[d.cens_fitflag]
chk("censored: median min viability", cen.minviab.median(), 0.825, 0.01, "52 §1")
chk("censored: median viab at top dose", cen.viab_at_max.median(), 0.888, 0.01, "52 §1")

print("\n=== P2 (docs/02) ===")
p2 = pd.read_csv("p2_results.csv")
chk("drugs tested", len(p2), 188, 0, "51 §2")
chk("significant q<0.05 share", (p2.q < 0.05).mean(), 0.963, 0.01, "51 §2")
chk("obs SD / null SD", p2.obs_sd.median() / p2.null_sd.median(), 2.18, 0.03, "51 §2")

print("\n=== P3 (docs/04; rescored on the primary states 2026-11-19, docs/14) ===")
p3, p3b = pd.read_csv("p3_results.csv"), pd.read_csv("p3b_results.csv")
chk("AUROC, mutation+tissue (primary states)", p3.auc.median(), 0.706, 0.005, "docs/14 2026-11-19")
chk("AUROC, +expression (primary states)", p3b.auc.median(), 0.740, 0.005, "docs/14 2026-11-19")
chk("rho all pairs (+expr, primary)", p3b.rho_all.median(), 0.527, 0.005, "docs/14 2026-11-19")
chk("rho identified (+expr, primary)", p3b.rho_point.median(), 0.429, 0.005, "docs/14 2026-11-19")
chk("inflation (+expr, primary)", p3b.rho_all.median() - p3b.rho_point.median(), 0.098, 0.005, "docs/14 2026-11-19")

print("\n=== conventions (docs/10) ===")
ca = pd.read_csv("cap_attenuation.csv")
sel = ca[(ca.p_EXTRAP < 0.01) | (ca.p_CAP < 0.01)]
chk("tests significant under either", len(sel), 2416, 5, "59 §2")
chk("attenuation ratio", sel.absA_CAP.median() / sel.absA_EXTRAP.median(), 0.726, 0.01, "59 §2")
chk("attenuates in fraction", (sel.absA_CAP < sel.absA_EXTRAP).mean(), 0.758, 0.01, "59 §2")
R["cap"] = np.log10(np.minimum(R.gdsc_ic50_uM, R.max_conc_uM))
ties = R.groupby("DRUG_NAME")["cap"].apply(lambda s: (s == s.max()).mean())
chk("median share at the cap (CORRECTED)", ties.median(), 0.780, 0.01, "59 §0 CORRECTED")

print("\n=== replication (docs/07) ===")
rep = pd.read_parquet("replication.parquet")
rep["ib"] = (~rep.cens1) & (rep.state == "POINT")
rep["nn"] = rep.cens1 & (rep.state != "POINT")
chk("overlapping pairs", len(rep), 104623, 5, "56 §0")
chk("r, both established", np.corrcoef(rep[rep.ib].l1, rep[rep.ib].l2)[0, 1], 0.885, 0.01, "56 §2")
chk("r, neither established", np.corrcoef(rep[rep.nn].l1, rep[rep.nn].l2)[0, 1], 0.605, 0.01, "56 §2")

print("\n=== reliability (docs/08) ===")
ri = pd.read_csv("replicate_ic50.csv")
chk("within-drug IC50 reliability", ri.rho.median(), 0.783, 0.01, "57 §7")
chk("ceiling sqrt(rho)", np.sqrt(ri.rho.median()), 0.885, 0.01, "57 §7")

print("\n=== constructive (docs/11) ===")
pr = pd.read_csv("perdrug_ref.csv")
ne = int((pr.q_EXTRAP < 0.05).sum())
chk("EXTRAP significant", ne, 713, 3, "60 §2")
chk("EMAX / EXTRAP", int((pr.q_EMAX < 0.05).sum()) / ne, 0.63, 0.02, "60 §2")
chk("REF_MED / EXTRAP", int((pr.q_REF_MED < 0.05).sum()) / ne, 0.60, 0.02, "60 §2")
chk("VIAB1 / EXTRAP", int((pr.q_VIAB1 < 0.05).sum()) / ne, 0.32, 0.02, "60 §2")

print("\n" + "=" * 78)
print(f"VERIFIED {len(OK)} / {len(OK)+len(BAD)} claims")
if BAD:
    print("MISMATCHES:")
    for l, g, w, doc in BAD:
        print(f"  {l}: got {g:.4g}, doc says {w:.4g}   ({doc})")
else:
    print("No mismatches. Every recomputable headline number checks out.")
