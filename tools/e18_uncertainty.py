"""E18: 95% confidence intervals for the manuscript's headline rates (2026-11-19).

Curves and tests are not independent: curves of one drug share a concentration design and a
mechanism, and null tests of one drug share a shuffle. So every interval is a percentile bootstrap
that resamples DRUGS (compounds), 2,000 times, recomputing each statistic exactly as the verifiers
compute the point estimate (tools/verify_claims.py, tools/verify_extension.py). Multi-screen shares
resample compounds within each screen.

Run from data/work/. Writes e18_uncertainty.csv.
"""
import numpy as np
import pandas as pd

B = 2000
rng = np.random.default_rng(2026)
rows = []


def boot(name, groups, stat, point=None, note=""):
    """groups: list of per-drug objects; stat(list_of_objects) -> float."""
    est = stat(groups) if point is None else point
    n = len(groups)
    bs = [stat([groups[i] for i in rng.integers(0, n, n)]) for _ in range(B)]
    lo, hi = np.percentile(bs, [2.5, 97.5])
    rows.append(dict(statistic=name, estimate=est, ci_lo=lo, ci_hi=hi, n_drugs=n, note=note))
    print(f"  {name:<58} {est:8.4f}  [{lo:.4f}, {hi:.4f}]  ({n} drugs)")


def share_stat(arrs):            # arrs: list of (k_true, n) -> pooled share
    k = sum(a[0] for a in arrs); n = sum(a[1] for a in arrs)
    return k / n


print("Identification (E1, GDSC2 raw-well refit)")
F = pd.read_parquet("e1_fits.parquet", columns=["dataset", "compound_id", "state"])
F["un"] = F.state != "POINT"
per = {ds: [(g.un.sum(), len(g)) for _, g in s.groupby("compound_id")] for ds, s in F.groupby("dataset")}
for ds, g in per.items():
    boot(f"unidentified share, {ds}", g, share_stat)
# all screens: stratified (resample compounds within each screen)
allg = per
est = share_stat([x for g in allg.values() for x in g])
bs = []
for _ in range(B):
    s = []
    for g in allg.values():
        s += [g[i] for i in rng.integers(0, len(g), len(g))]
    bs.append(share_stat(s))
lo, hi = np.percentile(bs, [2.5, 97.5])
rows.append(dict(statistic="unidentified share, all nine screens", estimate=est, ci_lo=lo, ci_hi=hi,
                 n_drugs=sum(len(g) for g in allg.values()), note="stratified by screen"))
print(f"  {'unidentified share, all nine screens':<58} {est:8.4f}  [{lo:.4f}, {hi:.4f}]")

R = pd.read_parquet("GDSC2_rescored.parquet", columns=["DRUG_ID", "state", "SANGER_MODEL_ID", "ic50_is_concentration"])
boot("GDSC2 raw-well refit, UNINFORMATIVE share", [((g.state == "UNINFORMATIVE").sum(), len(g)) for _, g in R.groupby("DRUG_ID")], share_stat)

print("\nCapping and dropping null false-positive rates (E4, E16)")


def fpr_groups(df, col, dropna):
    out = []
    for _, g in df.groupby("drug"):
        v = g[col].dropna() if dropna else g[col]
        out.append(((v < 0.05).sum(), len(v)))
    return [x for x in out if x[1] > 0]


Nc = pd.read_csv("e4_ccle_null.csv"); Ng = pd.read_csv("e4_gdsc2_null.csv"); Np = pd.read_csv("e16_prism_null.csv")
for lab, df, col, dn in (("CCLE capped, Welch t", Nc, "t_CAP", True), ("CCLE capped, Mann-Whitney", Nc, "u_CAP", True),
                         ("CCLE extrapolated, Welch t", Nc, "t_EXTRAP", True),
                         ("GDSC2 capped (CCLE rule), Welch t", Ng, "t_CAP", True),
                         ("PRISM capped (CCLE rule), Welch t", Np, "t_CAP", False),
                         ("PRISM capped, Mann-Whitney", Np, "u_CAP", False),
                         ("PRISM dropped, Welch t", Np, "t_DROP", False),
                         ("PRISM dropped, Mann-Whitney", Np, "u_DROP", False),
                         ("PRISM AAC, Welch t", Np, "t_BOUNDED", False)):
    boot(f"FPR {lab}", fpr_groups(df, col, dn), share_stat)

print("\nPRISM real associations: share of AAC hits that DROP recovers, by direction (E16)")
Op = pd.read_csv("e16_prism_real.csv")
hit = Op[Op.qu_BOUNDED < 0.05]
for lab, sub in (("mutants more sensitive", hit[hit.mut_more_sensitive == True]),
                 ("mutants more resistant", hit[hit.mut_more_sensitive == False])):
    g = [((s.qu_DROP < 0.05).sum(), len(s)) for _, s in sub.groupby("drug")]
    boot(f"DROP recovers AAC hits, {lab}", g, share_stat)

print("\nClinical exposure (P5, Liston & Davis)")
L = pd.read_parquet("p5_liston.parquet").merge(R[["SANGER_MODEL_ID", "DRUG_ID", "ic50_is_concentration"]],
                                               on=["SANGER_MODEL_ID", "DRUG_ID"])
boot("IC50 above Cmax, unidentified", [((~s.ic50_is_concentration & s.above).sum(), (~s.ic50_is_concentration).sum())
                                       for _, s in L.groupby("DRUG_ID") if (~s.ic50_is_concentration).sum()], share_stat)
boot("IC50 above Cmax, identified", [((s.ic50_is_concentration & s.above).sum(), s.ic50_is_concentration.sum())
                                     for _, s in L.groupby("DRUG_ID") if s.ic50_is_concentration.sum()], share_stat)

print("\nMedians over drugs (E13, E10)")
D = pd.read_csv("e13_imported.csv")
u = D[D.state == "unidentified"]
med = lambda col: (lambda g: float(np.median([x for x in g])))
boot("published IC50 vs GS, unidentified (median rho)", list(u["GDSC IC50 (pooled, extrapolated)"].dropna()), lambda g: float(np.median(g)))
boot("observed Emax vs GS, unidentified (median rho)", list(u["observed Emax"].dropna()), lambda g: float(np.median(g)))
pair = list((u["GDSC IC50 (pooled, extrapolated)"] - u[[c for c in u.columns if c.startswith("unpooled")][0]]).dropna()) \
    if any(c.startswith("unpooled") for c in u.columns) else None
if pair:
    boot("pooled minus unpooled extrapolation (median diff)", pair, lambda g: float(np.median(g)))
T = pd.read_csv("e10_targets.csv")
boot("VIAB@REF minus GDSC IC50 target, potency (median diff)", list((T.pot_VIAB_REF - T.pot_GDSC_LIC).dropna()),
     lambda g: float(np.median(g)))

print("\nWhat the pooled metric is made of (E7, gradient boosting, random pairs)")
c = pd.read_parquet("classified.parquet")
X0 = pd.read_parquet("features.parquet"); P = pd.read_parquet("expr_pcs.parquet")
keep = X0.join(P, how="inner").index
c = c[c.SANGER_MODEL_ID.isin(keep)].reset_index(drop=True)
# primary (Hill-sigma) states, as in the released table and the corrected E7 (docs/14, 2026-11-19)
c = c.merge(R[["SANGER_MODEL_ID", "DRUG_ID", "ic50_is_concentration"]], on=["SANGER_MODEL_ID", "DRUG_ID"], how="left")
y = (c.LN_IC50 / np.log(10)).to_numpy(); idn = c.ic50_is_concentration.fillna(False).to_numpy(bool)
for split in ("random_pairs", "held-out_cell_lines"):
    p = np.load(f"e7_pred_{split}_GBM.npy")
    e = y - p
    df = pd.DataFrame({"d": c.DRUG_ID.to_numpy(), "i": idn, "y": y, "e": e})
    df["ys"] = df.groupby(["d", "i"]).y.transform("mean"); df["es"] = df.groupby(["d", "i"]).e.transform("mean")
    df["yd"] = df.groupby("d").y.transform("mean"); df["ed"] = df.groupby("d").e.transform("mean")
    df["flag"] = (df.ys - df.yd) ** 2 - (df.es - df.ed) ** 2
    df["w"] = (df.y - df.ys) ** 2 - (df.e - df.es) ** 2
    g = df.groupby("d").agg(n=("y", "size"), ym=("y", "mean"), em=("e", "mean"), flag=("flag", "sum"))
    g["pot"] = df[df.i].groupby("d").w.sum().reindex(g.index).fillna(0)
    g["tail"] = df[~df.i].groupby("d").w.sum().reindex(g.index).fillna(0)
    G = g.to_numpy()                          # columns: n, ym, em, flag, pot, tail

    def shares(rowsel):
        a = np.array(rowsel)
        n, ym, em = a[:, 0], a[:, 1], a[:, 2]
        ybar, ebar = (n * ym).sum() / n.sum(), (n * em).sum() / n.sum()
        between = (n * (ym - ybar) ** 2).sum() - (n * (em - ebar) ** 2).sum()
        tot = between + a[:, 3].sum() + a[:, 4].sum() + a[:, 5].sum()
        return between / tot, a[:, 4].sum() / tot

    gl = list(G)
    boot(f"E7 {split}: between-drug share of explained variance", gl, lambda s: shares(s)[0])
    boot(f"E7 {split}: potency share of explained variance", gl, lambda s: shares(s)[1])

pd.DataFrame(rows).to_csv("e18_uncertainty.csv", index=False)
print("\nwrote e18_uncertainty.csv")
