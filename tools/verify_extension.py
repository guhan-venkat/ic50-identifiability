"""Recompute the manuscript's extension numbers (docs/14, docs/15) from saved outputs.
Companion to verify_claims.py, which covers docs/01 to docs/11. Run from data/work/.
"""
import numpy as np
import pandas as pd

ok = 0
checks = []


def check(name, got, want, tol):
    global ok
    good = abs(got - want) <= tol
    ok += good
    checks.append(good)
    print(f"  [{'OK ' if good else 'BAD'}] {name:<62} got {got:>10.4g}   paper {want:>10.4g}")


F = pd.read_parquet("e1_fits.parquet", columns=["dataset", "state", "minviab"])
print("E1 nine screens")
check("curves", len(F), 1726445, 0)
check("unidentified, all screens", (F.state != "POINT").mean(), 0.540, 0.0005)
check("model-free, all screens", (F.minviab > 0.5).mean(), 0.481, 0.0005)
for ds, want in [("GDSC2", .739), ("GDSC1", .664), ("CCLE", .566), ("gCSI", .555), ("CTRPv2", .538),
                 ("PRISM", .422), ("GRAY", .402), ("UHNBreast", .307), ("FIMM", .587)]:
    check(f"unidentified {ds}", (F[F.dataset == ds].state != "POINT").mean(), want, 0.0005)

print("E7 metric decomposition")
E7 = pd.read_csv("e7_metric_decomposition.csv")
g = lambda s, p: E7[(E7.split == s) & (E7.predictor == p)].iloc[0]
check("drug mean pooled r", g("random pairs", "DRUG").pooled_r, 0.844, 0.0005)
check("GBM random pooled r", g("random pairs", "GBM").pooled_r, 0.927, 0.0005)
check("GBM random between-drug share", g("random pairs", "GBM").share_between_drug, 0.829, 0.0005)
check("GBM random potency share (primary states)", g("random pairs", "GBM").share_potency_identified, 0.009, 0.0005)
check("GBM random flag share (primary)", g("random pairs", "GBM").share_flag, 0.094, 0.0005)

print("E4 capping")
Nc = pd.read_csv("e4_ccle_null.csv"); Ng = pd.read_csv("e4_gdsc2_null.csv")
check("CCLE capped t-test FPR", (Nc.t_CAP.dropna() < 0.05).mean(), 0.184, 0.0005)
check("CCLE capped Mann-Whitney FPR", (Nc.u_CAP.dropna() < 0.05).mean(), 0.045, 0.0005)
check("GDSC2 capped t-test FPR", (Ng.t_CAP.dropna() < 0.05).mean(), 0.200, 0.0005)

print("E16 PRISM conventions")
Np = pd.read_csv("e16_prism_null.csv"); Op = pd.read_csv("e16_prism_real.csv")
check("PRISM capped t-test FPR", (Np.t_CAP < 0.05).mean(), 0.125, 0.0005)
check("PRISM capped Mann-Whitney FPR", (Np.u_CAP < 0.05).mean(), 0.049, 0.0005)
check("PRISM dropped t-test FPR", (Np.t_DROP < 0.05).mean(), 0.053, 0.0005)
check("PRISM dropped Mann-Whitney FPR", (Np.u_DROP < 0.05).mean(), 0.040, 0.0005)
check("PRISM AAC t-test FPR", (Np.t_BOUNDED < 0.05).mean(), 0.097, 0.0005)
check("PRISM real MW hits, DROP", (Op.qu_DROP < 0.05).sum(), 103, 0)
check("PRISM real MW hits, AAC", (Op.qu_BOUNDED < 0.05).sum(), 158, 0)

print("E6 growth")
E6 = pd.read_csv("e6_growth_rate.csv")
check("drugs where slower -> less identified", (E6.r_ident < 0).mean(), 0.89, 0.005)
check("drugs q<0.05", (E6.q_ident < 0.05).sum(), 66, 0)

print("E10 targets")
T = pd.read_csv("e10_targets.csv")
check("VIAB@REF potency", T.pot_VIAB_REF.median(), 0.351, 0.0005)
check("GDSC IC50 potency", T.pot_GDSC_LIC.median(), 0.343, 0.0005)

print("E13 imported information")
D = pd.read_csv("e13_imported.csv")
u = D[D.state == "unidentified"]
check("pooled IC50 vs GS, unidentified", u["GDSC IC50 (pooled, extrapolated)"].median(), 0.569, 0.0005)
check("Emax vs GS, unidentified", u["observed Emax"].median(), 0.220, 0.0005)
O = pd.read_csv("e13_replication.csv")
check("GDSC1-GDSC2 tail replication", O.ic50.median(), 0.265, 0.0005)
check("... after GS", O.ic50_given_gs.median(), 0.144, 0.0005)
B = pd.read_csv("e13b_biomarkers_gs.csv")
check("IC50 associations raw", (B.q_ic50_raw < 0.05).sum(), 766, 0)
check("IC50 associations adjusted", (B.q_ic50_adj < 0.05).sum(), 265, 0)

print("P5 Liston")
L = pd.read_parquet("p5_liston.parquet")
R = pd.read_parquet("GDSC2_rescored.parquet", columns=["SANGER_MODEL_ID", "DRUG_ID", "ic50_is_concentration"])
L = L.merge(R, on=["SANGER_MODEL_ID", "DRUG_ID"])
check("above Cmax, unidentified", L[~L.ic50_is_concentration].above.mean(), 0.840, 0.0005)
check("above Cmax, identified", L[L.ic50_is_concentration].above.mean(), 0.251, 0.0005)

print("E17 published architectures (primary states)")
X17 = pd.read_csv("e17_results_primary.csv")
x = lambda sp, p: X17[(X17.split == sp) & (X17.predictor == p)].iloc[0]
check("GraphDRP random pooled r", x("random", "GraphDRP").pooled_r, 0.937, 0.0005)
check("tCNNS random pooled r (after 4 restarts)", x("random", "tCNNS").pooled_r, 0.926, 0.0005)
check("tCNNS random potency share", x("random", "tCNNS").share_potency_identified, 0.008, 0.0005)
check("tCNNS random between-drug share", x("random", "tCNNS").share_between_drug, 0.824, 0.0005)
check("GraphDRP random between-drug share", x("random", "GraphDRP").share_between_drug, 0.805, 0.0005)
check("GraphDRP random potency share", x("random", "GraphDRP").share_potency_identified, 0.010, 0.0005)
check("DeepCDR random pooled r", x("random", "DeepCDR").pooled_r, 0.928, 0.0005)
check("DeepCDR random between-drug share", x("random", "DeepCDR").share_between_drug, 0.825, 0.0005)
check("DeepCDR random potency share", x("random", "DeepCDR").share_potency_identified, 0.005, 0.0005)
check("GraphDRP held-out lines pooled r", x("cells", "GraphDRP").pooled_r, 0.844, 0.0005)
check("DeepCDR held-out drugs potency", x("drugs", "DeepCDR").potency_rho, 0.337, 0.0005)
check("training-only GS held-out drugs potency", x("drugs", "GS").potency_rho, 0.299, 0.0005)
check("GraphDRP random potency", x("random", "GraphDRP").potency_rho, 0.494, 0.0005)
check("training-only GS random potency", x("random", "GS").potency_rho, 0.301, 0.0005)

print("E18 intervals / E19 threshold")
U = pd.read_csv("e18_uncertainty.csv").set_index("statistic")
check("CI lo, all nine screens", U.loc["unidentified share, all nine screens", "ci_lo"], 0.526, 0.001)
check("CI hi, all nine screens", U.loc["unidentified share, all nine screens", "ci_hi"], 0.555, 0.001)
check("CI lo, CCLE capped t FPR", U.loc["FPR CCLE capped, Welch t", "ci_lo"], 0.136, 0.001)
check("E7 potency share CI hi (primary)", U.loc["E7 random_pairs: potency share of explained variance", "ci_hi"], 0.012, 0.0005)
T19 = pd.read_csv("e19_threshold.csv")
check("unidentified at 90% threshold", T19.unidentified.iloc[0], 0.767, 0.0005)
check("unidentified at 99% threshold", T19.unidentified.iloc[3], 0.792, 0.0005)
check("lower-bound-only at any threshold", T19.lower_only.sum(), 0, 0)

print("E20 fixed lower plateau / E21 replicate calibration")
F20 = pd.read_csv("e20_fixed_plateau.csv").set_index("statistic").value
check("full kill: share in range", F20["full kill: share in range"], 0.217, 0.0005)
check("unidentified: cannot exclude IC50 above top dose under full kill",
      F20["unidentified: full kill cannot exclude IC50 above top dose (straddling or above)"], 0.985, 0.0005)
check("unidentified: full kill rejected (D > 3.84)", F20["unidentified: full kill rejected, D > 3.84"], 0.142, 0.0005)
P20 = pd.read_csv("e20b_posthoc.csv").set_index("statistic").value
check("censored unidentified: no upper limit, h >= 0.3", P20["no upper limit on the grid, h >= 0.3"], 0.471, 0.0005)
check("bounded under both floors: median shift", P20["bounded under both: median shift (h >= 0.3 minus h >= 1.0)"], 1.339, 0.0005)
C21 = pd.read_csv("e21_calibration.csv")
check("plate state agreement, real", C21.state_agreement.iloc[0], 0.904, 0.0005)
check("plate state agreement, simulated", C21.state_agreement.iloc[1], 0.941, 0.0005)
check("robust SD of z, real", C21.z_robust_sd.iloc[0], 1.370, 0.0005)
check("robust SD of z, simulated", C21.z_robust_sd.iloc[1], 0.924, 0.0005)
check("pairs on two plates", C21.pairs.iloc[0], 53262, 0)
S21 = pd.read_csv("e21b_sigma_inflation.csv").set_index("statistic").value
check("unidentified share, sigma x 1.48", S21["unidentified share, inflated sigma"], 0.800, 0.0005)

print("E22 other screens / E23 censored concordance")
D22 = pd.read_csv("e22_decomposition.csv").set_index(["screen", "split", "predictor"])
check("GDSC1 drug-only pooled r", D22.loc[("GDSC1", "random pairs", "DRUG"), "pooled_r"], 0.851, 0.0005)
check("GDSC1 GBM potency share", D22.loc[("GDSC1", "random pairs", "GBM"), "share_potency_identified"], 0.013, 0.0005)
check("CTRPv2 GBM between-drug share", D22.loc[("CTRPv2", "random pairs", "GBM"), "share_between_drug"], 0.803, 0.0005)
check("CTRPv2 GBM potency share", D22.loc[("CTRPv2", "random pairs", "GBM"), "share_potency_identified"], 0.089, 0.0005)
check("GDSC1 held-out cells GBM potency", D22.loc[("GDSC1", "held-out cell lines", "GBM"), "potency_rho_identified"], 0.214, 0.0005)
check("CTRPv2 held-out cells GBM potency", D22.loc[("CTRPv2", "held-out cell lines", "GBM"), "potency_rho_identified"], 0.315, 0.0005)
E23 = pd.read_csv("e23_concordance.csv")
c23 = lambda src, sp, m: E23[(E23.source == src) & (E23.split == sp) & (E23.predictor == m)].C_median.iloc[0]
check("C, ridge, held-out cells", c23("GDSC2", "cells", "RIDGE"), 0.745, 0.0005)
check("C, GraphDRP, random", c23("GDSC2", "random", "GraphDRP"), 0.859, 0.0005)
check("C, DeepCDR, held-out cells", c23("GDSC2", "cells", "DeepCDR"), 0.690, 0.0005)
check("C, replicate reference", c23("GDSC2 plate replicates", "replicate", "plate A mean viability"), 0.844, 0.0005)

print(f"\nverified {ok} / {len(checks)}")
