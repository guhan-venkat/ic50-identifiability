"""Recompute every quantitative claim in paper/manuscript.tex and paper/methods.tex that
verify_claims.py (docs/01-12) and verify_extension.py (docs/13-16) do not already check.

Run from data/work/ (light CPU; the raw-well section reads GDSC2_raw.csv.zip and GDSC2.xlsx once,
about two minutes; pass --no-raw to skip it):
  uv run --with pandas --with numpy --with pyarrow --with scipy --with scikit-learn --with openpyxl \
      python ../../tools/verify_manuscript.py

Each check names its location (L = paper/manuscript.tex line, M = paper/methods.tex line) and the
sentence fragment it supports, and uses a tolerance matching the precision quoted in the paper.
Every number is recomputed the way the producing script computed it (named in each section).
[inf] lines are context (an alternative drug set, the other sigma model); they are not scored.
"""
import functools
import re
import sys
import traceback
import warnings
import zipfile

import numpy as np
import pandas as pd
from scipy import stats as st

warnings.filterwarnings("ignore")
NORM = lambda s: re.sub(r"[^A-Z0-9]", "", str(s).upper())
OK, BAD, ERR, NR = [], [], [], []


def chk(loc, frag, got, want, tol):
    got = float(got)
    good = bool(np.isfinite(got)) and abs(got - want) <= tol + 1e-12
    (OK if good else BAD).append((loc, frag, got, want))
    print(f"  [{'OK ' if good else 'BAD'}] {loc:<5} {frag:<66} got {got:>11.5g}  paper {want:>11.5g}")


def chk_fmt(loc, frag, got, quoted, fmt):
    """For values quoted in scientific notation: the recomputed value, printed at the paper's
    precision, must equal the quoted string."""
    s = format(float(got), fmt)
    good = s == quoted
    (OK if good else BAD).append((loc, frag, float(got), quoted))
    print(f"  [{'OK ' if good else 'BAD'}] {loc:<5} {frag:<66} got {s:>11}  paper {quoted:>11}")


def chk_true(loc, frag, cond, detail=""):
    (OK if cond else BAD).append((loc, frag, detail, "true"))
    print(f"  [{'OK ' if cond else 'BAD'}] {loc:<5} {frag:<66} {detail}")


def info(msg):
    print(f"  [inf] {msg}")


def notrec(loc, frag, why):
    NR.append((loc, frag, why))
    print(f"  [N/R] {loc:<5} {frag:<66} {why}")


# ------------------------------------------------------------------ cached inputs
@functools.lru_cache(None)
def RS():
    return pd.read_parquet("GDSC2_rescored.parquet")


@functools.lru_cache(None)
def CLS():
    return pd.read_parquet("classified.parquet")


@functools.lru_cache(None)
def E1():
    return pd.read_parquet("e1_fits.parquet", columns=["dataset", "compound_id", "state", "minviab",
                                                         "max_conc", "npts"])


@functools.lru_cache(None)
def FEATS():
    X0 = pd.read_parquet("features.parquet"); P = pd.read_parquet("expr_pcs.parquet")
    mutcols = [c for c in X0.columns if c.startswith("mut_")]
    tis = [c for c in X0.columns if c.startswith(("tis_", "ct_"))]
    top40 = X0[mutcols].sum().sort_values(ascending=False).head(40).index.tolist()
    X = X0[tis + top40 + ["msi", "mutational_burden", "ploidy"]].join(P, how="inner")
    return X0, X, tis, top40


@functools.lru_cache(None)
def DRV():
    drv = pd.read_parquet("drivers.parquet")
    cnt = drv.gene_symbol.value_counts()
    genes = cnt[cnt >= 15].index.tolist()
    return drv, genes


@functools.lru_cache(None)
def GCSI():
    return pd.read_csv("ext/OUTPUT/gCSI_GRmetrics_v1.3.tsv", sep="\t")


@functools.lru_cache(None)
def MODELS():
    m = pd.read_csv("model_list.csv.gz")
    m["k"] = m.model_name.map(NORM)
    return m


@functools.lru_cache(None)
def FIG5():
    """Fig. 5d common drug set, exactly as tools/paper_figures.py fig5() builds it."""
    E8 = pd.read_csv("e8_multitask_net.csv"); E11 = pd.read_csv("e11_general_sensitivity.csv")
    MS = pd.read_csv("models_strong.csv")
    name = RS().drop_duplicates("DRUG_ID").set_index("DRUG_ID").DRUG_NAME
    e8 = E8[E8.split == "cells"].copy(); e8["drug"] = e8.drug.map(name)
    e8 = e8.drop_duplicates("drug").set_index("drug")
    e8d = E8[E8.split == "drugs"].copy(); e8d["drug"] = e8d.drug.map(name)
    e8d = e8d.drop_duplicates("drug").set_index("drug")
    e11 = E11.drop_duplicates("drug").set_index("drug"); ms = MS.drop_duplicates("drug").set_index("drug")
    common = e8.index.intersection(e11.index).intersection(ms.index)
    e17 = pd.read_csv("e17_perdrug_primary.csv"); e17 = e17[e17.split == "cells"].copy()
    e17["drug"] = e17.drug.map(name)
    pv = e17.pivot_table(index="drug", columns="predictor", values="pot")
    common = common.intersection(pv.index)
    return E8, E11, MS, e8, e8d, e11, ms, common, pv


@functools.lru_cache(None)
def P5():
    L = pd.read_parquet("p5_liston.parquet")
    R = RS()[["SANGER_MODEL_ID", "DRUG_ID", "gdsc_ic50_uM", "ic50_is_concentration"]]
    return L.merge(R, on=["SANGER_MODEL_ID", "DRUG_ID"])


@functools.lru_cache(None)
def GS_LINES():
    """General-sensitivity score per line (mean within-drug percentile rank of the published IC50
    over all drugs, as in e11/e13) with TCGA type and gCSI log2 doubling time (as e6 matches it)."""
    R = RS().copy()
    R["rk"] = R.groupby("DRUG_ID").gdsc_ic50_uM.rank(pct=True)
    gs = R.pivot_table(index="SANGER_MODEL_ID", columns="DRUG_ID", values="rk").mean(axis=1)
    lin = R.drop_duplicates("SANGER_MODEL_ID").set_index("SANGER_MODEL_ID")
    tc = lin.TCGA_DESC.reindex(gs.index).fillna("UNCLASSIFIED")
    dt = GCSI().groupby("Norm_CellLineName").doublingtime.median()
    ldt = np.log2(gs.index.to_series().map(MODELS().set_index("model_id").k).map(dt))
    return gs, tc, ldt


def r2(y, Z):
    Z = np.column_stack([np.ones(len(y)), Z])
    b, *_ = np.linalg.lstsq(Z, y, rcond=None)
    e = y - Z @ b
    return 1 - (e ** 2).sum() / ((y - y.mean()) ** 2).sum()


def bh(p):
    return st.false_discovery_control(np.asarray(p, float))


SECTIONS = []


def section(title):
    def deco(fn):
        SECTIONS.append((title, fn))
        return fn
    return deco


# ================================================================== ABSTRACT
@section("Abstract (manuscript L35-56)")
def abstract():
    F = E1()
    un = F.groupby("dataset").state.apply(lambda s: (s != "POINT").mean())
    chk("L39", "'31% to 74% by screen' (lowest screen)", un.min(), 0.31, 0.005)
    chk("L39", "'31% to 74% by screen' (highest screen)", un.max(), 0.74, 0.005)
    labs = {"Sanger", "FIMM", "Broad", "Genentech", "OHSU/LBNL", "UHN"}
    info(f"L38 'nine public screens run by five laboratories': Table 1 names {len(labs)} institutions "
         f"({', '.join(sorted(labs))}; CCLE also lists Novartis)")
    D = pd.read_csv("e13_imported.csv"); u = D[D.state == "unidentified"]
    chk("L44", "'against 0.22 for anything measured on the curve' (unpooled fit)",
        u["unpooled extrapolated IC50"].median(), 0.22, 0.005)
    chk("L44", "'against 0.22 ...' (viability at the top dose)", u["viability at top dose"].median(), 0.22, 0.005)
    E7 = pd.read_csv("e7_metric_decomposition.csv")
    g = E7[(E7.split == "held-out cell lines") & (E7.predictor == "GBM")].iloc[0]
    X17 = pd.read_csv("e17_results_primary.csv")
    shares = [g.share_between_drug, E7[(E7.split == "random pairs") & (E7.predictor == "GBM")].iloc[0].share_between_drug] + \
        [X17[(X17.split == "random") & (X17.predictor == m)].iloc[0].share_between_drug for m in ("GraphDRP", "DeepCDR")]
    chk_true("L46", "abstract 'pooled correlation ... at least 80% drug identity' (GBM x2, GraphDRP, DeepCDR)",
             min(shares) >= 0.80, f"lowest {min(shares):.3f}")
    O = pd.read_csv("e16_prism_real.csv"); hit = O[O.qu_BOUNDED < 0.05]
    lost_res = 1 - (hit[~hit.mut_more_sensitive.astype(bool)].qu_DROP < 0.05).mean()
    lost_sen = 1 - (hit[hit.mut_more_sensitive.astype(bool)].qu_DROP < 0.05).mean()
    chk("L52", "'loses resistance markers nearly twice as often' (loss ratio, 1.7-2.0)",
        lost_res / lost_sen, 1.85, 0.15)
    B = pd.read_csv("e13b_biomarkers_gs.csv")
    chk("L52", "'removes two thirds of the associations' (1 - 265/766)",
        1 - (B.q_ic50_adj < 0.05).sum() / (B.q_ic50_raw < 0.05).sum(), 2 / 3, 0.02)


# ================================================================== RESULTS 1
@section("Results: a seven-dose curve identifies the IC50 or leaves it unbounded (L95-135)")
def results1():
    R = RS()
    hs = pd.read_parquet("hillfit_hs.parquet", columns=["SANGER_MODEL_ID", "DRUG_ID"])
    chk("L95", "'all 242,190 GDSC2 curves' (Hill-sigma refit rows)", len(hs), 242190, 0)
    cur = pd.read_parquet("curves.parquet", columns=["SANGER_MODEL_ID", "DRUG_ID"])
    chk("L95", "'242,190 curves' (distinct pairs in curves.parquet)",
        len(cur.drop_duplicates()), 242190, 0)
    C = CLS()[["SANGER_MODEL_ID", "DRUG_ID", "LN_IC50"]]
    pt = R[R.ic50_is_concentration].merge(C, on=["SANGER_MODEL_ID", "DRUG_ID"])
    mine = 0.5 * (pt.ic50_log10_lo + pt.ic50_log10_hi)
    chk("L104", "'reproduces GDSC's IC50 (r = 0.977)' (Hill-sigma POINT)",
        np.corrcoef(mine, pt.LN_IC50 / np.log(10))[0, 1], 0.977, 0.0005)
    pt_ = R[R.state == "POINT"]
    chk("L107", "'a 1.55-fold range' (10^median CI width)", 10 ** pt_.ic50_ci_width_log10.median(), 1.55, 0.005)
    byname = R.groupby("DRUG_NAME").ic50_is_concentration.mean()
    chk("L107", "'Only 38 of 285 drugs' (drug names)", len(byname), 285, 0)
    chk("L107", "'Only 47 of 285 drugs have an identified IC50 in >= half'", (byname >= 0.5).sum(), 47, 0)
    lin = CLS().groupby("DRUG_NAME").state.apply(lambda s: (s == "POINT").mean())
    info(f"  same count under the superseded linear-sigma states (classified.parquet): {(lin >= 0.5).sum()} of {len(lin)}; "
         f"Hill-sigma by DRUG_ID (Fig. 1c): {(R.groupby('DRUG_ID').ic50_is_concentration.mean() >= 0.5).sum()} of "
         f"{R.DRUG_ID.nunique()}")
    chk("L132", "Fig. 1c: '294 GDSC2 drug entries'", R.DRUG_ID.nunique(), 294, 0)
    S = pd.read_parquet("e12_sim.parquet")
    pt = S.state == "POINT"
    inr = S.true_exists & (S.true_lic <= S.log_maxconc)
    chk("L115", "'I simulated 20,000 curves'", len(S), 20000, 0)
    chk("L116", "'inside the tested range were called identified 89.2%'", pt[inr].mean(), 0.892, 0.0005)
    chk("L117", "'the 95% interval contained the true value in 92.7%'", S.covers[inr & pt].mean(), 0.927, 0.0005)
    chk("L118", "'no true IC50 were called identified 0.8%'", pt[~S.true_exists].mean(), 0.008, 0.0005)
    chk("L118", "'so 2.2% of identified calls were false'", (~S.true_exists & pt).sum() / pt.sum(), 0.022, 0.0005)
    chk("L119", "'The simulated unidentified share, 76.7%'", (S.state == "UNINFORMATIVE").mean(), 0.767, 0.0005)
    chk("L118", "simulation: LOWER never produced", (S.state == "LOWER").sum(), 0, 0)


# ================================================================== RESULTS 2 + TABLE 1
@section("Results: nine screens, Table 1, Fig. 2 (L139-195)")
def results2():
    F = E1()
    hs = pd.read_parquet("hillfit_hs.parquet", columns=["npts", "maxconc", "minconc"])
    chk("L139", "'A seven-dose design' (GDSC2 median points per curve)", hs.npts.median(), 7, 0)
    chk("L139", "'... with a 1,000-fold range' (median max/min concentration)", (hs.maxconc / hs.minconc).median(), 1000, 50)
    chk("L140", "'eight further screens' (datasets other than GDSC2 in e1_fits)",
        F.dataset[F.dataset != "GDSC2"].nunique(), 8, 0)
    info("  Table 1/Fig. 2 also include GDSC2 as processed by PharmacoDB (9 screens); Methods M8 says "
         "'nine further screens'")
    T1 = {"GDSC2": (210361, 7, 10, 69.3), "GDSC1": (368495, 9, 10, 61.3), "FIMM": (2561, 5, 10, 53.7),
          "CCLE": (11589, 8, 8, 52.5), "gCSI": (16688, 9, 10, 51.3), "CTRPv2": (379533, 16, 66, 45.8),
          "PRISM": (726814, 8, 10, 36.5), "GRAY": (9756, 9, 66.7, 32.9), "UHNBreast": (648, 9, 30, 25.2)}
    S = F.groupby("dataset").agg(n=("state", "size"), mf=("minviab", lambda x: (x > 0.5).mean()),
                                 top=("max_conc", "median"), pts=("npts", "median"),
                                 low=("state", lambda x: (x == "LOWER").sum()))
    for ds, (n, d, top, mf) in T1.items():
        r = S.loc[ds]
        chk("T1", f"Table 1 {ds}: curves", r.n, n, 0)
        chk("T1", f"Table 1 {ds}: doses (median)", r.pts, d, 0)
        dec = len(str(top).split(".")[1]) if "." in str(top) else 0
        chk("T1", f"Table 1 {ds}: top dose uM (median)", r.top, top, 0.5 * 10 ** -dec)
        chk("T1", f"Table 1 {ds}: model-free %", 100 * (r.mf), mf, 0.05)
    chk("L147", "'A lower-bound-only state occurred for 6 of the 1,726,445 curves'", S.low.sum(), 6, 0)
    un = F.groupby("dataset").state.apply(lambda x: (x != "POINT").mean())
    chk("S505", "Supp. E1a 'Failed for PRISM (42%)' (PRISM share unidentified)", un["PRISM"], 0.42, 0.005)
    chk("S505", "Supp. E1a 'held in the other four' (CCLE, CTRPv2, gCSI, GDSC1 above half)",
        sum(un[d] > 0.5 for d in ("CCLE", "CTRPv2", "gCSI", "GDSC1")), 4, 0)
    info(f"  LOWER by screen: {S.low[S.low > 0].to_dict()} (e1.log rounds these to 0.0%)")
    # E1c: the same compounds (paper_figures.fig2 panel b)
    big = ["GDSC2", "GDSC1", "CTRPv2", "CCLE", "gCSI", "PRISM"]
    G = F[F.dataset.isin(big)]
    ids = G.groupby("compound_id").dataset.nunique()
    G = G[G.compound_id.isin(ids[ids >= 5].index)]
    T = G.groupby("dataset").agg(un=("state", lambda x: (x != "POINT").mean()), top=("max_conc", "median"))
    chk("L149", "'the 22 compounds screened in at least five of the large screens'", (ids >= 5).sum(), 22, 0)
    chk("L150", "'from 37% in PRISM'", T.loc["PRISM", "un"], 0.37, 0.005)
    chk("L150", "'39% in CTRPv2'", T.loc["CTRPv2", "un"], 0.39, 0.005)
    chk("L151", "'to 73% in GDSC2'", T.loc["GDSC2", "un"], 0.73, 0.005)
    chk("L40", "abstract '37% to 73% for the same 22 drugs' (min / max)", T.un.min(), 0.37, 0.005)
    chk("L40", "abstract '37% to 73% ...' (max)", T.un.max(), 0.73, 0.005)
    info(f"  Spearman(median top conc, unidentified) over the six screens: "
         f"{st.spearmanr(T.top, T.un).statistic:+.2f} (PRISM is the outlier: 10 uM, 37%)")
    # E9 (e2_crosslab.py / e2b_neither_stratum.py / paper_figures.fig2 panel c)
    E = pd.read_csv("e9_higher_dose.csv").dropna()
    E = E[(E.n_higher >= 100) & (E.n_similar >= 100)]
    Enp = E[(E.unidentified_in != "PRISM") & (E.other != "PRISM")]
    w = lambda d, c, n: (d[c] * d[n]).sum() / d[n].sum()
    chk("L153", "'the second screen identified an IC50 in 40.7%' (E9, PRISM excluded)",
        w(Enp, "ident_when_other_higher", "n_higher"), 0.407, 0.0005)
    chk("L154", "'against 15.0% when ... a similar top concentration'",
        w(Enp, "ident_when_other_similar", "n_similar"), 0.150, 0.0005)
    Q = pd.read_csv("e14_rescue.csv")
    chk("L152", "'For 66,151 curves unidentified in one screen ...' (e14 rescue set)", len(Q), 66151, 0)
    chk("L152", "'For 63,392 curves unidentified in one screen ...' (E9 set behind the 40.7%)",
        Enp.n_higher.sum(), 63392, 0)
    info(f"  the 40.7% comes from E9's {int(Enp.n_higher.sum()):,} pair-level curves over {len(Enp)} screen pairs; "
         f"the 66,151-curve set (E14) gives {100*Q.y.mean():.1f}%")
    Q["bin"] = pd.cut(Q.viab_at_max, [-1, 0.6, 0.7, 0.8, 0.9, 1.0, 5])
    rr = Q.groupby("bin", observed=True).y.mean()
    chk_true("L155", "'curves already bending at the top dose were rescued most often'",
             rr.idxmax() == rr.index[0], f"bin <=0.6: {rr.iloc[0]:.3f}, >1.0: {rr.iloc[-1]:.3f}")
    g = GCSI()
    top = 10 ** g.maxlog10Concentration                      # GR50 and top dose both in molar
    chk("L157", "'GR50 is infinite or above the top concentration for 42.4%' (gCSI)",
        ((g.GR50 == np.inf) | (g.GR50 > top)).mean(), 0.424, 0.0005)


# ================================================================== RESULTS 3
@section("Results: identification is biological (L199-236)")
def results3():
    p2 = pd.read_csv("p2_results.csv")
    chk("L200", "'181 of 188 partially identified drugs'", (p2.q < 0.05).sum(), 181, 0)
    R = RS()
    s = R[(R.DRUG_NAME == "ABT737") & (R.TCGA_DESC != "UNCLASSIFIED")]
    t = s.groupby("TCGA_DESC").agg(n=("state", "size"), f=("ic50_is_concentration", "mean"))
    t = t[t.n >= 10]
    chk_true("L203", "ABT737 identifies an IC50 in most AML (LAML) and ALL lines",
             (t.loc["LAML", "f"] > 0.5) and (t.loc["ALL", "f"] > 0.5),
             f"LAML {t.loc['LAML','f']:.2f}, ALL {t.loc['ALL','f']:.2f}")
    blood = {"LAML", "ALL", "CLL", "LCML", "DLBC", "MM", "LYMPHOMA"}
    solid = t[~t.index.isin(blood)]
    info(f"  ABT737 'in few solid tumours': solid types with >50% identified: "
         f"{', '.join(f'{k} {v:.0%}' for k, v in solid.f[solid.f > 0.5].sort_values(ascending=False).items())}")
    # ---- E5: CMH within cancer type (tools/e5_genotype_censoring.py, same seeds)
    E5 = pd.read_csv("e5_genotype_censoring.csv")
    chk("L208", "'16 against 1.7 at q<0.05' (observed)", (E5.q < 0.05).sum(), 16, 0)
    chk("M65", "'32,318 tests'", len(E5), 32318, 0)
    drv, genes = DRV()
    mut = pd.crosstab(drv.model_id, drv.gene_symbol).clip(upper=1).reindex(columns=genes, fill_value=0)
    Rr = R.copy(); Rr["ident"] = Rr.ic50_is_concentration.astype(int)
    lines = pd.Index(sorted(Rr.SANGER_MODEL_ID.unique()))
    M = mut.reindex(lines).fillna(0).to_numpy(np.float64)
    tis = Rr.drop_duplicates("SANGER_MODEL_ID").set_index("SANGER_MODEL_ID").reindex(lines)["TCGA_DESC"]
    tis = tis.fillna("UNCLASSIFIED").to_numpy()
    groups = [(s.ident.to_numpy(np.float64), lines.get_indexer(s.SANGER_MODEL_ID), len(s))
              for _, s in Rr.groupby("DRUG_ID")
              if len(s) >= 250 and 0.05 <= s.ident.mean() <= 0.95]

    def cmh_q(Mx):
        ps = []
        for y, idx, n_s in groups:
            X = Mx[idx]; strata = tis[idx]
            num = np.zeros(X.shape[1]); var = np.zeros(X.shape[1]); nmut = X.sum(0)
            for k in np.unique(strata):
                sel = strata == k; n = sel.sum()
                if n < 2:
                    continue
                yk, Xk = y[sel], X[sel]; n1 = yk.sum()
                if n1 == 0 or n1 == n:
                    continue
                m1 = Xk.sum(0); a = (Xk * yk[:, None]).sum(0)
                num += a - m1 * n1 / n
                var += m1 * (n - m1) * n1 * (n - n1) / (n * n * (n - 1))
            ok = (var > 0) & (nmut >= 10) & (nmut <= n_s - 10)
            ps.append(st.chi2.sf(num[ok] ** 2 / var[ok], 1))
        p = np.concatenate(ps)
        return len(p), (bh(p) < 0.05).sum()

    n_obs, h_obs = cmh_q(M)
    chk("L208", "CMH recomputed: observed hits (consistency with csv)", h_obs, 16, 0)
    rng = np.random.default_rng(20260923)
    nh = []
    for _ in range(3):
        Mp = M.copy()
        for k in np.unique(tis):
            ii = np.nonzero(tis == k)[0]
            Mp[ii] = M[rng.permutation(ii)]
        nh.append(cmh_q(Mp)[1])
    chk("L208", "'16 against 1.7' (null mean over 3 within-type permutations)", np.mean(nh), 1.7, 0.05)
    CANON = [("BRAF", ["Dabrafenib", "PLX-4720", "Trametinib", "Selumetinib", "PD0325901", "SB590885"]),
             ("EGFR", ["Afatinib", "Osimertinib", "Gefitinib", "Erlotinib", "Sapitinib"]), ("ERBB2", ["Lapatinib"]),
             ("PIK3CA", ["Pictilisib", "Taselisib", "Alpelisib", "Buparlisib", "GNE-317"]),
             ("NRAS", ["Trametinib", "Selumetinib", "PD0325901"]),
             ("KRAS", ["Trametinib", "Selumetinib", "PD0325901"]), ("TP53", ["Nutlin-3a (-)"])]
    rows = pd.concat([E5[(E5.gene == g_) & (E5.drug == d_)] for g_, dl in CANON for d_ in dl])
    right = ((rows.gene == "TP53") & (rows.or_mh < 1)) | ((rows.gene != "TP53") & (rows.or_mh > 1))
    chk("L208", "'all 22 canonical pairs I checked' (pairs tested)", len(rows), 22, 0)
    chk("L209", "'... point the expected way'", right.sum(), 22, 0)
    chk("S504", "Supp. E5 'only 3 reach q<0.05'", (rows.q < 0.05).sum(), 3, 0)
    chk_true("S504", "Supp. E5 'none for EGFR or ERBB2'",
             not ((rows.gene.isin(["EGFR", "ERBB2"])) & (rows.q < 0.05)).any(), "EGFR/ERBB2 pairs all q >= 0.05")
    nut = E5[(E5.gene == "TP53") & (E5.drug == "Nutlin-3a (-)")].or_mh.iloc[0]
    chk("L210", "'Nutlin-3a (odds ratio 0.014)'", nut, 0.014, 0.0005)
    ox = E5[(E5.gene == "TP53") & (E5.drug == "Oxaliplatin")].or_mh
    chk_true("L210", "'and of oxaliplatin' (TP53 OR < 1 for every oxaliplatin entry)", (ox < 1).all(),
             f"OR {', '.join(f'{v:.2f}' for v in ox)}; not among the 22 pairs of e5's canonical list")
    # ---- E5b: lineage-adjusted rank test (tools/e5b_lineage_adjusted.py, same seed)
    Rb = R.copy(); Rb["ident"] = Rb.ic50_is_concentration.astype(float)
    Rb["neg_lic"] = -np.log10(Rb.gdsc_ic50_uM)
    ENC = {"ident": "identification label", "emax_obs": "observed maximal effect",
           "neg_lic": "extrapolated IC50"}
    Mb = mut.reindex(lines).fillna(0).to_numpy(np.float64)

    def resid(A, Z):
        beta, *_ = np.linalg.lstsq(Z, A, rcond=None)
        return A - Z @ beta

    def run(Mx):
        out = {k: [] for k in ENC}
        for _, s in Rb.groupby("DRUG_ID"):
            f = s.ident.mean()
            if len(s) < 250 or f < 0.05 or f > 0.95:
                continue
            idx = lines.get_indexer(s.SANGER_MODEL_ID)
            X = Mx[idx]; nm = X.sum(0)
            keep = (nm >= 10) & (nm <= len(s) - 10)
            Z = pd.get_dummies(tis[idx]).to_numpy(np.float64)
            Xr = resid(X[:, keep], Z)
            for col in ENC:
                yr = resid(st.rankdata(s[col].to_numpy())[:, None], Z)[:, 0]
                num = Xr.T @ yr; den = np.sqrt((Xr ** 2).sum(0) * (yr ** 2).sum())
                r = np.where(den > 0, num / np.where(den > 0, den, 1), 0)
                dof = len(s) - Z.shape[1] - 1
                t_ = r * np.sqrt(dof / np.maximum(1 - r ** 2, 1e-12))
                out[col].append(2 * st.t.sf(np.abs(t_), dof))
        return {k: (bh(np.concatenate(v)) < 0.05).sum() for k, v in out.items()}

    rng = np.random.default_rng(11)
    obs = run(Mb)
    Mp = Mb.copy()
    for k in np.unique(tis):
        ii = np.nonzero(tis == k)[0]
        Mp[ii] = Mb[rng.permutation(ii)]
    nul = run(Mp)
    for col, want in (("ident", 33), ("emax_obs", 50), ("neg_lic", 92)):
        chk("L212", f"lineage-adjusted rank test: {ENC[col]} {want}", obs[col], want, 0)
    chk("L213", "'against at most one under the null'", max(nul.values()), 1, 1)
    # ---- E6: growth (tools/e6_growth_rate.py)
    E6 = pd.read_csv("e6_growth_rate.csv")
    gs, tc, ldt = GS_LINES()
    Rg = R.assign(ldt=np.log2(R.SANGER_MODEL_ID.map(MODELS().set_index("model_id").k)
                              .map(GCSI().groupby("Norm_CellLineName").doublingtime.median()))).dropna(subset=["ldt"])
    chk("L215", "'For 437 lines with doubling times from gCSI'", Rg.SANGER_MODEL_ID.nunique(), 437, 0)
    chk("L216", "'66 of 158 drugs' (drugs tested)", len(E6), 158, 0)
    chk("L217", "'none under the null'", (E6.q_null < 0.05).sum(), 0, 0)
    top = set(E6.sort_values("p_ident").head(12).drug)
    want = {"Vinorelbine", "Vinblastine", "Docetaxel", "BI-2536"}
    chk_true("L217", "'most strongly for ... vinorelbine, vinblastine, docetaxel, BI-2536'", want <= top,
             f"missing from the 12 strongest: {sorted(want - top)}")
    chk("L220", "'Doubling time alone reproduces 9% of ... cancer type' (median ratio)",
        (E6.r2_dt / E6.r2_tissue).median(), 0.09, 0.005)
    info(f"  ratio of medians instead: {E6.r2_dt.median():.3f} / {E6.r2_tissue.median():.3f} = "
         f"{E6.r2_dt.median() / E6.r2_tissue.median():.3f}")


# ================================================================== RESULTS 4
@section("Results: clinical exposure, borrowed information, biomarkers (L240-291)")
def results4():
    d = P5()
    chk("L240", "'For 53 approved drugs'", d.DRUG_NAME.nunique(), 53, 0)
    d["above"] = d.gdsc_ic50_uM > d.cmax_liston
    idn = d.ic50_is_concentration
    pdg = d.groupby("DRUG_NAME").apply(lambda s: pd.Series({
        "i": s[s.ic50_is_concentration].above.mean() if s.ic50_is_concentration.sum() >= 5 else np.nan,
        "u": s[~s.ic50_is_concentration].above.mean() if (~s.ic50_is_concentration).sum() >= 5 else np.nan})).dropna()
    info(f"  Fig. 4b drugs with >= 5 curves in each group: {len(pdg)}")
    chk("L243", "'the gap held in 96% of drugs'", (pdg.u > pdg.i).mean(), 0.96, 0.005)
    chk_fmt("L244", "'Wilcoxon P = 1.1e-8'", st.wilcoxon(pdg.u - pdg.i).pvalue, "1.1e-08", ".1e")
    f = d.dropna(subset=["cmax_free"]); f = f[f.cmax_free > 0]
    ab = f.gdsc_ic50_uM > f.cmax_free
    chk("L244", "'Against free concentrations ... 90.4%' (unidentified)", ab[~f.ic50_is_concentration].mean(), 0.904, 0.0005)
    chk("L244", "'... and 45.0%' (identified)", ab[f.ic50_is_concentration].mean(), 0.450, 0.0005)
    g = pd.read_csv("p5_liston_perdrug.csv")
    nev = g[g.ident < 0.05]
    chk("L245", "'the 16 drugs identified in fewer than 5% of curves'", len(nev), 16, 0)
    chk("L246", "'median published IC50 was 39 times the median peak' (median per-drug ratio)",
        (nev.med_ic50 / nev.cmax).median(), 39, 0.5)
    info(f"  median IC50 / median Cmax would be {nev.med_ic50.median() / nev.cmax.median():.0f}; the text quotes the median ratio")
    blind = set(g[(g.top_over_cmax < 1) & (g.ident < 0.05)].DRUG_NAME.str.lower())
    six = {"cyclophosphamide", "vismodegib", "dacarbazine", "erlotinib", "temozolomide", "rucaparib"}
    chk_true("L246", "'Six approved drugs (cyclophosphamide ... rucaparib)' screened below peak",
             blind == six, f"recomputed: {sorted(blind)}")
    # docs/05 effect-size agreement (tools/measure_disagree.py on biomarker2.csv)
    B2 = pd.read_csv("biomarker2.csv")
    z = {a: np.sign(B2[f"d_{a}"]) * st.norm.isf(np.clip(B2[f"p_{a}"].to_numpy(), 1e-300, 1) / 2)
         for a in ("LN_IC50", "AUC", "EMAXOBS")}
    chk("L251", "'Spearman 0.87 to 0.89' (IC50 vs AUC)", st.spearmanr(z["LN_IC50"], z["AUC"]).statistic, 0.87, 0.005)
    chk("L251", "'Spearman 0.87 to 0.89' (IC50 vs observed Emax)",
        st.spearmanr(z["LN_IC50"], z["EMAXOBS"]).statistic, 0.89, 0.005)
    nb, nf = 0, 0
    for b in ("AUC", "EMAXOBS"):
        both = (B2.p_LN_IC50 < 0.01) & (B2[f"p_{b}"] < 0.01)
        nb += both.sum(); nf += (np.sign(B2.loc[both, "d_LN_IC50"]) != np.sign(B2.loc[both, f"d_{b}"])).sum()
    chk("L251", "'2,265 jointly significant biomarker tests'", nb, 2265, 0)
    chk("L251", "'with no sign reversals'", nf, 0, 0)
    O = pd.read_csv("e13_replication.csv")
    chk("L254", "'better than their areas under the curve (0.184)'", O.auc.median(), 0.184, 0.0005)
    chk("L263", "'(0.184 to 0.180; Fig. 4d)'", O.auc_given_gs.median(), 0.180, 0.0005)
    chk("L288", "Fig. 4d 'median over 113 drugs'", len(O), 113, 0)
    D = pd.read_csv("e13_imported.csv"); u = D[D.state == "unidentified"]
    chk("L260", "'An extrapolation fitted to the same curve alone ... 0.221'", u["unpooled extrapolated IC50"].median(), 0.221, 0.0005)
    chk("L261", "'the viability at the top dose (0.217)'", u["viability at top dose"].median(), 0.217, 0.0005)
    dd = (u["GDSC IC50 (pooled, extrapolated)"] - u["unpooled extrapolated IC50"]).dropna()
    chk("L261", "'... in all 291 drugs' (unidentified drugs)", len(u), 291, 0)
    chk("L261", "'the published value is the more aligned in all 291' (vs unpooled)", (dd > 0).sum(), 291, 0)
    B = pd.read_csv("e13b_biomarkers_gs.csv")
    chk("L267", "'Across 58,410 drug and gene tests'", len(B), 58410, 0)
    chk("L268", "'... and the observed maximal effect 382'", (B.q_emax_raw < 0.05).sum(), 382, 0)
    chk("L270", "'265 and 202 remained' (Emax adjusted)", (B.q_emax_adj < 0.05).sum(), 202, 0)
    lost = B[(B.q_ic50_raw < 0.05) & (B.q_ic50_adj >= 0.05)].gene.value_counts()
    chk_true("L271", "'dominated by genes such as KRAS, CREBBP and MYC' (top 3 lost)",
             set(lost.index[:3]) == {"KRAS", "CREBBP", "MYC"}, f"top lost: {dict(lost.head(4))}")

    def canon(g_, dn):
        return B[(B.gene == g_) & (B.drug == dn)].sort_values("p_ic50_raw").iloc[0]
    for g_, dn, raw, adj in (("BRAF", "Dabrafenib", "2.9e-25", "1.1e-28"), ("PIK3CA", "Alpelisib", "2.1e-08", "9.6e-16"),
                             ("TP53", "Nutlin-3a (-)", "5.0e-50", "3.9e-59")):
        r = canon(g_, dn)
        chk_fmt("L272", f"{g_}/{dn.split(' ')[0]} q before adjustment", r.q_ic50_raw, raw, ".1e")
        chk_fmt("L273", f"{g_}/{dn.split(' ')[0]} q after adjustment", r.q_ic50_adj, adj, ".1e")
    CANON = [("BRAF", "Dabrafenib"), ("BRAF", "Trametinib"), ("BRAF", "PLX-4720"), ("EGFR", "Afatinib"),
             ("EGFR", "Gefitinib"), ("PIK3CA", "Alpelisib"), ("PIK3CA", "Pictilisib"), ("TP53", "Nutlin-3a (-)"),
             ("ERBB2", "Lapatinib"), ("KRAS", "Trametinib")]
    rows = [canon(g_, dn) for g_, dn in CANON if len(B[(B.gene == g_) & (B.drug == dn)])]
    stronger = sum(int(r.q_ic50_adj < r.q_ic50_raw) for r in rows)
    info(f"  canonical associations more significant after adjustment: {stronger} of {len(rows)} (text: 'the strongest')")
    info("  weaker by q: " + ", ".join(f"{r.gene}/{r.drug} {r.q_ic50_raw:.1e}->{r.q_ic50_adj:.1e}"
                                       for r in rows if r.q_ic50_adj >= r.q_ic50_raw))
    stronger_a = sum(int(abs(r.A_ic50_adj - 0.5) > abs(r.A_ic50_raw - 0.5)) for r in rows)
    chk("L272", "'the effect size of every canonical association grew' (|A-0.5|)", stronger_a, len(rows), 0)
    chk("L264", "'Roughly half of the tail information ... measured on other drugs' (1-0.144/0.265)",
        1 - O.ic50_given_gs.median() / O.ic50.median(), 0.5, 0.06)
    chk("L274", "'A bounded measure recovers half ... before adjustment' (382/766)",
        (B.q_emax_raw < 0.05).sum() / (B.q_ic50_raw < 0.05).sum(), 0.5, 0.02)
    chk("L275", "'... and three quarters after it' (202/265)",
        (B.q_emax_adj < 0.05).sum() / (B.q_ic50_adj < 0.05).sum(), 0.75, 0.02)


# ================================================================== RESULTS 5
@section("Results: what drug-response models learn (L295-342)")
def results5():
    X0, X, tis, top40 = FEATS()
    c = CLS()
    c = c[c.SANGER_MODEL_ID.isin(X.index)].reset_index(drop=True)
    y = (c.LN_IC50 / np.log(10)).to_numpy()

    def decomp(ident):
        sst = ((y - y.mean()) ** 2).sum()
        dm = pd.Series(y).groupby(c.DRUG_ID).transform("mean").to_numpy()
        sm = pd.Series(y).groupby([c.DRUG_ID, ident]).transform("mean").to_numpy()
        return [((dm - y.mean()) ** 2).sum() / sst, ((sm - dm) ** 2).sum() / sst,
                ((y - sm)[~ident] ** 2).sum() / sst, ((y - sm)[ident] ** 2).sum() / sst]

    hs = RS()[["SANGER_MODEL_ID", "DRUG_ID", "ic50_is_concentration"]]
    ih = c[["SANGER_MODEL_ID", "DRUG_ID"]].merge(hs, how="left").ic50_is_concentration.fillna(False).to_numpy(bool)
    v = decomp(ih)                     # primary (Hill-sigma) states, as everywhere in the paper
    for lab, got, want in zip(["between drugs", "identified vs unidentified within drug",
                               "among unidentified within drug", "among identified within drug (potency)"],
                              v, [0.713, 0.118, 0.137, 0.032]):
        chk("L297", f"variance of log10 IC50: {lab}", got, want, 0.0005)
    vh = decomp(ih)
    info(f"  e7 (and e8, models_strong, P3, P4) use the superseded LINEAR-sigma states of classified.parquet "
         f"({100*(c.state != 'POINT').mean():.1f}% unidentified on these {len(c):,} pairs); with the primary Hill-sigma "
         f"states the split is {', '.join(f'{100*x:.1f}%' for x in vh)}")
    E7 = pd.read_csv("e7_metric_decomposition.csv")
    g = lambda s, p: E7[(E7.split == s) & (E7.predictor == p)].iloc[0]
    chk("L300", "'adding a mean for each cell line ... gives 0.904'", g("random pairs", "ADD").pooled_r, 0.904, 0.0005)
    chk("L301", "'gradient boosting on 205 genomic and transcriptomic features'", X.shape[1], 205, 0)
    chk("L303", "'9.4% from separating identified from unidentified'", g("random pairs", "GBM").share_flag, 0.094, 0.0005)
    chk("L304", "'6.8% from the extrapolated tail'", g("random pairs", "GBM").share_tail_unidentified, 0.068, 0.0005)
    chk("L304", "'and 0.9% from potency'", g("random pairs", "GBM").share_potency_identified, 0.009, 0.0005)
    chk("L304", "'With held-out cell lines, the potency share is 0.2%'",
        g("held-out cell lines", "GBM").share_potency_identified, 0.002, 0.0005)
    U = pd.read_csv("e18_uncertainty.csv").set_index("statistic")
    ci = U.loc["E7 random_pairs: potency share of explained variance"]
    chk("L304", "'95% confidence interval 0.6% to 1.2%' (lo)", ci.ci_lo, 0.006, 0.0005)
    chk("L304", "'... to 1.2%' (hi)", ci.ci_hi, 0.012, 0.0005)
    P3, P3b = pd.read_csv("p3_results.csv"), pd.read_csv("p3b_results.csv")
    da = P3b.rho_all.median() - P3.rho_all.median(); dp = P3b.rho_point.median() - P3.rho_point.median()
    chk("L306", "'raises the correlation over all pairs by 0.110'", da, 0.110, 0.0005)
    chk("L307", "'but the correlation on identified curves by 0.058'", dp, 0.058, 0.0005)
    chk("L307", "'so about half of the gain is better detection' (0.40-0.60)", 1 - dp / da, 0.50, 0.10)
    info(f"  P3 medians: all pairs {P3.rho_all.median():.4f} -> {P3b.rho_all.median():.4f} (docs/04 wrote 0.418 -> 0.539); "
         f"identified {P3.rho_point.median():.4f} -> {P3b.rho_point.median():.4f}; {len(P3)} vs {len(P3b)} drugs")
    mm = P3.merge(P3b, on="drug", suffixes=("", "_b"))
    pa, pp = (mm.rho_all_b - mm.rho_all).median(), (mm.rho_point_b - mm.rho_point).median()
    info(f"  paired per-drug gains ({len(mm)} drugs): all pairs {pa:+.3f}, identified {pp:+.3f} "
         f"-> {100*(1 - pp/pa):.0f}% detection share (difference of medians gives 69%)")
    # Fig. 5d, the 133 common drugs (paper_figures.fig5)
    E8, E11, MS, e8, e8d, e11, ms, common, pv = FIG5()
    chk("L340", "Fig. 5d 'the 132 drugs on which every model was scored'", len(common), 132, 0)
    vals = {"ridge": (ms.loc[common, "pot_RIDGE"], 0.354, "L310"), "gbm": (ms.loc[common, "pot_GBM"], 0.342, "L311"),
            "mlp": (ms.loc[common, "pot_MLP"], 0.299, "L311"), "net": (e8.loc[common, "pot_NET-STD"], 0.326, "L313"),
            "netmt": (e8.loc[common, "pot_NET-MT"], 0.289, "L313")}
    labels = {"ridge": "per-drug ridge 0.354", "gbm": "gradient boosting 0.342", "mlp": "per-drug perceptron 0.299",
              "net": "pan-drug network 0.326 (same drugs)", "netmt": "multi-task potency head 0.289"}
    for k, (s, want, loc) in vals.items():
        chk(loc, labels[k], s.median(), want, 0.0005)
    info(f"  on each family's full drug set: ridge {MS.pot_RIDGE.median():.3f} / GB {MS.pot_GBM.median():.3f} / "
         f"MLP {MS.pot_MLP.median():.3f} ({len(MS)} drugs); network {E8[E8.split=='cells']['pot_NET-STD'].median():.3f} / "
         f"MT {E8[E8.split=='cells']['pot_NET-MT'].median():.3f} ({(E8.split=='cells').sum()} drugs)")
    E = pd.read_parquet("expr_top.parquet")
    chk("L312", "'2,422 cell-line features' (network input)", X0.join(E, how="inner").shape[1], 2422, 0)
    meds = [s.median() for s, _, _ in vals.values()]
    chk("L314", "'the models trained here sit at 33% ...' (lowest / 0.885)", min(meds) / 0.885, 0.33, 0.005)
    chk("L315", "'... to 40% of that ceiling' (highest / 0.885)", max(meds) / 0.885, 0.40, 0.005)
    pub = {m: pv.loc[common, m].median() for m in ("GraphDRP", "DeepCDR", "tCNNS")}
    chk("L328", "held-out lines: 'GraphDRP 0.11' (132 drugs)", pub["GraphDRP"], 0.11, 0.005)
    chk("L328", "held-out lines: 'DeepCDR 0.25' (132 drugs)", pub["DeepCDR"], 0.25, 0.005)
    chk("L328", "held-out lines: 'tCNNS 0.13' (132 drugs)", pub["tCNNS"], 0.13, 0.005)
    chk("L343", "'published architectures at 13% ...' (lowest / 0.885)", min(pub.values()) / 0.885, 0.13, 0.005)
    chk("L328", "held-out lines: 'ridge 0.35' (132 drugs)", ms.loc[common, "pot_RIDGE"].median(), 0.35, 0.005)
    chk("L343", "'published architectures at ... to 29%' (highest / 0.885)", max(pub.values()) / 0.885, 0.29, 0.005)
    info(f"  tCNNS on the 132 drugs: {pub['tCNNS']:.3f} ({100*pub['tCNNS']/0.885:.0f}% of ceiling); lowest published "
         f"{100*min(pub.values())/0.885:.0f}%")
    chk("L345", "held-out drugs: network '0.39' (E8)", E8[E8.split == "drugs"]["pot_NET-STD"].median(), 0.39, 0.005)
    chk("L345", "held-out drugs: gradient boosting '0.40' (E7)", g("held-out drugs", "GBM").potency_rho_identified, 0.40, 0.005)
    chk("L346", "held-out cells: network '0.32' (E8)", E8[E8.split == "cells"]["pot_NET-STD"].median(), 0.32, 0.005)
    chk("L346", "held-out cells: gradient boosting '0.28' (E7)", g("held-out cell lines", "GBM").potency_rho_identified, 0.28, 0.005)
    # GBM held-out-drug potency on the 133 common drugs, from the saved E7 predictions
    p = np.load("e7_pred_held-out_drugs_GBM.npy")
    tl = (0.5 * (c.ic50_ci_lo + c.ic50_ci_hi)).to_numpy(); idn = (c.state == "POINT").to_numpy()
    pot = {}
    for dk, s in c.groupby("DRUG_ID"):
        ii = s.index.to_numpy(); ii = ii[idn[ii]]
        if len(ii) >= 20 and np.std(p[s.index]) > 0:
            pot[dk] = st.spearmanr(p[ii], tl[ii]).statistic
    pot = pd.Series(pot)
    nm = RS().drop_duplicates("DRUG_ID").set_index("DRUG_ID").DRUG_NAME
    pn = pd.Series(pot.values, index=pot.index.map(nm))
    pn = pn[~pn.index.duplicated()]
    info(f"  held-out drugs on the 133 Fig. 5d drugs: network {e8d.reindex(common)['pot_NET-STD'].median():.3f}, "
         f"GB {pn.reindex(common).median():.3f} (all {len(pot)} E7 drugs: {pot.median():.3f})")
    chk("L321", "GS (pathway left out) 'ranks potency at 0.358' (132 drugs)", e11.loc[common, "pot_GS_pathway_out"].median(), 0.358, 0.0005)
    dd = (e11.loc[common, "pot_GS_pathway_out"] - ms.loc[common, "pot_RIDGE"]).dropna()
    chk("L322", "'as well as the best feature-based model (paired P=0.49)'", st.wilcoxon(dd).pvalue, 0.49, 0.005)
    chk("L322", "'0.80 against 0.75 for ridge' (ridge detection, 132 drugs)", ms.loc[common, "det_RIDGE"].median(), 0.75, 0.005)
    chk("L322", "'area under the ROC curve of 0.80 on the same drugs'", e11.loc[common, "det_GS_pathway_out"].median(), 0.80, 0.005)
    chk("L323", "'Predicted from features, this GS scores 0.279' (132 drugs)", e11.loc[common, "pot_GS_predicted"].median(), 0.279, 0.0005)
    chk("L324", "'ridge models correlate with it at a median of 0.74' (all 160 E11 drugs)", E11.corr_ridge_vs_GSpred.median(), 0.74, 0.005)
    chk("L324", "... same correlation on the 133 drugs that the 0.303 above uses",
        e11.loc[common, "corr_ridge_vs_GSpred"].median(), 0.74, 0.005)
    info(f"  E11 on all 160 drugs: GS {E11.pot_GS_pathway_out.median():.3f} (AUROC {E11.det_GS_pathway_out.median():.3f}), "
         f"predicted GS {E11.pot_GS_predicted.median():.3f}")
    info(f"  per-drug ridge scored by e11 against the Hill-sigma ground truth on the same 133 drugs: "
         f"{e11.loc[common, 'pot_RIDGE_per_drug'].median():.3f} (models_strong's 0.345 is scored against linear-sigma)")
    E11["gain"] = E11.pot_RIDGE_per_drug - E11.pot_GS_predicted
    gp = E11.groupby("pathway").gain.median()
    chk("L325", "'per-drug models beat GS by 0.51 for EGFR inhibitors'", gp["EGFR signaling"], 0.51, 0.005)
    chk("L326", "'0.37 for ERK and MAPK pathway inhibitors'", gp["ERK MAPK signaling"], 0.37, 0.005)
    chk("L326", "'by at most 0.11 for every other pathway'",
        gp.drop(["EGFR signaling", "ERK MAPK signaling"]).max(), 0.11, 0.005)
    # what GS is (docs/14 E11: no script saved this; reconstructed with e6's doubling-time match)
    gs, tc, ldt = GS_LINES()
    yv = gs.to_numpy(); ok = ldt.notna().to_numpy()
    D2 = pd.get_dummies(tc[ok]).to_numpy(float)[:, 1:]; x2 = ldt[ok].to_numpy()[:, None]
    r_ct, r_dt, r_both = r2(yv[ok], D2), r2(yv[ok], x2), r2(yv[ok], np.column_stack([D2, x2]))
    r_all = r2(yv, pd.get_dummies(tc).to_numpy(float)[:, 1:])
    chk("L326", "'Among the 437 lines ..., cancer type explains 37%' (in-sample R2)", r_ct, 0.37, 0.005)
    chk("L327", "'and doubling time about 5 percentage points more' (both - cancer type)", r_both - r_ct, 0.05, 0.01)
    info(f"  reconstruction: {ok.sum()} lines with doubling time: cancer type {r_ct:.3f}, doubling time alone {r_dt:.3f}, "
         f"both {r_both:.3f} (docs/14: 7% alone, 41.8% together); cancer type on all {len(yv)} lines {r_all:.3f}")
    from sklearn.linear_model import LinearRegression
    from sklearn.model_selection import KFold, cross_val_predict
    Dall = pd.get_dummies(tc).to_numpy(float)
    pcv = cross_val_predict(LinearRegression(), Dall, yv, cv=KFold(5, shuffle=True, random_state=0))
    info(f"  5-fold cross-validated R2 of cancer type, all lines: {1 - ((yv - pcv) ** 2).sum() / ((yv - yv.mean()) ** 2).sum():.3f} "
         f"(the only variant near 34%; the 41.8% is in-sample)")


# ================================================================== RESULTS 6
@section("Results: capping breaks parametric tests (L346-368)")
def results6():
    cc = pd.read_csv("ext/CCLE_drug_data.csv")
    chk("L347", "'55.3% of IC50s sit at the 8 uM cap' (CCLE 2015 release)", (cc["IC50 (uM)"] >= 7.99).mean(), 0.553, 0.0005)
    Nc = pd.read_csv("e4_ccle_null.csv"); Oc = pd.read_csv("e4_ccle_real.csv"); Ng = pd.read_csv("e4_gdsc2_null.csv")
    chk("L349", "'in 18.4% of 69,220 tests'", len(Nc), 69220, 0)
    chk("L350", "'6.3% for the extrapolated IC50s of the same curves'", (Nc.t_EXTRAP.dropna() < 0.05).mean(), 0.063, 0.0005)
    chk("M95", "'20 permutations for CCLE' (null rows / real tests)", len(Nc) / len(Oc), 20, 0)
    # group size (paper_figures.fig6 panel b)
    R = RS(); drv = pd.read_parquet("drivers.parquet")
    mut = pd.crosstab(drv.model_id, drv.gene_symbol).clip(upper=1)
    Rm = R[R.SANGER_MODEL_ID.isin(mut.index)].copy()
    Rm["drug"] = Rm.DRUG_NAME + "|" + Rm.DRUG_ID.astype(str)
    nm = {}
    for dn, s in Rm.groupby("drug"):
        for g_, v in mut.reindex(s.SANGER_MODEL_ID).fillna(0).sum().items():
            nm[(dn, g_)] = v
    Ng["n_mut"] = [nm.get((a, b), np.nan) for a, b in zip(Ng.drug, Ng.gene)]
    small = Ng[(Ng.n_mut >= 8) & (Ng.n_mut <= 10)]
    chk("L352", "'reaching 25% for mutations carried by 8 to 10 lines' (GDSC2)", (small.t_CAP < 0.05).mean(), 0.25, 0.005)
    q = lambda col: (bh(Oc[col].dropna()) < 0.05).sum()
    chk("L354", "'On CCLE's real mutation labels, 539 ... by t-test'", q("t_CAP"), 539, 0)
    chk("L354", "'... and 13 by rank test'", q("u_CAP"), 13, 0)
    A = pd.read_csv("cap_attenuation.csv")
    A["bin"] = pd.cut(A.cens, [0, .5, .75, .9, .97, 1.0])
    sel = A[(A.p_EXTRAP < 0.01) | (A.p_CAP < 0.01)]
    s = sel[sel.bin == pd.Interval(0.9, 0.97, closed="right")]
    chk("L356", "'drugs with 90% to 97% of curves capped ... 0.47'", s.absA_CAP.median() / s.absA_EXTRAP.median(), 0.47, 0.005)
    # PRISM (tools/e16_prism_conventions.py)
    F = pd.read_parquet("e1_fits_raw.parquet", columns=["dataset", "cell", "compound", "IC50", "AAC", "max_conc", "state"])
    P = F[F.dataset == "PRISM"].copy(); del F
    chk("L359", "'75.9% of its unidentified curves carry no IC50 at all'", P[P.state != "POINT"].IC50.isna().mean(), 0.759, 0.0005)
    ml = MODELS(); mp = {}
    for col in ("model_name", "CCLE_ID"):
        k = ml[col].dropna().astype(str)
        if col == "CCLE_ID":
            k = k.str.split("_").str[0]
        for key, mid in zip(k.map(NORM), ml.loc[k.index, "model_id"]):
            mp.setdefault(key, mid)
    P["model_id"] = P.cell.map(NORM).map(mp)
    P = P[P.model_id.isin(mut.index)]
    pr = P.groupby(["compound", "model_id"]).size()
    chk("L360", "'586,010 cell line and drug pairs'", len(pr), 586010, 0)
    chk("L360", "'1,437 drugs'", P.compound.nunique(), 1437, 0)
    chk("L360", "'432 lines'", P.model_id.nunique(), 432, 0)
    Np = pd.read_csv("e16_prism_null.csv"); Op = pd.read_csv("e16_prism_real.csv")
    chk("M96", "'3 [permutations] for PRISM' (null rows / real tests)", len(Np) / len(Op), 3, 0)
    chk("L363", "'because 19.6% of tests lost too many lines to run'", (~Np.def_DROP.astype(bool)).mean(), 0.196, 0.0005)
    hit = Op[Op.qu_BOUNDED < 0.05]; sens = hit.mut_more_sensitive.astype(bool)
    chk("L365", "'dropping recovered 54%'", (hit.qu_DROP < 0.05).mean(), 0.54, 0.005)
    chk("L365", "'64% of those in which mutant lines were more sensitive'", (hit[sens].qu_DROP < 0.05).mean(), 0.64, 0.005)
    chk("L366", "'but 33% of those in which they were more resistant'", (hit[~sens].qu_DROP < 0.05).mean(), 0.33, 0.005)
    chk("L367", "'activity area itself inflated the t-test (... 7.5% on CCLE)'", (Nc.t_BOUNDED.dropna() < 0.05).mean(), 0.075, 0.0005)
    um = max([(N[f"u_{a}"].dropna() < 0.05).mean() for N, arms in ((Nc, ("CAP", "EXTRAP", "BOUNDED")),
              (Ng, ("CAP", "EXTRAP", "BOUNDED")), (Np, ("CAP", "DROP", "BOUNDED"))) for a in arms])
    chk_true("L368", "'the rank test stayed at or below nominal for every encoding'", um <= 0.05, f"max MW FPR {um:.4f}")
    chk("L429", "Discussion 'about four-fold overall' (GDSC2 capped t-test / 0.05)", (Ng.t_CAP.dropna() < 0.05).mean() / 0.05, 4.0, 0.5)


# ================================================================== RESULTS 7
@section("Results: a bounded replacement (L372-396)")
def results7():
    J = pd.read_csv("e10_replicates.csv")
    chk("L374", "'53,441 GDSC2 cell line and drug pairs screened on two or more plates'", len(J), 53441, 0)
    rel = {}
    for t in ("VIAB_REF", "EMAX", "LIC_EXTRAP", "AUC_WIN"):
        rs = [st.spearmanr(s[f"{t}_a"], s[f"{t}_b"], nan_policy="omit").statistic
              for _, s in J.groupby("DRUG_ID") if s[[f"{t}_a", f"{t}_b"]].dropna().shape[0] >= 40]
        rel[t] = np.nanmedian(rs)
    chk("L376", "reliability VIAB@REF 0.669", rel["VIAB_REF"], 0.669, 0.0005)
    chk("L376", "reliability observed maximal effect 0.668", rel["EMAX"], 0.668, 0.0005)
    chk("L377", "reliability extrapolated IC50 fitted per plate 0.618", rel["LIC_EXTRAP"], 0.618, 0.0005)
    chk("L378", "reliability area under the curve 0.572", rel["AUC_WIN"], 0.572, 0.0005)
    T = pd.read_csv("e10_targets.csv")
    dd = (T.pot_VIAB_REF - T.pot_GDSC_LIC).dropna()
    chk("L379", "'(0.351 against 0.343, P = 0.003)'", st.wilcoxon(dd).pvalue, 0.003, 0.0005)
    pct = [T[f"acc_{t}"].median() / np.sqrt(rel[t]) for t in rel]
    chk("S508", "Supp. E10 'Held (49% to 56%)' (lowest % of own ceiling)", min(pct), 0.49, 0.005)
    chk("S508", "Supp. E10 '(49% to 56%)' (highest)", max(pct), 0.56, 0.005)
    T2 = pd.read_csv("e14_transport_fair.csv")
    cm = T2[T2.version == "common"]
    chk("L382", "'VIAB@REF agreed at 0.455' (identical cross-lab pairs)", cm.viab_ref.median(), 0.455, 0.0005)
    chk("L382", "'and the activity area at 0.497'", cm.aac.median(), 0.497, 0.0005)
    T3 = pd.read_csv("e3_transport.csv")
    tp = T3.pivot_table(index=["A", "B", "measure"], columns="window", values="rho")
    tp["drop"] = tp["same window"] - tp["different window"]
    md = tp.groupby("measure")["drop"].median()
    chk("L383", "'VIAB 1 uM ... lost as much as the area when windows differed' (drop diff)",
        md["viab_1uM"] - md["auc_window"], 0.0, 0.005)


# ================================================================== SUPPLEMENTARY TABLE 1
@section("Supplementary Table 1 (L491-509)")
def supp():
    R = RS()
    d = pd.read_parquet("decomposed.parquet", columns=["cens_empirical"])
    chk("S491", "P1 'Held (0.0 points)'", 100 * abs((R.gdsc_ic50_uM > R.max_conc_uM).mean() - d.cens_empirical.mean()), 0.0, 0.05)
    p4, p4b = pd.read_csv("p4_results.csv"), pd.read_csv("p4b_results.csv")
    rc = [p4.rank_corr_std_hur.median(), p4.rank_corr_std_tob.median(), p4b.rc_std_cur.median()]
    info(f"  P4 ranking correlations: std-hurdle {rc[0]:.3f}, std-Tobit {rc[1]:.3f}, std-cure {rc[2]:.3f}")
    chk("S495", "P4 'Held (rho 0.51 to 0.75)' (lowest)", min(rc), 0.51, 0.005)
    chk("S495", "P4 '(rho 0.51 to 0.90)' (highest)", max(rc), 0.90, 0.005)
    info("  docs/01 pre-registered P4 as standard vs TOBIT; the quoted range covers hurdle and cure only")
    below = int(p4.rho_pot_tob.median() < p4.rho_pot_std.median()) + int(p4.rho_pot_hur.median() < p4.rho_pot_std.median()) \
        + int(p4b.rho_pot_cur.median() < p4b.rho_pot_std.median())
    chk("S496", "P4 'Tobit, hurdle and cure models all below ridge'", below, 3, 0)
    E2 = pd.read_csv("e2_crosslab_ic50.csv")
    piv = E2[E2.stratum.isin(["both", "neither"])].pivot_table(index=["A", "B"], columns="stratum", values="within_drug_rho")
    piv = piv.dropna()
    chk("S500", "E2 'Held (15 of 15 laboratory pairs)' (pairs compared)", len(piv), 15, 0)
    chk("S500", "E2 '15 of 15' (both > neither)", (piv.both > piv.neither).sum(), 15, 0)
    same_lab = {("GDSC2", "GDSC1"), ("CTRPv2", "CCLE"), ("CTRPv2", "PRISM"), ("CCLE", "PRISM")}
    info(f"  of these, same-institution screen pairs: {sorted(set(piv.index) & same_lab)}")
    Nc = pd.read_csv("e4_ccle_null.csv")
    chk("S502", "E4 'Held (3.7x)'", (Nc.t_CAP.dropna() < 0.05).mean() / 0.05, 3.7, 0.05)
    E8 = pd.read_csv("e8_multitask_net.csv"); ce = E8[E8.split == "cells"]
    chk_true("S506", "E8 'Held (it was worse)': network median below ridge, same drugs",
             ce["pot_NET-STD"].median() < ce.pot_RIDGE.median(),
             f"{ce['pot_NET-STD'].median():.3f} vs {ce.pot_RIDGE.median():.3f}")
    E = pd.read_csv("e9_higher_dose.csv").dropna()
    E = E[(E.n_higher >= 100) & (E.n_similar >= 100)]
    chk("S507", "E9 'net 20.5 points' (median net over screen pairs)",
        (E.ident_when_other_higher - E.ident_when_other_similar).median(), 0.205, 0.0005)
    info(f"  E9 net uses {len(E)} screen pairs incl. PRISM; the 40.7%/15.0% exclude PRISM "
         f"(net over those: {(lambda e: (e.ident_when_other_higher - e.ident_when_other_similar).median())(E[(E.unidentified_in != 'PRISM') & (E.other != 'PRISM')]):.4f})")
    Np = pd.read_csv("e16_prism_null.csv")
    chk("S509", "E16 'Held (2.5x ...)'", (Np.t_CAP < 0.05).mean() / 0.05, 2.5, 0.05)


# ================================================================== METHODS
@section("Methods (methods.tex)")
def methods():
    drv = pd.read_parquet("drivers.parquet")
    chk("M18", "'12,265 model-gene pairs'", len(drv), 12265, 0)
    chk("M18", "'610 genes'", drv.gene_symbol.nunique(), 610, 0)
    dec = pd.read_parquet("decomposed.parquet", columns=["maxconc_obs", "MAX_CONC"])
    within = (np.abs(dec.maxconc_obs / dec.MAX_CONC - 1) <= 0.01)
    chk("M28", "'grid matched the published maximum concentration for all curves (1%)'", within.mean(), 1.0, 0.0005)
    info(f"  curves outside 1%: {(~within).sum()} of {len(within):,}")
    src = open("../../tools/hillfit.py").read()
    chk_true("M33", "'70 values' of EC50, 'eight values from 0.3 to 5' of h, 80 bins, 3.84",
             ("70)" in src) and ("np.array([0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0])" in src)
             and ("NBIN, DELTA = 12, 20000, 80, 3.84" in src), "constants in tools/hillfit.py")
    # chi2/df calibration (tools/sigmacheck.py, Hill-derived sigma)
    cur = pd.read_parquet("curves.parquet").sort_values(["SANGER_MODEL_ID", "DRUG_ID", "CONC"])
    g = cur.groupby(["SANGER_MODEL_ID", "DRUG_ID"], observed=True, sort=True)
    keys = g.size().index.to_frame(index=False)
    h = keys.merge(pd.read_parquet("hillfit.parquet"), on=["SANGER_MODEL_ID", "DRUG_ID"], how="left")
    n_per = g.size().to_numpy(); starts = np.concatenate([[0], np.cumsum(n_per)[:-1]]); take = np.minimum(n_per, 12)
    C = np.full((len(n_per), 12), np.nan); V = np.full((len(n_per), 12), np.nan)
    ac, av = cur.CONC.to_numpy(), cur.viab.to_numpy()
    for i, (s0, t) in enumerate(zip(starts, take)):
        C[i, :t], V[i, :t] = ac[s0:s0 + t], av[s0:s0 + t]
    with np.errstate(all="ignore"):
        s_ = 1.0 / (1.0 + (C / 10.0 ** h.log_ec50.to_numpy()[:, None]) ** h.hill.to_numpy()[:, None])
    pred = h.einf.to_numpy()[:, None] + (1 - h.einf.to_numpy()[:, None]) * s_
    res = V - pred; ok = ~np.isnan(C)
    ctr = np.array([0.00, 0.30, 0.50, 0.65, 0.75, 0.82, 0.88, 0.93, 0.97, 1.02, 1.10, 1.30])
    lin_sd = np.array([0.095, 0.119, 0.153, 0.167, 0.145, 0.119, 0.098, 0.085, 0.081, 0.084, 0.103, 0.137])
    w = lambda sd: np.where(ok, 1 / np.interp(np.nan_to_num(pred, nan=1.0), ctr, sd) ** 2, 0)
    sse_lin = np.nansum(w(lin_sd) * np.nan_to_num(res, nan=0.0) ** 2, axis=1)
    sse_hil = np.nansum(w(np.load("sigma_hill.npy")) * np.nan_to_num(res, nan=0.0) ** 2, axis=1)
    hs = keys.merge(pd.read_parquet("hillfit_hs.parquet", columns=["SANGER_MODEL_ID", "DRUG_ID", "sse"]),
                    on=["SANGER_MODEL_ID", "DRUG_ID"], how="left")
    chk("M45", "'median weighted RSS per df was 1.18 under the primary noise model'",
        np.median(hs.sse.to_numpy() / (take - 3)), 1.18, 0.005)
    chk("M45", "'(1.05 under the first-pass model)'", np.median(sse_lin / (take - 3)), 1.05, 0.005)
    info(f"  sigmacheck.py diagnostics on the linear-sigma fit: linear sigma {np.median(sse_lin / (take - 3)):.4f} "
         f"(this is the quoted 1.047), Hill sigma {np.median(sse_hil / (take - 3)):.4f}")
    p2 = pd.read_csv("p2_results.csv")
    chk("M59", "lineage: 'the 188 drugs with between 5% and 95% unidentified'", len(p2), 188, 0)
    chk_true("M60", "'5,000 permutations', groups >= 10 curves", "NPERM = 5000" in open("../../tools/p2fast.py").read()
             and (p2.n_types >= 4).all(), f"min types per drug {p2.n_types.min()}")
    d = P5(); R = RS()
    chk_true("M79", "'Bleomycin was excluded'", ("Bleomycin" in set(R.DRUG_NAME)) and ("Bleomycin" not in set(d.DRUG_NAME)),
             "in GDSC2, absent from the Liston match")
    info(f"  M80 free Cmax: drugs with listed protein binding "
         f"{d.dropna(subset=['cmax_free']).query('cmax_free > 0').DRUG_NAME.nunique()} (docs/14: 50)")
    X0, X, tis, top40 = FEATS()
    chk("M116", "'62 tissue and cancer-type indicators'", len(tis), 62, 0)
    chk("M117", "'the 40 most frequently mutated driver genes'", len(top40), 40, 0)
    chk("M118", "'(205 features)'", X.shape[1], 205, 0)
    sm = pd.read_csv("drug_smiles.csv")
    chk("M122", "'for the 241 drugs with public structures'", sm.smiles.notna().sum(), 241, 0)
    E8, E11, MS, *_ = FIG5()
    info(f"  'Drugs with >= 250 curves and >= 60 identified' (M128): E11 {len(E11)} drugs (Hill-sigma, by DRUG_ID), "
         f"E8 {(E8.split=='cells').sum()} (linear-sigma, by DRUG_ID), models_strong {len(MS)} (linear-sigma, by name)")


@section("Methods: raw wells and the published fitted file (reads GDSC2_raw.csv.zip, GDSC2.xlsx)")
def raw():
    if "--no-raw" in sys.argv:
        notrec("M22", "raw-well counts", "skipped (--no-raw)")
        return
    DRUGWELL = re.compile(r"^[LR]\d+-D\d+-S$")
    COLS = ["TAG", "DRUG_ID", "CONC", "INTENSITY", "SANGER_MODEL_ID", "BARCODE"]
    z = zipfile.ZipFile("GDSC2_raw.csv.zip"); name = z.namelist()[0]
    nrow, blank, nc1, nc0, parts = 0, {}, {}, {}, []
    with z.open(name) as f:
        for ch in pd.read_csv(f, usecols=COLS, chunksize=3_000_000):
            nrow += len(ch)
            t = ch.TAG.astype(str)
            for tag, store in (("B", blank), ("NC-1", nc1), ("NC-0", nc0)):
                for bc, v in ch.loc[t == tag].groupby("BARCODE").INTENSITY.apply(list).items():
                    store.setdefault(bc, []).extend(v)
            m = t.str.match(DRUGWELL) & ch.DRUG_ID.notna() & ch.CONC.notna()
            parts.append(ch.loc[m, ["BARCODE", "SANGER_MODEL_ID", "DRUG_ID", "CONC", "INTENSITY"]])
    chk("M27", "'from 15,069,449 wells' (rows of the raw file)", nrow, 15069449, 0)

    def controls(nc):
        c_ = pd.DataFrame({"blank": {k: np.median(v) for k, v in blank.items()},
                           "nc": {k: np.median(v) for k, v in nc.items()}}).dropna()
        c_["win"] = c_.nc - c_.blank
        return c_[c_.win > 0]
    ctrl = controls(nc1 | {b: v for b, v in nc0.items() if b not in nc1})   # normalize.py: NC-1, else NC-0
    chk("M22", "'Each of 16,354 GDSC2 plates was normalised'", len(ctrl), 16354, 0)
    wells = pd.concat(parts, ignore_index=True)
    d = wells.join(ctrl, on="BARCODE", how="inner")
    chk("L95", "'3,335,969 of them drug-treated wells'", len(d), 3335969, 0)
    info(f"  drug wells normalised: {len(d):,} (docs/03: 3,335,969); curves: "
         f"{d.groupby(['SANGER_MODEL_ID', 'DRUG_ID']).ngroups:,}")
    # replicated plates (tools/e10_targets.py, as rep_ic50.py: NC-1 controls only)
    d = wells.join(controls(nc1), on="BARCODE", how="inner")
    d["viab"] = (d.INTENSITY - d.blank) / d.win
    d["DRUG_ID"] = d.DRUG_ID.astype(np.int32)
    d = d.groupby(["SANGER_MODEL_ID", "DRUG_ID", "BARCODE", "CONC"], observed=True).viab.mean().reset_index()
    key = ["SANGER_MODEL_ID", "DRUG_ID", "BARCODE"]
    sz = d.groupby(key, observed=True).size(); sz = sz[sz >= 5]
    npl = sz.reset_index().groupby(["SANGER_MODEL_ID", "DRUG_ID"]).BARCODE.nunique()
    rep = npl[npl >= 2]
    chk("M106", "'53,441 cell line-drug pairs on two or more plates'", len(rep), 53441, 0)
    chk("M107", "'(231,587 plate-level curves)'", rep.sum(), 231587, 0)
    try:
        fx = pd.read_excel("GDSC2.xlsx", usecols=["SANGER_MODEL_ID", "DRUG_ID"])
        chk("M27", "'against 242,036 in the published fitted file'", len(fx), 242036, 0)
    except ImportError:
        notrec("M27", "'242,036 in the published fitted file'", "needs openpyxl (--with openpyxl)")


# ================================================================== PRE-SUBMISSION ADDITIONS
@section("Pre-submission additions, 2026-11-19 (CIs, threshold, grid, E17)")
def additions():
    U = pd.read_csv("e18_uncertainty.csv").set_index("statistic")
    ci = lambda k: U.loc[k]
    for loc, frag, key, lo, hi, tol in (
        ("L105", "GDSC2 77.6%: '95% confidence interval 74.6% to 80.8%'", "GDSC2 raw-well refit, UNINFORMATIVE share", 0.746, 0.808, 0.0005),
        ("L143", "nine screens 54.0%: '52.6% to 55.5%'", "unidentified share, all nine screens", 0.526, 0.555, 0.0005),
        ("L243", "Cmax unidentified 84.0%: '76% to 91%'", "IC50 above Cmax, unidentified", 0.76, 0.91, 0.005),
        ("L243", "Cmax identified 25.1%: '14% to 40%'", "IC50 above Cmax, identified", 0.14, 0.40, 0.005),
        ("L349", "CCLE capped t 18.4%: '13.6% to 23.8%'", "FPR CCLE capped, Welch t", 0.136, 0.238, 0.0005),
        ("L366", "DROP sensitivity markers 64%: '57% to 71%'", "DROP recovers AAC hits, mutants more sensitive", 0.57, 0.71, 0.005),
        ("L367", "DROP resistance markers 33%: '21% to 46%'", "DROP recovers AAC hits, mutants more resistant", 0.21, 0.46, 0.005)):
        chk(loc, frag + " (lo)", ci(key).ci_lo, lo, tol)
        chk(loc, frag + " (hi)", ci(key).ci_hi, hi, tol)
    T19 = pd.read_csv("e19_threshold.csv")
    chk("L106", "'76.7% at a 90% likelihood threshold'", T19.unidentified.iloc[0], 0.767, 0.0005)
    chk("L106", "'and 79.2% at 99%'", T19.unidentified.iloc[3], 0.792, 0.0005)
    R = RS(); pt = R[R.state == "POINT"]
    w = pt.ic50_ci_width_log10
    steps = np.unique(np.round(np.diff(np.unique(np.round(pd.concat([pt.ic50_log10_lo, pt.ic50_log10_hi]).dropna(), 4))), 3))
    chk("L107", "'the 0.19-log10 profile grid' (smallest step)", steps.min(), 0.19, 0.0025)
    chk("L107", "'68% span at most one step'", (w <= 0.192).mean(), 0.68, 0.005)
    X17 = pd.read_csv("e17_results_primary.csv")
    x = lambda sp, m: X17[(X17.split == sp) & (X17.predictor == m)].iloc[0]
    chk("L325", "E17 'pooled correlations of 0.937 and 0.928' (GraphDRP)", x("random", "GraphDRP").pooled_r, 0.937, 0.0005)
    chk("L325", "... (DeepCDR)", x("random", "DeepCDR").pooled_r, 0.928, 0.0005)
    chk("L325", "... 0.926 (tCNNS)", x("random", "tCNNS").pooled_r, 0.926, 0.0005)
    sh = [x("random", m).share_between_drug for m in ("GraphDRP", "tCNNS", "DeepCDR")]
    chk("L326", "'80.5% to 82.5% ... drug identity' (min)", min(sh), 0.805, 0.0005)
    chk("L326", "'80.5% to 82.5%' (max)", max(sh), 0.825, 0.0005)
    ps = [x("random", m).share_potency_identified for m in ("GraphDRP", "tCNNS", "DeepCDR")]
    chk("L327", "'0.5% to 1.0% is potency' (min)", min(ps), 0.005, 0.0005)
    chk("L327", "'0.5% to 1.0%' (max)", max(ps), 0.010, 0.0005)
    Pc = pd.read_csv("e17_perdrug_primary.csv")
    piv = Pc[Pc.split == "cells"].pivot_table(index="drug", columns="predictor", values="pot")
    # RIDGE exists only for the 136 E8-criterion drugs, so the pairing restricts to them
    diffs = [(piv[m] - piv["RIDGE"]).dropna().median() for m in ("GraphDRP", "tCNNS", "DeepCDR")]
    chk("S", "Supp. E17b 'all below ridge by 0.10 to 0.25' (smallest gap)", -max(diffs), 0.10, 0.005)
    chk("S", "Supp. E17b '... to 0.25' (largest gap)", -min(diffs), 0.25, 0.005)
    chk("L326", "'80.5% and 82.5% ... drug identity' (GraphDRP)", x("random", "GraphDRP").share_between_drug, 0.805, 0.0005)
    chk("L326", "... (DeepCDR)", x("random", "DeepCDR").share_between_drug, 0.825, 0.0005)
    chk("L327", "'1.0% and 0.5% is potency' (GraphDRP)", x("random", "GraphDRP").share_potency_identified, 0.010, 0.0005)
    chk("L327", "... (DeepCDR)", x("random", "DeepCDR").share_potency_identified, 0.005, 0.0005)
    chk("L329", "'GraphDRP's pooled correlation there, 0.844'", x("cells", "GraphDRP").pooled_r, 0.844, 0.0005)
    chk("L329", "... 'is that of the drug mean' (E17 rows)", x("cells", "DRUG").pooled_r, 0.844, 0.0025)
    chk("L330", "held-out drugs 'DeepCDR (0.337)'", x("drugs", "DeepCDR").potency_rho, 0.337, 0.0005)
    chk("L331", "'... (0.299; ...)' training-only GS", x("drugs", "GS").potency_rho, 0.299, 0.0005)
    P = pd.read_csv("e17_perdrug_primary.csv")
    dd = P[P.split == "drugs"].pivot_table(index="drug", columns="predictor", values="pot")
    chk("L331", "'paired Wilcoxon P=0.41' (DeepCDR vs GS, held-out drugs)",
        st.wilcoxon((dd.DeepCDR - dd.GS).dropna()).pvalue, 0.41, 0.005)
    chk("L333", "random pairs 'GraphDRP 0.49'", x("random", "GraphDRP").potency_rho, 0.49, 0.005)
    chk("L333", "'... against 0.30' (training-only GS)", x("random", "GS").potency_rho, 0.30, 0.005)
    Z = np.load("e17_inputs.npz", allow_pickle=True)
    chk("M150", "'195,279 pairs'", Z["use"].sum(), 195279, 0)
    chk("M150", "'937 lines'", np.unique(Z["line"][Z["use"]]).size, 937, 0)
    chk("M150", "'241 drugs'", np.unique(Z["drug"][Z["use"]]).size, 241, 0)


# ================================================================== E20-E23 (2026-11-20)
@section("Robustness additions, 2026-11-20 (E20 fixed plateau, E21 replicates, E22 screens, E23 score)")
def robustness():
    R = RS(); pt = R[R.state == "POINT"]
    chk("L116", "'98.5% are narrower than ten-fold' (released identified curves)", (pt.ic50_ci_width_log10 < 1).mean(), 0.985, 0.0005)
    F = pd.read_csv("e20_fixed_plateau.csv").set_index("statistic").value
    chk("L126", "'21.7% of curves bound the IC50 inside the tested range'", F["full kill: share in range"], 0.217, 0.0005)
    chk("L127", "'against the 22.4% identified'", F["primary identified share"], 0.224, 0.0005)
    chk("L127", "'98.5% of the unidentified curves still cannot exclude'",
        F["unidentified: full kill cannot exclude IC50 above top dose (straddling or above)"], 0.985, 0.0005)
    chk("L128", "'Only 14% of unidentified curves reject full kill'", F["unidentified: full kill rejected, D > 3.84"], 0.14, 0.005)
    P = pd.read_csv("e20b_posthoc.csv").set_index("statistic").value
    chk("L128", "'for 47% of them the data set no upper limit'", P["no upper limit on the grid, h >= 0.3"], 0.47, 0.005)
    chk("L129", "'moves by a median 1.3 decades'", P["bounded under both: median shift (h >= 0.3 minus h >= 1.0)"], 1.3, 0.05)
    C = pd.read_csv("e21_calibration.csv")
    chk("L140", "'the 53,262 pairs screened on two plates'", C.pairs.iloc[0], 53262, 0)
    chk("L140", "'agree ... in 90.4% of pairs'", C.state_agreement.iloc[0], 0.904, 0.0005)
    chk("L141", "'against 94.1% when both plates are simulated'", C.state_agreement.iloc[1], 0.941, 0.0005)
    chk("L142", "'robust standard deviation of 1.37'", C.z_robust_sd.iloc[0], 1.37, 0.005)
    chk("L142", "'against 0.92 in simulation'", C.z_robust_sd.iloc[1], 0.92, 0.005)
    chk("L143", "'about 1.5 times too narrow'", C.z_robust_sd.iloc[0] / C.z_robust_sd.iloc[1], 1.5, 0.05)
    S = pd.read_csv("e21b_sigma_inflation.csv").set_index("statistic").value
    chk("L144", "'raises the unidentified share to 80.0%'", S["unidentified share, inflated sigma"], 0.800, 0.0005)
    chk("S", "Supp. E21b 'Failed (1.48 times)'", C.z_robust_sd.iloc[0] / C.z_robust_sd.iloc[1], 1.48, 0.005)
    chk("SF1", "Supp. Fig. 1b 'the 8,740 pairs identified on both'", C.both_identified_fine.iloc[0], 8740, 0)
    chk("D", "Discussion 'about 1.5 times too narrow, more than I had allowed for' (bar 1.3)", C.z_robust_sd.iloc[0] / C.z_robust_sd.iloc[1], 1.5, 0.05)
    chk("S", "Supp. E20c 'median 0.0'", F["censored unidentified: median shift of upper end, h >= 0.3 minus h >= 1.0 (log10)"], 0.0, 0.05)
    # E22: other screens
    D = pd.read_csv("e22_decomposition.csv").set_index(["screen", "split", "predictor"])
    d = lambda sc, sp, m, k: D.loc[(sc, sp, m), k]
    chk("L-E22", "GDSC1 'a predictor that knows only the drug reaches r = 0.851'", d("GDSC1", "random pairs", "DRUG", "pooled_r"), 0.851, 0.0005)
    chk("L-E22", "GDSC1 'gradient boosting 0.907'", d("GDSC1", "random pairs", "GBM", "pooled_r"), 0.907, 0.0005)
    chk("L-E22", "GDSC1 '88.1% is drug identity'", d("GDSC1", "random pairs", "GBM", "share_between_drug"), 0.881, 0.0005)
    chk("L-E22", "GDSC1 '1.3% potency'", d("GDSC1", "random pairs", "GBM", "share_potency_identified"), 0.013, 0.0005)
    chk("L-E22", "CTRPv2 '0.787'", d("CTRPv2", "random pairs", "DRUG", "pooled_r"), 0.787, 0.0005)
    chk("L-E22", "CTRPv2 '0.879'", d("CTRPv2", "random pairs", "GBM", "pooled_r"), 0.879, 0.0005)
    chk("L-E22", "CTRPv2 '80.3%'", d("CTRPv2", "random pairs", "GBM", "share_between_drug"), 0.803, 0.0005)
    chk("L-E22", "CTRPv2 '8.9%'", d("CTRPv2", "random pairs", "GBM", "share_potency_identified"), 0.089, 0.0005)
    chk("L-E22", "held-out cells GDSC1 '0.21'", d("GDSC1", "held-out cell lines", "GBM", "potency_rho_identified"), 0.21, 0.005)
    chk("L-E22", "held-out cells CTRPv2 '0.31'", d("CTRPv2", "held-out cell lines", "GBM", "potency_rho_identified"), 0.31, 0.005)
    chk("S", "Supp. E22c 'Held (0.21; 0.31)' (GDSC1)", d("GDSC1", "held-out cell lines", "GBM", "potency_rho_identified"), 0.21, 0.005)
    chk("S", "Supp. E22c (CTRPv2)", d("CTRPv2", "held-out cell lines", "GBM", "potency_rho_identified"), 0.31, 0.005)
    t = pd.read_parquet("e22_pairs_CTRPv2.parquet")
    y = t.y.to_numpy(); sst = ((y - y.mean()) ** 2).sum()
    dsm = t.groupby(["dkey", "ident"]).y.transform("mean").to_numpy(); idn = t.ident.to_numpy(bool)
    chk("L-E22", "'19.8% of CTRPv2's variance' (identified, within drug and state)", ((y - dsm)[idn] ** 2).sum() / sst, 0.198, 0.0005)
    X17 = pd.read_csv("e17_results_primary.csv")
    allbd = [D.loc[("GDSC1", "random pairs", "GBM"), "share_between_drug"], D.loc[("CTRPv2", "random pairs", "GBM"), "share_between_drug"]] \
        + list(X17[(X17.split == "random") & X17.predictor.isin(["GBM", "GraphDRP", "tCNNS", "DeepCDR"])].share_between_drug)
    chk_true("A", "abstract 'at least 80% drug identity in each of three screens' (smallest share >= 0.80)", min(allbd) >= 0.80, f"{min(allbd):.4f}")
    # E23: censored concordance
    E = pd.read_csv("e23_concordance.csv")
    e = lambda src, sp, m: E[(E.source == src) & (E.split == sp) & (E.predictor == m)].iloc[0]
    chk("L-E23", "'About nine in ten comparable pairs' (GBM, random, median share)", round(e("GDSC2", "random", "GBM").share_iu_median, 1), 0.9, 0)
    pubr = [e("GDSC2", "random", m).C_median for m in ("GraphDRP", "tCNNS", "DeepCDR")]
    chk("L-E23", "'published architectures score 0.83 to 0.86' (min)", min(pubr), 0.83, 0.005)
    chk("L-E23", "'... to 0.86' (max)", max(pubr), 0.86, 0.005)
    chk("L-E23", "'drug and cell-line means alone 0.79'", e("GDSC2", "random", "ADD").C_median, 0.79, 0.005)
    chk("L-E23", "'per-drug ridge scores 0.745'", e("GDSC2", "cells", "RIDGE").C_median, 0.745, 0.0005)
    Pd = pd.read_csv("e23_perdrug.csv")
    cl = Pd[(Pd.source == "GDSC2") & (Pd.split == "cells")].pivot_table(index="drug", columns="predictor", values="C")
    cm = cl.dropna(subset=["RIDGE"])
    chk("L-E23", "'on the same 135 drugs'", len(cm), 135, 0)
    pc = [cm[m].median() for m in ("GraphDRP", "tCNNS", "DeepCDR")]
    chk("L-E23", "'published architectures 0.60 to 0.69' (min)", min(pc), 0.60, 0.005)
    chk("L-E23", "'... to 0.69' (max)", max(pc), 0.69, 0.005)
    chk("L-E23", "'one plate's mean viability ... at 0.84'", E[E.source == "GDSC2 plate replicates"].C_median.iloc[0], 0.84, 0.005)
    six = ["DRUG", "ADD", "GBM", "GraphDRP", "tCNNS", "DeepCDR"]
    pr = X17[X17.split == "random"].set_index("predictor").pooled_r.reindex(six)
    cc = E[(E.source == "GDSC2") & (E.split == "cells")].set_index("predictor").C_median.reindex(six)
    chk("L-E23", "'Kendall tau = 0.55'", st.kendalltau(pr, cc).statistic, 0.55, 0.005)
    four = ["GBM", "GraphDRP", "tCNNS", "DeepCDR"]
    chk_true("L-E23", "'GraphDRP moving from first to last' (random pooled r first)", pr[four].idxmax() == "GraphDRP", pr[four].idxmax())
    chk_true("L-E23", "'... to last' (held-out-cell concordance last)", cc[four].idxmin() == "GraphDRP", cc[four].idxmin())
    # the packaged classifier reproduces the released states (methods)
    import sys as _s
    _s.path.insert(0, "../../ic50id/src")
    from ic50id import identify
    cur = pd.read_parquet("curves.parquet").sort_values(["SANGER_MODEL_ID", "DRUG_ID", "CONC"])
    g = cur.groupby(["SANGER_MODEL_ID", "DRUG_ID"], observed=True, sort=True)
    keys = g.size().reset_index()[["SANGER_MODEL_ID", "DRUG_ID"]]
    r = identify([x.to_numpy() for _, x in g["CONC"]], [x.to_numpy() for _, x in g["viab"]])
    m = keys.assign(mine=r["state"]).merge(R[["SANGER_MODEL_ID", "DRUG_ID", "state"]], on=["SANGER_MODEL_ID", "DRUG_ID"])
    mine = np.where(m.mine == "identified", "POINT", np.where(m.mine == "lower_bound", "LOWER", "UNINFORMATIVE"))
    chk("M-pkg", "'reproduces the released states for 99.999% of curves'", (mine == m.state.to_numpy()).mean(), 0.99999, 0.000005)


# ================================================================== NOT RECOMPUTABLE
@section("Claims not recomputable from saved outputs")
def not_recomputable():
    notrec("L68", "'More than 7,000 articles in Europe PMC cite GDSC'",
           "live Europe PMC query (tools/blast_radius.py; docs/10 §7 recorded 7,026); not saved as data")
    cn = pd.read_csv("cap_null.csv")
    chk("L429", "'capping pathology ... estimated at 1.8-fold from common mutations' (cap_null.csv)",
        (cn.p_CAP < 0.05).mean() / 0.05, 1.8, 0.05)


if __name__ == "__main__":
    for title, fn in SECTIONS:
        print(f"\n=== {title} ===")
        try:
            fn()
        except Exception as e:  # report and keep going; a crashed section is not a pass
            ERR.append((title, repr(e)))
            print(f"  [ERR] {title}: {e!r}")
            traceback.print_exc(limit=2)
    print("\n" + "=" * 98)
    print(f"VERIFIED {len(OK)} / {len(OK) + len(BAD)} manuscript checks"
          f"   ({len(NR)} not recomputable, {len(ERR)} section errors)")
    if BAD:
        print("MISMATCHES:")
        for loc, frag, got, want in BAD:
            g = f"{got:.5g}" if isinstance(got, float) else str(got)
            print(f"  {loc:<5} {frag}: recomputed {g}, paper {want}")
    if ERR:
        print("SECTION ERRORS:")
        for t, e in ERR:
            print(f"  {t}: {e}")
