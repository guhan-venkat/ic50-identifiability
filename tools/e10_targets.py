"""E10 (docs/13): what does each response target cost or buy for MODEL TRAINING?

docs/11 measured the bounded measures' cost on biomarker tests (~0.6x the associations). The open
question (docs/09 §7) is model training. For each candidate target this script measures:
  1. its own plate-replicate reliability in GDSC2 (same assay, different plates), within drug;
     ceiling = sqrt(reliability)
  2. per-drug ridge accuracy predicting it on held-out cell lines (205 docs/12 features)
  3. achieved / ceiling
Targets, all per curve:
  LIC_EXTRAP  log10 IC50 from a GDSC-style fit (bottom fixed at 0, so it extrapolates)
  EMAX        1 - minimum observed viability
  AUC_WIN     mean viability over the tested doses (bounded, window-dependent)
  VIAB_REF    viability interpolated at a per-drug reference = the drug's median established IC50
Replicates: (cell line, drug) pairs screened on >= 2 plates with >= 5 doses each, rebuilt from raw
wells exactly as in rep_ic50.py.

Run from data/work/.
"""
import re
import warnings
import zipfile

import numpy as np
import pandas as pd
from scipy import stats as st
from sklearn.linear_model import Ridge
from sklearn.model_selection import KFold

warnings.filterwarnings("ignore")
DRUGWELL = re.compile(r"^[LR]\d+-D\d+-S$")
COLS = ["TAG", "DRUG_ID", "CONC", "INTENSITY", "SANGER_MODEL_ID", "BARCODE"]
z = zipfile.ZipFile("GDSC2_raw.csv.zip"); name = z.namelist()[0]

# ---------------- rebuild per-plate curves (as rep_ic50.py) ----------------
blank, nc = {}, {}
with z.open(name) as f:
    for ch in pd.read_csv(f, usecols=COLS, chunksize=3_000_000):
        t = ch["TAG"].astype(str)
        for tag, store in (("B", blank), ("NC-1", nc)):
            s = ch.loc[t == tag, ["BARCODE", "INTENSITY"]]
            for bc, v in s.groupby("BARCODE")["INTENSITY"].apply(list).items():
                store.setdefault(bc, []).extend(v)
ctrl = pd.DataFrame({"blank": {k: np.median(v) for k, v in blank.items()},
                     "nc": {k: np.median(v) for k, v in nc.items()}}).dropna()
ctrl["win"] = ctrl.nc - ctrl.blank
ctrl = ctrl[ctrl.win > 0]
parts = []
with z.open(name) as f:
    for ch in pd.read_csv(f, usecols=COLS, chunksize=3_000_000):
        t = ch["TAG"].astype(str)
        m = t.str.match(DRUGWELL) & ch.DRUG_ID.notna() & ch.CONC.notna()
        s = ch.loc[m, ["BARCODE", "SANGER_MODEL_ID", "DRUG_ID", "CONC", "INTENSITY"]]
        s = s.join(ctrl, on="BARCODE", how="inner")
        s["viab"] = (s.INTENSITY - s.blank) / s.win
        parts.append(s[["BARCODE", "SANGER_MODEL_ID", "DRUG_ID", "CONC", "viab"]])
d = pd.concat(parts, ignore_index=True)
d["DRUG_ID"] = d.DRUG_ID.astype(np.int32)
d = d.groupby(["SANGER_MODEL_ID", "DRUG_ID", "BARCODE", "CONC"], observed=True).viab.mean().reset_index()
key = ["SANGER_MODEL_ID", "DRUG_ID", "BARCODE"]
sz = d.groupby(key, observed=True).size()
d = d.set_index(key).loc[sz[sz >= 5].index].reset_index()
npl = d.groupby(["SANGER_MODEL_ID", "DRUG_ID"], observed=True).BARCODE.nunique()
rep = npl[npl >= 2].index
d = d.set_index(["SANGER_MODEL_ID", "DRUG_ID"]).loc[rep].reset_index()
d = d.sort_values(key + ["CONC"]).reset_index(drop=True)
print(f"replicated pairs {len(rep):,}; replicate instances {d.groupby(key).ngroups:,}")

# per-drug reference concentration = median established IC50 (docs/11 REF_MED)
R = pd.read_parquet("GDSC2_rescored.parquet")
pt = R[R.ic50_is_concentration]
ref = (10 ** (0.5 * (pt.ic50_log10_lo + pt.ic50_log10_hi))).groupby(pt.DRUG_ID).median()


def curve_measures(df):
    """One row per (line, drug, plate): EMAX, AUC_WIN, VIAB_REF, LIC_EXTRAP."""
    g = df.groupby(key, sort=True)
    keys = g.size().index.to_frame(index=False)
    n_per = g.size().to_numpy()
    starts = np.concatenate([[0], np.cumsum(n_per)[:-1]])
    take = np.minimum(n_per, 12)
    n = len(n_per)
    C = np.full((n, 12), np.nan); V = np.full((n, 12), np.nan)
    ac, av = df.CONC.to_numpy(), df.viab.to_numpy()
    for i, (s0, t) in enumerate(zip(starts, take)):
        C[i, :t], V[i, :t] = ac[s0:s0 + t], av[s0:s0 + t]
    out = keys.copy()
    out["EMAX"] = 1 - np.nanmin(V, 1)
    out["AUC_WIN"] = np.nanmean(V, 1)
    rc = keys.DRUG_ID.map(ref).to_numpy()
    vr = np.full(n, np.nan)
    for i in range(n):
        m = np.isfinite(C[i])
        if np.isfinite(rc[i]) and C[i, m].min() <= rc[i] <= C[i, m].max():
            vr[i] = np.interp(np.log10(rc[i]), np.log10(C[i, m]), V[i, m])
    out["VIAB_REF"] = vr
    # GDSC-style 2-parameter logistic (top 1, bottom 0): IC50 = EC50, extrapolates freely
    lc = np.log10(np.nan_to_num(C, nan=1.0)); w = np.isfinite(C).astype(float)
    Vf = np.nan_to_num(V)
    lmin, lmax = np.nanmin(np.log10(C), 1), np.nanmax(np.log10(C), 1)
    best = np.full(n, np.inf); lic = np.zeros(n)
    for off in np.linspace(-3, 5, 81):                      # EC50 relative to the range
        for h in (0.5, 0.75, 1.0, 1.5, 2.0, 3.0):
            e = (lmin + lmax) / 2 + off * (lmax - lmin) / 2
            p = 1 / (1 + 10 ** (h * (lc - e[:, None])))
            sse = (w * (Vf - p) ** 2).sum(1)
            imp = sse < best
            best[imp] = sse[imp]; lic[imp] = e[imp]
    out["LIC_EXTRAP"] = lic
    return out


Q = curve_measures(d)
TARGETS = ["LIC_EXTRAP", "EMAX", "AUC_WIN", "VIAB_REF"]
SIGN = {"LIC_EXTRAP": -1, "EMAX": 1, "AUC_WIN": -1, "VIAB_REF": -1}   # +1 = higher is more sensitive

# replicate reliability: first two plates per pair, within-drug Spearman
Q = Q.sort_values(key)
Q["r"] = Q.groupby(["SANGER_MODEL_ID", "DRUG_ID"]).cumcount()
A = Q[Q.r == 0].set_index(["SANGER_MODEL_ID", "DRUG_ID"])
B = Q[Q.r == 1].set_index(["SANGER_MODEL_ID", "DRUG_ID"])
J = A[TARGETS].join(B[TARGETS], lsuffix="_a", rsuffix="_b").reset_index()
rel = {}
for t in TARGETS:
    rs = [st.spearmanr(s[f"{t}_a"], s[f"{t}_b"], nan_policy="omit").statistic
          for _, s in J.groupby("DRUG_ID") if s[[f"{t}_a", f"{t}_b"]].dropna().shape[0] >= 40]
    rel[t] = (np.nanmedian(rs), len(rs))
print("\nplate-replicate reliability, within drug (median over drugs with >= 40 replicate pairs):")
for t in TARGETS:
    print(f"  {t:<11} rho {rel[t][0]:.3f}  ceiling {np.sqrt(max(rel[t][0], 0)):.3f}  drugs {rel[t][1]}")

# ---------------- model accuracy per target (all curves, not only replicated ones) --------------
X0 = pd.read_parquet("features.parquet"); P = pd.read_parquet("expr_pcs.parquet")
mutcols = [c for c in X0.columns if c.startswith("mut_")]
tis = [c for c in X0.columns if c.startswith(("tis_", "ct_"))]
top40 = X0[mutcols].sum().sort_values(ascending=False).head(40).index.tolist()
X = X0[tis + top40 + ["msi", "mutational_burden", "ploidy"]].join(P, how="inner")
X = ((X - X.mean()) / X.std().replace(0, 1)).fillna(0).astype(np.float32)

cur = pd.read_parquet("curves.parquet")          # replicate-averaged curves, all pairs
cur["BARCODE"] = 0
M = curve_measures(cur[["SANGER_MODEL_ID", "DRUG_ID", "BARCODE", "CONC", "viab"]])
M = M.merge(R[["SANGER_MODEL_ID", "DRUG_ID", "DRUG_NAME", "ic50_is_concentration",
               "ic50_log10_lo", "ic50_log10_hi", "gdsc_ic50_uM"]], on=["SANGER_MODEL_ID", "DRUG_ID"])
M["GDSC_LIC"] = np.log10(M.gdsc_ic50_uM)     # GDSC's own multilevel-fit IC50 (no replicate ceiling)
SIGN["GDSC_LIC"] = -1
MODEL_TARGETS = TARGETS + ["GDSC_LIC"]
M = M[M.SANGER_MODEL_ID.isin(X.index)]
M["pot"] = 0.5 * (M.ic50_log10_lo + M.ic50_log10_hi)
kf = KFold(5, shuffle=True, random_state=0)
rows = []
for dname, s in M.groupby("DRUG_ID"):
    if len(s) < 250 or s.ic50_is_concentration.sum() < 60:
        continue
    xi = X.loc[s.SANGER_MODEL_ID].to_numpy()
    row = {"drug": s.DRUG_NAME.iat[0], "drug_id": dname}
    for t in MODEL_TARGETS:
        y = s[t].to_numpy()
        ok = np.isfinite(y)
        if ok.sum() < 200:
            continue
        pred = np.full(len(s), np.nan)
        idx = np.nonzero(ok)[0]
        for tr, te in kf.split(idx):
            pred[idx[te]] = Ridge(alpha=200.0).fit(xi[idx[tr]], y[idx[tr]]).predict(xi[idx[te]])
        row[f"acc_{t}"] = st.spearmanr(pred[ok], y[ok]).statistic
        idn = s.ic50_is_concentration.to_numpy() & ok
        # does a model trained on this target still rank POTENCY where an IC50 exists?
        row[f"pot_{t}"] = st.spearmanr(-SIGN[t] * pred[idn], s.pot.to_numpy()[idn]).statistic
    rows.append(row)
D = pd.DataFrame(rows)
print(f"\nper-drug ridge, held-out cell lines, {len(D)} drugs (median):")
print(f"  {'target':<11}{'accuracy':>10}{'ceiling':>9}{'% ceiling':>11}{'potency rho (identified)':>27}")
for t in TARGETS:
    ce = np.sqrt(max(rel[t][0], 0))
    print(f"  {t:<11}{D[f'acc_{t}'].median():>10.3f}{ce:>9.3f}{100*D[f'acc_{t}'].median()/ce:>10.0f}%"
          f"{D[f'pot_{t}'].median():>27.3f}")
print(f"  {'GDSC_LIC':<11}{D['acc_GDSC_LIC'].median():>10.3f}{'n/a':>9}{'':>11}"
      f"{D['pot_GDSC_LIC'].median():>27.3f}")
for t in ("VIAB_REF", "EMAX", "AUC_WIN"):
    dd = (D[f"pot_{t}"] - D["pot_GDSC_LIC"]).dropna()
    print(f"  potency, trained on {t} minus trained on GDSC LN_IC50: median {dd.median():+.3f}, "
          f"Wilcoxon p = {st.wilcoxon(dd).pvalue:.2g}, n = {len(dd)}")
D.to_csv("e10_targets.csv", index=False)
J.to_csv("e10_replicates.csv", index=False)
