"""The decisive test of the constructive proposal: does viability at a FIXED concentration
transport across screens, where AUC does not?

docs/07: AUC replicates at 0.737 when two screens share a concentration window and 0.595 when
they do not - because AUC is integrated over each screen's own window. Viability at a fixed
concentration has no such dependence BY CONSTRUCTION. Test it.

Requires GDSC1 raw wells so the same quantity can be computed in both screens.
"""
import re
import zipfile

import numpy as np
import pandas as pd
from scipy import stats as st

DRUGWELL = re.compile(r"^[LR]\d+-D\d+-S$")
COLS = ["TAG", "DRUG_ID", "CONC", "INTENSITY", "SANGER_MODEL_ID", "BARCODE"]
REFS = [0.1, 1.0]


def build(zippath, label):
    # GDSC2 uses NC-1 as its negative control; GDSC1 uses NC-0. Collect both and prefer NC-1.
    z = zipfile.ZipFile(zippath); name = z.namelist()[0]
    blank, nc1, nc0 = {}, {}, {}
    with z.open(name) as f:
        for ch in pd.read_csv(f, usecols=COLS, chunksize=3_000_000, low_memory=False):
            t = ch["TAG"].astype(str)
            for tag, store in (("B", blank), ("NC-1", nc1), ("NC-0", nc0)):
                s = ch.loc[t == tag, ["BARCODE", "INTENSITY"]]
                for bc, v in s.groupby("BARCODE")["INTENSITY"].apply(list).items():
                    store.setdefault(bc, []).extend(v)
    nc = {bc: (nc1.get(bc) or nc0.get(bc)) for bc in set(nc1) | set(nc0)}
    nc = {k: v for k, v in nc.items() if v}
    print(f"  {label}: plates with blank {len(blank):,}, with NC-1 {len(nc1):,}, "
          f"with NC-0 {len(nc0):,}, usable NC {len(nc):,}")
    ctrl = pd.DataFrame({"blank": {k: np.median(v) for k, v in blank.items()},
                         "nc": {k: np.median(v) for k, v in nc.items()}}).dropna()
    ctrl["win"] = ctrl.nc - ctrl.blank
    ctrl = ctrl[ctrl.win > 0]
    parts = []
    with z.open(name) as f:
        for ch in pd.read_csv(f, usecols=COLS, chunksize=3_000_000, low_memory=False):
            t = ch["TAG"].astype(str)
            m = t.str.match(DRUGWELL) & ch.DRUG_ID.notna() & ch.CONC.notna()
            s = ch.loc[m, ["BARCODE", "SANGER_MODEL_ID", "DRUG_ID", "CONC", "INTENSITY"]]
            s = s.join(ctrl, on="BARCODE", how="inner")
            s["viab"] = (s.INTENSITY - s.blank) / s.win
            parts.append(s[["SANGER_MODEL_ID", "DRUG_ID", "CONC", "viab"]])
    d = pd.concat(parts, ignore_index=True)
    d["DRUG_ID"] = d.DRUG_ID.astype(np.int32)
    cur = (d.groupby(["SANGER_MODEL_ID", "DRUG_ID", "CONC"], observed=True)["viab"]
             .mean().reset_index().sort_values(["SANGER_MODEL_ID", "DRUG_ID", "CONC"]))
    print(f"  {label}: {len(cur):,} points, "
          f"{cur.groupby(['SANGER_MODEL_ID','DRUG_ID'],observed=True).ngroups:,} curves")
    rows = {}
    for (m, dr), s in cur.groupby(["SANGER_MODEL_ID", "DRUG_ID"], observed=True):
        x = np.log10(s["CONC"].to_numpy()); y = s["viab"].to_numpy()
        rec = {"auc_like": float(y.mean())}
        for c in REFS:
            lc = np.log10(c)
            rec[f"v{c}"] = float(np.interp(lc, x, y)) if x[0] <= lc <= x[-1] else np.nan
        rec["maxc"] = float(s["CONC"].max())
        rows[(m, dr)] = rec
    out = pd.DataFrame(rows).T
    out.index = pd.MultiIndex.from_tuples(out.index, names=["SANGER_MODEL_ID", "DRUG_ID"])
    return out.reset_index()


print("building fixed-concentration values in both screens...")
g2 = build("GDSC2_raw.csv.zip", "GDSC2")
g1 = build("GDSC1_raw.csv.zip", "GDSC1")

# GDSC1 and GDSC2 use different DRUG_IDs for the same drug -> map via names
n2 = pd.read_excel("GDSC2.xlsx")[["DRUG_ID", "DRUG_NAME"]].drop_duplicates()
n1 = pd.read_excel("GDSC1.xlsx")[["DRUG_ID", "DRUG_NAME"]].drop_duplicates()
g2 = g2.merge(n2, on="DRUG_ID"); g1 = g1.merge(n1, on="DRUG_ID")
J = g1.merge(g2, on=["SANGER_MODEL_ID", "DRUG_NAME"], suffixes=("_1", "_2"))
print(f"\noverlapping (cell line, drug) pairs: {len(J):,}   drugs {J.DRUG_NAME.nunique()}")
J["same_window"] = np.isclose(J.maxc_1, J.maxc_2, rtol=0.02)
print(f"  sharing the same max concentration: {100*J.same_window.mean():.1f}%")

print("\n" + "=" * 80)
print("CROSS-SCREEN REPLICATION, like-for-like (same quantity computed in both screens)")
print("=" * 80)
print(f"  {'measure':<16}{'n':>9}{'Pearson r':>12}{'Spearman':>11}")
res = {}
for col, lab in [("auc_like", "AUC-like"), ("v1.0", "VIAB@1uM"), ("v0.1", "VIAB@0.1uM")]:
    a, b = J[f"{col}_1"], J[f"{col}_2"]
    ok = np.isfinite(a) & np.isfinite(b)
    if ok.sum() < 100:
        continue
    r = np.corrcoef(a[ok], b[ok])[0, 1]
    rho = st.spearmanr(a[ok], b[ok]).statistic
    res[lab] = (r, rho, int(ok.sum()))
    print(f"  {lab:<16}{int(ok.sum()):>9,}{r:>12.3f}{rho:>11.3f}")

print("\n  Split by whether the two screens used the SAME concentration window:")
print(f"  {'measure':<16}{'same window':>14}{'different':>12}{'drop':>9}")
for col, lab in [("auc_like", "AUC-like"), ("v1.0", "VIAB@1uM")]:
    a, b = J[f"{col}_1"], J[f"{col}_2"]
    ok = np.isfinite(a) & np.isfinite(b)
    rs = []
    for sel in (J.same_window & ok, (~J.same_window) & ok):
        rs.append(np.corrcoef(a[sel], b[sel])[0, 1] if sel.sum() > 100 else np.nan)
    print(f"  {lab:<16}{rs[0]:>14.3f}{rs[1]:>12.3f}{rs[0]-rs[1]:>9.3f}")

print("\n" + "=" * 80)
print("VERDICT")
print("=" * 80)
if "VIAB@1uM" in res and "AUC-like" in res:
    v, a = res["VIAB@1uM"][0], res["AUC-like"][0]
    print(f"  VIAB@1uM r = {v:.3f}   AUC-like r = {a:.3f}   difference {v-a:+.3f}")
    print("  The key comparison is the 'drop' column above: a measure that is window-independent")
    print("  by construction should lose little when the two screens used different windows.")
J.to_parquet("fixedconc_cross.parquet", index=False)
print("\nwrote fixedconc_cross.parquet")
