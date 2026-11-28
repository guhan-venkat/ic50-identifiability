"""P5 re-run on a citable Cmax source (closes the weakest link named in docs/05 §6.3).

The original P5 used a hand-entered table of approximate total plasma Cmax for 40 drugs with no
per-drug citation. Liston & Davis (Clin Cancer Res 2017;23:3489-98, Table 1 and Table 2) tabulate
Cmax at the highest recommended clinical dose for every FDA-approved small-molecule oncology drug,
sourced from the product label or a single selected primary PK study, with active metabolites
listed separately. Parsed from the article HTML (PMC5511563), saved as ext/liston_ccr2017.html.

1. agreement of the hand table with Liston where both exist
2. P5 on every GDSC2 drug in Liston: share of IC50s above Cmax, identified vs not; 3x sweep
3. free-drug sensitivity using Liston's plasma protein binding
4. the screening-design table: drugs screened below Cmax AND almost never identified
Run from data/work/.
"""
import re

import numpy as np
import pandas as pd
from scipy import stats as st

T = pd.read_html("ext/liston_ccr2017.html")
L = pd.concat([T[0], T[1]], ignore_index=True)
L["cmax"] = pd.to_numeric(L["Cmax (uM)"], errors="coerce")
L = L.dropna(subset=["cmax"])
norm = lambda s: re.sub(r"[^A-Z0-9]", "", str(s).upper())
L["k"] = L["Generic Name"].map(norm)
# Liston lists bleomycin Cmax as 1,000,000 ng/mL (706 uM) after 15 mg/m2, implausible by orders
# of magnitude and almost certainly a units error in the source table; excluded, not corrected.
L = L[L.k != "BLEOMYCIN"]


def binding(s):
    """plasma protein binding string -> bound fraction (midpoint of ranges), NaN if unknown."""
    s = str(s).replace("–", "-").replace("�", "-")
    nums = [float(x) for x in re.findall(r"\d+(?:\.\d+)?", s)]
    if not nums or "negligible" in s.lower():
        return 0.0 if "negligible" in s.lower() else np.nan
    return np.mean(nums[:2]) / 100.0


L["bound"] = L["Protein binding"].map(binding)
ALIAS = {"RAPAMYCIN": "SIROLIMUSRAPAMYCIN", "5FLUOROURACIL": "FLUOROURACIL5FU",
         "5AZACYTIDINE": "AZACITIDINE", "ZOLEDRONATE": "ZOLEDRONICACID",
         "CRIZOTINIB": "CRIZOTLNIB", "TAMOXIFEN": "TAMOXIFENCITRATE", "FLUDARABINE": "2FARAA",
         "SN38": "SN38"}
# where Liston lists two regimens, use the higher Cmax (conservative for "IC50 above Cmax")
LT = L.groupby("k").agg(cmax=("cmax", "max"), bound=("bound", "first"),
                        name=("Generic Name", "first"))

R = pd.read_parquet("GDSC2_rescored.parquet")
R["k"] = R.DRUG_NAME.map(norm).replace(ALIAS)
R = R.join(LT, on="k", rsuffix="_l")
R = R.rename(columns={"cmax": "cmax_liston"})
d = R[R.cmax_liston.notna()].copy()
print(f"GDSC2 drugs with a Liston Cmax: {d.DRUG_NAME.nunique()}  (curves {len(d):,})")

# 1. agreement with the hand table
h = d.groupby("DRUG_NAME").agg(hand=("cmax_uM", "first"), liston=("cmax_liston", "first")).dropna()
ratio = h.hand / h.liston
print(f"\n1. hand table vs Liston, {len(h)} drugs: median ratio hand/Liston {ratio.median():.2f}x; "
      f"within 3x {100*(np.abs(np.log10(ratio)) <= np.log10(3)).mean():.0f}%; "
      f"within 10x {100*(np.abs(np.log10(ratio)) <= 1).mean():.0f}%; "
      f"Spearman {st.spearmanr(h.hand, h.liston).statistic:.3f}")
print("   largest disagreements:")
print((h.assign(ratio=ratio).reindex(ratio.abs().pipe(lambda r: np.abs(np.log10(r)))
       .sort_values(ascending=False).index).head(8)).to_string(float_format=lambda v: f"{v:.3g}"))

# 2. P5 with the citable table
d["above"] = d.gdsc_ic50_uM > d.cmax_liston
idn = d.ic50_is_concentration
print(f"\n2. IC50 above clinical Cmax (Liston):  identified {100*d[idn].above.mean():.1f}%   "
      f"not identified {100*d[~idn].above.mean():.1f}%   all {100*d.above.mean():.1f}%")
for mult in (3.0, 1 / 3):
    a = (d[idn].gdsc_ic50_uM > d[idn].cmax_liston * mult).mean()
    b = (d[~idn].gdsc_ic50_uM > d[~idn].cmax_liston * mult).mean()
    print(f"   Cmax x{mult:.2f}: identified {100*a:.1f}%   not identified {100*b:.1f}%")
# per-drug version (each drug counts once)
pdg = d.groupby("DRUG_NAME").apply(lambda s: pd.Series({
    "above_ident": s[s.ic50_is_concentration].above.mean() if s.ic50_is_concentration.sum() >= 5 else np.nan,
    "above_unident": s[~s.ic50_is_concentration].above.mean() if (~s.ic50_is_concentration).sum() >= 5 else np.nan}))
pp = pdg.dropna()
print(f"   per drug (both groups >= 5 curves, {len(pp)} drugs): median above-Cmax identified "
      f"{100*pp.above_ident.median():.1f}% vs not {100*pp.above_unident.median():.1f}%; "
      f"higher when unidentified in {100*(pp.above_unident > pp.above_ident).mean():.0f}% of drugs, "
      f"Wilcoxon p = {st.wilcoxon(pp.above_unident - pp.above_ident).pvalue:.2g}")

# 3. free-drug sensitivity
d["cmax_free"] = d.cmax_liston * (1 - d.bound)
f = d.dropna(subset=["cmax_free"])
f = f[f.cmax_free > 0]
print(f"\n3. against FREE Cmax ({f.DRUG_NAME.nunique()} drugs with binding data): identified "
      f"{100*(f[f.ic50_is_concentration].gdsc_ic50_uM > f[f.ic50_is_concentration].cmax_free).mean():.1f}%"
      f"   not identified {100*(f[~f.ic50_is_concentration].gdsc_ic50_uM > f[~f.ic50_is_concentration].cmax_free).mean():.1f}%")

# 4. screening design
g = d.groupby("DRUG_NAME").agg(ident=("ic50_is_concentration", "mean"),
                               cmax=("cmax_liston", "first"), top=("max_conc_uM", "median"),
                               med_ic50=("gdsc_ic50_uM", "median"), n=("gdsc_ic50_uM", "size"))
g["top_over_cmax"] = g.top / g.cmax
blind = g[(g.top_over_cmax < 1) & (g.ident < 0.05)].sort_values("top_over_cmax")
print(f"\n4. screened below clinical Cmax: {int((g.top_over_cmax < 1).sum())} of {len(g)} drugs; "
      f"of those, < 5% of curves identified (the screen cannot answer): {len(blind)}")
print(blind.to_string(float_format=lambda v: f"{v:.3g}"))
never = g[g.ident < 0.05]
print(f"\n   drugs with < 5% identified: {len(never)} of {len(g)}; median reported IC50 "
      f"{never.med_ic50.median():.1f} uM vs median Cmax {never.cmax.median():.2f} uM "
      f"({(never.med_ic50 / never.cmax).median():.0f}x)")
g.to_csv("p5_liston_perdrug.csv")
d[["SANGER_MODEL_ID", "DRUG_ID", "DRUG_NAME", "cmax_liston", "cmax_free", "above"]].to_parquet(
    "p5_liston.parquet", index=False)
