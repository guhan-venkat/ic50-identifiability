"""P5 (pre-registered in docs/01 Section 4): GDSC IC50 against clinical plasma Cmax.

Extrapolated IC50s are ordinally informative (rho 0.87 to 0.89 against bounded measures, zero
sign flips) but they are not concentrations, so they should not be compared with anything
measured in concentration units. For approved oncology drugs with known clinical
pharmacokinetics, this compares GDSC's IC50 with the clinically achievable plasma Cmax, split by
whether the curve identifies an IC50.

Cmax values are approximate total plasma Cmax at standard adult dosing, taken from the published
clinical pharmacology literature. Free concentrations are lower than total, so "IC50 above total
Cmax" is the conservative count. A 3-fold sensitivity sweep is reported.
"""
import numpy as np
import pandas as pd

# drug -> approximate total plasma Cmax in micromolar at standard dosing
CMAX = {
    "Gefitinib": 0.8, "Erlotinib": 4.0, "Osimertinib": 0.5, "Afatinib": 0.05,
    "Lapatinib": 4.0, "Dabrafenib": 2.5, "Trametinib": 0.03, "Selumetinib": 4.0,
    "Crizotinib": 0.8, "Olaparib": 15.0, "Talazoparib": 0.05, "Niraparib": 2.0,
    "Rucaparib": 5.0, "Palbociclib": 0.2, "Ribociclib": 2.0, "Venetoclax": 3.0,
    "Dasatinib": 0.2, "Nilotinib": 3.0, "Bosutinib": 0.3, "Axitinib": 0.07,
    "Sorafenib": 20.0, "Vorinostat": 1.5, "Bortezomib": 0.1, "Temozolomide": 60.0,
    "Docetaxel": 3.5, "Paclitaxel": 5.0, "Vinorelbine": 1.0, "Vinblastine": 0.5,
    "Epirubicin": 7.0, "Irinotecan": 4.0, "Oxaliplatin": 4.0, "5-Fluorouracil": 150.0,
    "Cyclophosphamide": 150.0, "Tamoxifen": 0.4, "Alpelisib": 5.0, "Ibrutinib": 0.3,
    "Temsirolimus": 1.0, "Rapamycin": 0.05, "Lenalidomide": 2.0, "Vismodegib": 25.0,
}

cls = pd.read_parquet("classified.parquet")
cls["ident"] = cls["state"] == "POINT"
d = cls[cls.DRUG_NAME.isin(CMAX)].copy()
d["cmax"] = d["DRUG_NAME"].map(CMAX)
d["ic50_over_cmax"] = d["IC50"] / d["cmax"]
d["maxconc_over_cmax"] = d["MAX_CONC"] / d["cmax"]
print(f"approved drugs with clinical PK: {d.DRUG_NAME.nunique()}   curves: {len(d):,}\n")

print("reported IC50 against clinical Cmax")
for lab, sub in [("IC50 IDENTIFIED", d[d.ident]), ("NOT identified", d[~d.ident]), ("all", d)]:
    ab = (sub.ic50_over_cmax > 1).mean()
    print(f"  {lab:<18} n={len(sub):>7,}   IC50 above clinical Cmax: {100*ab:5.1f}%"
          f"   median IC50/Cmax {sub.ic50_over_cmax.median():>8.2f}x"
          f"   p90 {sub.ic50_over_cmax.quantile(.9):>9.1f}x")

print("\n  3-fold sensitivity sweep on the Cmax values (they are approximate):")
for mult, lab in [(3.0, "Cmax x3 (generous)"), (1.0, "Cmax as listed"), (1 / 3, "Cmax /3 (free-drug-like)")]:
    ai = (d[d.ident].ic50_over_cmax / mult > 1).mean()
    an = (d[~d.ident].ic50_over_cmax / mult > 1).mean()
    print(f"    {lab:<26} identified {100*ai:5.1f}%   not identified {100*an:5.1f}%")

print("\nper drug, the 18 with the lowest identified share")
g = (d.groupby("DRUG_NAME")
       .agg(n=("ident", "size"), frac_ident=("ident", "mean"),
            cmax=("cmax", "first"), maxconc=("MAX_CONC", "median"),
            med_ic50=("IC50", "median"),
            pct_above=("ic50_over_cmax", lambda s: 100 * (s > 1).mean()))
       .sort_values("frac_ident"))
g["screen_vs_cmax"] = g["maxconc"] / g["cmax"]
show = g.head(18)
print(f"  {'drug':<18}{'%ident':>8}{'Cmax uM':>9}{'maxtest':>9}{'test/Cmax':>10}"
      f"{'med IC50':>10}{'%IC50>Cmax':>11}")
for k, r in show.iterrows():
    print(f"  {k[:17]:<18}{100*r.frac_ident:>8.1f}{r.cmax:>9.3g}{r.maxconc:>9.3g}"
          f"{r.screen_vs_cmax:>10.2f}{r.med_ic50:>10.3g}{r.pct_above:>11.1f}")

never = g[g.frac_ident < 0.05]
print(f"\n  {len(never)} of {len(g)} approved drugs have <5% of their cell lines yielding an IC50.")
print(f"  For those drugs the median reported IC50 is "
      f"{never.med_ic50.median():,.1f} uM against a clinical Cmax of "
      f"{never.cmax.median():.2f} uM")
print(f"  (median ratio {(never.med_ic50/never.cmax).median():,.0f}x).")
sub = g[g.screen_vs_cmax < 1]
print(f"\n  drugs with a top tested concentration below clinical Cmax: {len(sub)} of {len(g)}")
if len(sub):
    print("   ", ", ".join(f"{k} ({r.screen_vs_cmax:.2f}x)" for k, r in sub.iterrows()))
d.to_parquet("p5_cmax.parquet", index=False)
g.to_csv("p5_perdrug.csv")
print("\nwrote p5_cmax.parquet, p5_perdrug.csv")
