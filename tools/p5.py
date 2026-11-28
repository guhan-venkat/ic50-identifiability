"""P5 — pre-registered in docs/01 Section 4, now aimed at the SHARPENED claim.

The project's conclusion moved: extrapolated IC50 is ordinally informative (rho 0.87-0.89 vs
bounded measures, zero sign flips), so the error is not that the numbers are useless. The error
is SEMANTIC - they are not concentrations, and must not be compared to anything measured in
concentration units.

P5 tests exactly that. For approved oncology drugs with known clinical pharmacokinetics, compare
GDSC's IC50 to the clinically achievable plasma Cmax, split by whether the curve established an
IC50 at all.

Cmax values are approximate TOTAL plasma Cmax at standard adult dosing, taken from the published
clinical pharmacology literature. Total (not free) is deliberate: it is the CONSERVATIVE choice,
since free concentrations are lower, so "IC50 above total Cmax" understates the problem.
A 3-fold sensitivity sweep is reported.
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

print("=" * 88)
print("Is the reported IC50 a clinically reachable concentration?")
print("=" * 88)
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

print("\n" + "=" * 88)
print("Per-drug: what the benchmark implies about clinically achievable activity")
print("=" * 88)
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

print("\n" + "=" * 88)
print("THE SEMANTIC POINT")
print("=" * 88)
never = g[g.frac_ident < 0.05]
print(f"  {len(never)} of {len(g)} approved drugs have <5% of their cell lines yielding an IC50.")
print(f"  For those drugs GDSC still reports a median IC50 of "
      f"{never.med_ic50.median():,.1f} uM against a clinical Cmax of "
      f"{never.cmax.median():.2f} uM")
print(f"  = {(never.med_ic50/never.cmax).median():,.0f}x the achievable concentration.")
print("\n  These are drugs that WORK in patients. The benchmark's number for them is not a")
print("  concentration at all, so any analysis that treats it as one - comparing to exposure,")
print("  computing a therapeutic index, calling a line 'resistant' - is reading an artefact.")
sub = g[g.screen_vs_cmax < 1]
print(f"\n  Drugs never even SCREENED up to their clinical Cmax: {len(sub)} of {len(g)}")
if len(sub):
    print("   ", ", ".join(f"{k} ({r.screen_vs_cmax:.2f}x)" for k, r in sub.iterrows()))
d.to_parquet("p5_cmax.parquet", index=False)
g.to_csv("p5_perdrug.csv")
print("\nwrote p5_cmax.parquet, p5_perdrug.csv")
