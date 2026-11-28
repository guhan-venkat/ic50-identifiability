"""Build the deliverable: a re-scored GDSC2 with validity annotations.

One row per (cell line, drug) curve, carrying what the data actually support:
  state            POINT = an IC50 is established; UNINFORMATIVE = it is not
  ic50_*           profile-likelihood interval on log10 IC50 (uM), only where established
  emax_obs         observed maximum effect within the tested range (bounded, model-free)
  auc_response     1 - GDSC AUC (bounded, in-range)
  screen_covers_cmax  whether the screen reached the drug's clinical Cmax
  ic50_is_concentration  the single flag a user needs: may this number be read as a concentration?
"""
import numpy as np
import pandas as pd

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
dec = pd.read_parquet("decomposed.parquet")[
    ["SANGER_MODEL_ID", "DRUG_ID", "minviab", "viab_at_max", "drop", "slope"]]
hs = pd.read_parquet("hillfit_hs.parquet")[
    ["SANGER_MODEL_ID", "DRUG_ID", "ic50_ci_lo", "ic50_ci_hi", "no_ic50_compatible",
     "einf", "hill", "log_ec50"]].rename(columns={
        "ic50_ci_lo": "hs_lo", "ic50_ci_hi": "hs_hi", "no_ic50_compatible": "hs_noic50",
        "einf": "hs_einf", "hill": "hs_hill", "log_ec50": "hs_logec50"})

R = cls.merge(dec, on=["SANGER_MODEL_ID", "DRUG_ID"], how="left") \
       .merge(hs, on=["SANGER_MODEL_ID", "DRUG_ID"], how="left")

# primary state uses the Hill-residual sigma (docs/03 Section 3.3)
top = R["hs_hi"].max()
R["state_primary"] = np.where(R["hs_noic50"], "UNINFORMATIVE",
                       np.where(R["hs_hi"] >= top - 1e-9, "LOWER", "POINT"))
R["emax_obs"] = (1.0 - R["minviab"].clip(0, 1.2)).round(4)
R["auc_response"] = (1.0 - R["AUC"]).round(4)
R["ic50_log10_lo"] = np.where(R.state_primary == "POINT", R["hs_lo"].round(3), np.nan)
R["ic50_log10_hi"] = np.where(R.state_primary == "POINT", R["hs_hi"].round(3), np.nan)
R["ic50_ci_width_log10"] = (R["ic50_log10_hi"] - R["ic50_log10_lo"]).round(3)
R["cmax_uM"] = R["DRUG_NAME"].map(CMAX)
R["screen_covers_cmax"] = np.where(R["cmax_uM"].notna(), R["MAX_CONC"] >= R["cmax_uM"], np.nan)
R["gdsc_ic50_uM"] = R["IC50"].round(4)
R["ic50_is_concentration"] = R["state_primary"] == "POINT"

out = R[["SANGER_MODEL_ID", "CELL_LINE_NAME", "TCGA_DESC", "DRUG_ID", "DRUG_NAME",
         "PUTATIVE_TARGET", "PATHWAY_NAME", "MIN_CONC", "MAX_CONC",
         "gdsc_ic50_uM", "AUC",
         "state_primary", "ic50_is_concentration",
         "ic50_log10_lo", "ic50_log10_hi", "ic50_ci_width_log10",
         "emax_obs", "auc_response", "minviab", "viab_at_max",
         "hs_einf", "hs_hill", "cmax_uM", "screen_covers_cmax"]].copy()
out = out.rename(columns={"state_primary": "state", "MIN_CONC": "min_conc_uM",
                          "MAX_CONC": "max_conc_uM", "AUC": "gdsc_auc",
                          "hs_einf": "einf_fitted", "hs_hill": "hill_fitted"})
out.to_csv("GDSC2_rescored.csv.gz", index=False, compression="gzip")
out.to_parquet("GDSC2_rescored.parquet", index=False)

print("=" * 72)
print("GDSC2 RE-SCORED — deliverable")
print("=" * 72)
print(f"  rows (cell line x drug curves): {len(out):,}")
print(f"  cell lines {out.SANGER_MODEL_ID.nunique():,}   drugs {out.DRUG_NAME.nunique()}")
print(f"\n  state:")
for s, n in out.state.value_counts().items():
    print(f"    {s:<15} {n:>8,}  = {100*n/len(out):5.1f}%")
print(f"\n  IC50 readable as a concentration: {int(out.ic50_is_concentration.sum()):,}"
      f" = {100*out.ic50_is_concentration.mean():.1f}%")
pt = out[out.state == "POINT"]
print(f"  of those, CI narrower than 10-fold: {100*(pt.ic50_ci_width_log10 < 1).mean():.1f}%"
      f"  ({int((pt.ic50_ci_width_log10 < 1).sum()):,} rows = "
      f"{100*(pt.ic50_ci_width_log10 < 1).sum()/len(out):.1f}% of the benchmark)")
print(f"\n  bounded measures present for ALL rows: emax_obs, auc_response")
print(f"  drugs with clinical Cmax annotated: {out[out.cmax_uM.notna()].DRUG_NAME.nunique()}")
print(f"\n  file sizes:")
import os
for f in ("GDSC2_rescored.csv.gz", "GDSC2_rescored.parquet"):
    print(f"    {f:<28} {os.path.getsize(f)/1e6:.1f} MB")

print("\n  Per-drug usability, worst 10 (approved drugs only):")
ap = out[out.cmax_uM.notna()]
g = ap.groupby("DRUG_NAME").agg(n=("state", "size"),
                                pct=("ic50_is_concentration", lambda s: 100 * s.mean()))
print(g.sort_values("pct").head(10).to_string(float_format=lambda v: f"{v:.1f}"))
