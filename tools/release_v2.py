"""Version 2 of the re-scored GDSC2 table, with clinical exposure from Liston and Davis (2017).

release.py annotates clinical exposure with a hand-entered Cmax table (40 drugs, no per-drug
citation). The manuscript uses Liston & Davis, Clin Cancer Res 2017;23:3489-98, Tables 1-2
(53 GDSC2 drugs; tools/p5_liston.py). This script replaces the exposure columns with that source
so the released table matches the paper. Every other column is unchanged.

Reads data/work/GDSC2_rescored.parquet and data/work/p5_liston*.{parquet,csv} and writes only to
data/. data/work/ is not modified, so the verification scripts keep reading the analysed copy.

Run from data/work/.
"""
import numpy as np
import pandas as pd

R = pd.read_parquet("GDSC2_rescored.parquet")
L = pd.read_parquet("p5_liston.parquet")[["SANGER_MODEL_ID", "DRUG_ID", "cmax_liston", "cmax_free"]]
n0 = len(R)
R = R.drop(columns=["cmax_uM", "screen_covers_cmax"]).merge(L, on=["SANGER_MODEL_ID", "DRUG_ID"], how="left")
assert len(R) == n0
R = R.rename(columns={"cmax_liston": "cmax_uM", "cmax_free": "cmax_free_uM"})
R["cmax_source"] = np.where(R.cmax_uM.notna(), "Liston & Davis 2017 Clin Cancer Res 23:3489, Tables 1-2", None)
R["screen_covers_cmax"] = np.where(R.cmax_uM.notna(), R.max_conc_uM >= R.cmax_uM, pd.NA)
R["ic50_above_cmax"] = np.where(R.cmax_uM.notna(), R.gdsc_ic50_uM > R.cmax_uM, pd.NA)
for col in ("screen_covers_cmax", "ic50_above_cmax"):
    R[col] = R[col].astype("boolean")
print(f"rows {len(R):,}; with Cmax {R.cmax_uM.notna().sum():,} curves, {R.loc[R.cmax_uM.notna(), 'DRUG_NAME'].nunique()} drugs")
u = R[R.cmax_uM.notna()]
print(f"IC50 above Cmax: unidentified {u[~u.ic50_is_concentration].ic50_above_cmax.mean():.3f}, "
      f"identified {u[u.ic50_is_concentration].ic50_above_cmax.mean():.3f}   (paper: 0.840 / 0.251)")
R.to_parquet("../GDSC2_rescored.parquet", index=False)
R.to_csv("../GDSC2_rescored.csv.gz", index=False, compression="gzip")

g = pd.read_csv("p5_liston_perdrug.csv")
g = g.rename(columns={"ident": "share_identified", "cmax": "cmax_uM", "top": "median_top_conc_uM",
                      "med_ic50": "median_gdsc_ic50_uM", "n": "curves", "top_over_cmax": "top_conc_over_cmax"})
g["screened_below_cmax"] = g.top_conc_over_cmax < 1
g["below_cmax_and_blind"] = g.screened_below_cmax & (g.share_identified < 0.05)
g = g.sort_values("top_conc_over_cmax")
g.to_csv("../screening_design.csv", index=False)
print(f"screening design: {int(g.screened_below_cmax.sum())} of {len(g)} drugs screened below Cmax; "
      f"of those, < 5% identified: {', '.join(g[g.below_cmax_and_blind].DRUG_NAME)}")
print("wrote ../GDSC2_rescored.parquet, ../GDSC2_rescored.csv.gz, ../screening_design.csv")

# public variant: GDSC's terms (Sanger DepMap data usage policy) grant a non-transferable right
# to use the data for internal research, so the public table carries only derived columns.
# GDSC's own IC50/AUC (and 1 - AUC) are dropped; tools/join_gdsc.py adds them back from a local
# copy of GDSC2_fitted_dose_response_27Oct23.xlsx.
import os
os.makedirs("../public", exist_ok=True)
P = R.drop(columns=["gdsc_ic50_uM", "gdsc_auc", "auc_response"])
P.to_csv("../public/GDSC2_rescored_public.csv.gz", index=False, compression="gzip")
print(f"wrote ../public/GDSC2_rescored_public.csv.gz ({len(P):,} rows, {P.shape[1]} columns): "
      + ", ".join(P.columns))
