"""Add GDSC's own published values to the public re-scored table.

The public table (GDSC2_rescored_public.csv.gz) carries only derived columns, because GDSC's data
usage policy does not grant redistribution. Download GDSC2_fitted_dose_response_27Oct23.xlsx from
Cell Model Passports (cellmodelpassports.sanger.ac.uk/downloads) and run:

  python join_gdsc.py GDSC2_rescored_public.csv.gz GDSC2_fitted_dose_response_27Oct23.xlsx out.csv.gz

Adds gdsc_ic50_uM (exp(LN_IC50)), gdsc_auc (AUC) and auc_response (1 - AUC), keyed on
SANGER_MODEL_ID and DRUG_ID, plus ic50_above_cmax where a Cmax is available.
"""
import sys

import numpy as np
import pandas as pd

pub, gdsc, out = sys.argv[1:4]
R = pd.read_csv(pub)
G = pd.read_excel(gdsc)[["SANGER_MODEL_ID", "DRUG_ID", "LN_IC50", "AUC"]]
G["gdsc_ic50_uM"] = np.exp(G.LN_IC50).round(4)
G["gdsc_auc"] = G.AUC
G["auc_response"] = (1 - G.AUC).round(4)
M = R.merge(G[["SANGER_MODEL_ID", "DRUG_ID", "gdsc_ic50_uM", "gdsc_auc", "auc_response"]],
            on=["SANGER_MODEL_ID", "DRUG_ID"], how="left")
M["ic50_above_cmax"] = np.where(M.cmax_uM.notna(), M.gdsc_ic50_uM > M.cmax_uM, pd.NA)
print(f"{len(M):,} rows; GDSC values matched for {M.gdsc_ic50_uM.notna().mean():.1%}")
M.to_csv(out, index=False)
