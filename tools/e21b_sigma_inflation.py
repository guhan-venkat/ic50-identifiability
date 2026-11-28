"""E21 follow-up (docs/13 E21, "that direction is reported"): if the noise model is too small by the
factor E21 measured on replicate plates, what happens to the unidentified share?

Writes sigma_hill_x{factor}.npy (sigma_hill.npy times the E21 ratio of robust z SDs, real over
simulated) for hillfit.py, then reads hillfit.py's output and reports the unidentified share and
interval widths on the released curves. Run from data/work/ after e21_replicate_calibration.py:
  python ../../tools/e21b_sigma_inflation.py write      -> sigma file
  python ../../tools/hillfit.py sigma_hill_x.npy hillfit_hs_x.parquet
  python ../../tools/e21b_sigma_inflation.py report     -> e21b_sigma_inflation.csv
"""
import sys

import numpy as np
import pandas as pd

T = pd.read_csv("e21_calibration.csv")
f = T.z_robust_sd.iloc[0] / T.z_robust_sd.iloc[1]
if sys.argv[1] == "write":
    np.save("sigma_hill_x.npy", np.load("sigma_hill.npy") * f)
    print(f"wrote sigma_hill_x.npy (factor {f:.4f})")
else:
    rel = pd.read_parquet("GDSC2_rescored.parquet", columns=["SANGER_MODEL_ID", "DRUG_ID", "state", "ic50_ci_width_log10"])
    h = pd.read_parquet("hillfit_hs_x.parquet")
    top = h.ic50_ci_hi.max()
    h["state_x"] = np.where(h.no_ic50_compatible, "UNINFORMATIVE", np.where(h.ic50_ci_hi >= top - 1e-9, "LOWER", "POINT"))
    m = rel.merge(h[["SANGER_MODEL_ID", "DRUG_ID", "state_x", "ic50_ci_lo", "ic50_ci_hi"]], on=["SANGER_MODEL_ID", "DRUG_ID"])
    w = (m.ic50_ci_hi - m.ic50_ci_lo)[m.state_x == "POINT"]
    rows = [dict(statistic="sigma inflation factor (E21 real / simulated robust SD of z)", value=f),
            dict(statistic="curves", value=len(m)),
            dict(statistic="unidentified share, primary sigma", value=(m.state != "POINT").mean()),
            dict(statistic="unidentified share, inflated sigma", value=(m.state_x != "POINT").mean()),
            dict(statistic="primary-identified curves still identified", value=(m.state_x[m.state == "POINT"] == "POINT").mean()),
            dict(statistic="primary-unidentified curves now identified", value=(m.state_x[m.state != "POINT"] == "POINT").mean()),
            dict(statistic="identified, inflated sigma: median interval width log10", value=float(np.median(w))),
            dict(statistic="identified, inflated sigma: share narrower than tenfold", value=float((w < 1).mean())),
            dict(statistic="identified, primary: share narrower than tenfold", value=float((m.ic50_ci_width_log10[m.state == "POINT"] < 1).mean()))]
    R = pd.DataFrame(rows)
    print(R.to_string(index=False))
    R.to_csv("e21b_sigma_inflation.csv", index=False)
