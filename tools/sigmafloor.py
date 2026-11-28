"""Check whether the CURE mixture's scale parameter sigma is identified or runs to its floor.

Fits use 20 expression PCs (the question is about sigma, not about prediction skill), 50 EM
iterations and three lower bounds on sigma.

If sigma follows the floor downward, the likelihood prefers sigma -> 0: the model accounts for
"responder beyond the tested range" by shrinking the responder class to a spike. That is what a
mixture the data cannot identify looks like, and it is consistent with there being no LOWER
curves (docs/03).
"""
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
import cure_em as CE

P = pd.read_parquet("expr_pcs.parquet").iloc[:, :20]
X = ((P - P.mean()) / P.std().replace(0, 1)).fillna(0).astype(np.float32)

cls = pd.read_parquet("classified.parquet")
cls = cls[cls.SANGER_MODEL_ID.isin(X.index)].copy()
cls["ident"] = (cls["state"] == "POINT").astype(int)
cls["true_lic50"] = 0.5 * (cls["ic50_ci_lo"] + cls["ic50_ci_hi"])
cls["log_maxconc"] = np.log10(cls["MAX_CONC"])

cand = cls.groupby("DRUG_NAME").agg(n=("ident", "size"), k=("ident", "sum"))
cand = cand[(cand.n >= 400) & (cand.k >= 80) & (cand.k <= cand.n - 80)]
drugs = cand.sort_values("n", ascending=False).head(8).index

FLOORS = (0.20, 0.08, 0.03)
print(f"{'drug':<20}" + "".join(f"{'sigma@'+str(f):>14}" for f in FLOORS) + "   result")
print("-" * 82)
chase = 0
for d in drugs:
    s = cls[cls.DRUG_NAME == d]
    xi = X.loc[s.SANGER_MODEL_ID].to_numpy(np.float32)
    ident = s["ident"].to_numpy(); T = s["log_maxconc"].to_numpy()
    y = np.where(ident == 1, s["true_lic50"].to_numpy(), T)
    sig = []
    for fl in FLOORS:
        CE.S_MIN = fl
        _, _, sg, _, _ = CE.cure_em(xi, y, ident == 1, T, iters=50)
        sig.append(sg)
    CE.S_MIN = 0.20
    # sigma within 25% of every floor counts as following the floor
    c = all(abs(sv - fl) < 0.25 * fl for sv, fl in zip(sig, FLOORS))
    chase += c
    print(f"{d[:19]:<20}" + "".join(f"{v:>14.4f}" for v in sig)
          + f"   {'follows the floor' if c else 'stabilises above floor'}")
print(f"drugs whose sigma tracks the floor: {chase}/{len(drugs)}")
