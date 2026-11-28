"""P1 — pre-registered in docs/01 Section 4.

Prediction: censored fraction recomputed from RAW WELLS matches the summary-file flag within
+/-5 percentage points, and censored curves show <50% viability reduction at MAX_CONC.

The model-free quantity: did the OBSERVED viability ever reach 0.5 inside the tested range?
That needs no curve model at all, so it cannot inherit GDSC's fitting choices.
"""
import numpy as np
import pandas as pd

cur = pd.read_parquet("curves.parquet")
fit = pd.read_excel("GDSC2.xlsx")
fit["IC50"] = np.exp(fit["LN_IC50"])
fit["cens_fitflag"] = fit["IC50"] > fit["MAX_CONC"]

# ---- model-free per-curve summaries --------------------------------------
g = cur.groupby(["SANGER_MODEL_ID", "DRUG_ID"], observed=True)
emp = g.agg(minviab=("viab", "min"), maxconc_obs=("CONC", "max"),
            minconc_obs=("CONC", "min"), npts=("CONC", "size")).reset_index()
# viability at the highest tested concentration
top = (cur.sort_values("CONC").groupby(["SANGER_MODEL_ID", "DRUG_ID"], observed=True)
          .tail(1).rename(columns={"viab": "viab_at_max"}))
emp = emp.merge(top[["SANGER_MODEL_ID", "DRUG_ID", "viab_at_max"]],
                on=["SANGER_MODEL_ID", "DRUG_ID"], how="left")
emp["cens_empirical"] = emp["minviab"] > 0.5

m = fit.merge(emp, on=["SANGER_MODEL_ID", "DRUG_ID"], how="inner")
print(f"curves joined (fitted file <-> raw refit): {len(m):,} of {len(fit):,} fitted, "
      f"{len(emp):,} raw\n")

a = m["cens_fitflag"].mean()
b = m["cens_empirical"].mean()
print("=" * 62)
print(f"  censored by FITTED FLAG (IC50 > MAX_CONC)   : {100*a:.1f}%")
print(f"  censored EMPIRICALLY (viability never <=0.5): {100*b:.1f}%")
print(f"  difference                                  : {100*abs(a-b):.1f} pp"
      f"   -> P1 threshold is 5.0 pp  =>  {'PASS' if abs(a-b)<=0.05 else 'FAIL'}")
print("=" * 62)

agree = (m["cens_fitflag"] == m["cens_empirical"]).mean()
print(f"\nper-curve agreement of the two flags: {100*agree:.1f}%")
ct = pd.crosstab(m["cens_fitflag"], m["cens_empirical"])
ct.index = ["fit: observed", "fit: censored"]
ct.columns = ["emp: reached 50%", "emp: never reached 50%"]
print(ct.to_string())

print("\nSecond half of P1 — do fit-flagged censored curves actually fail to kill?")
for flag, lab in [(True, "fit-flagged CENSORED"), (False, "fit-flagged observed")]:
    s = m[m.cens_fitflag == flag]
    print(f"  {lab:<22} n={len(s):>7,}  median min-viability={s.minviab.median():.3f}  "
          f"median viab at max conc={s.viab_at_max.median():.3f}  "
          f"frac never reaching 50%={100*s.cens_empirical.mean():.1f}%")

print("\nConcentration grids agree? (raw vs fitted-file MAX_CONC)")
r = (m["maxconc_obs"] / m["MAX_CONC"])
print(f"  ratio observed/stated MAX_CONC: median {r.median():.4f}, "
      f"frac within 1%: {100*((r-1).abs()<0.01).mean():.1f}%")
print(f"  points per curve: median {m.npts.median():.0f}, "
      f"range {m.npts.min()}-{m.npts.max()}")

m.to_parquet("p1_joined.parquet", index=False)
print("\nwrote p1_joined.parquet")
