"""P2 — the load-bearing test, pre-registered in docs/01 Section 4.

If censoring is a per-drug constant, a per-drug intercept absorbs it and the project is a footnote.
The project survives only if, WITHIN a partially-censored drug, censoring depends on cancer type.

Permutation test: shuffle TCGA_DESC labels within each drug, recompute the between-cancer-type
spread in censoring rate, compare to observed. No distributional assumptions.
"""
import numpy as np
import pandas as pd

rng = np.random.default_rng(0)
df = pd.read_excel("GDSC2.xlsx")
df["IC50"] = np.exp(df["LN_IC50"])
df["cens"] = (df["IC50"] > df["MAX_CONC"]).astype(int)
df = df[df["TCGA_DESC"].notna() & (df["TCGA_DESC"] != "UNCLASSIFIED")]

rate = df.groupby("DRUG_NAME")["cens"].mean()
partial = rate[(rate > 0.05) & (rate < 0.95)].index
print(f"drugs total {df.DRUG_NAME.nunique()}, partially censored (5-95%): {len(partial)}")
print(f"curves in scope: {df[df.DRUG_NAME.isin(partial)].shape[0]:,}\n")

NPERM = 2000
rows = []
for d in partial:
    s = df[df.DRUG_NAME == d]
    vc = s["TCGA_DESC"].value_counts()
    keep = vc[vc >= 10].index                      # need cells per type to estimate a rate
    s = s[s["TCGA_DESC"].isin(keep)]
    if s["TCGA_DESC"].nunique() < 4 or len(s) < 100:
        continue
    obs_rates = s.groupby("TCGA_DESC")["cens"].mean()
    obs_spread = obs_rates.max() - obs_rates.min()
    # weighted SD of per-type rates = a spread statistic robust to unequal n
    w = s["TCGA_DESC"].value_counts().reindex(obs_rates.index).values
    obs_sd = np.sqrt(np.average((obs_rates.values - s["cens"].mean())**2, weights=w))

    lab = s["TCGA_DESC"].values.copy()
    cens = s["cens"].values
    null = np.empty(NPERM)
    for i in range(NPERM):
        rng.shuffle(lab)
        t = pd.DataFrame({"l": lab, "c": cens}).groupby("l")["c"].mean()
        ww = pd.Series(lab).value_counts().reindex(t.index).values
        null[i] = np.sqrt(np.average((t.values - cens.mean())**2, weights=ww))
    p = (1 + (null >= obs_sd).sum()) / (NPERM + 1)
    rows.append(dict(drug=d, n=len(s), n_types=s["TCGA_DESC"].nunique(),
                     overall=s["cens"].mean(), spread=obs_spread,
                     obs_sd=obs_sd, null_sd=null.mean(), p=p,
                     lo_type=obs_rates.idxmin(), lo=obs_rates.min(),
                     hi_type=obs_rates.idxmax(), hi=obs_rates.max()))

r = pd.DataFrame(rows).sort_values("p")
m = len(r)
# Benjamini-Hochberg
r["q"] = (r["p"].values * m / np.arange(1, m + 1)).clip(max=1)
r["q"] = r["q"][::-1].cummin()[::-1]

print(f"drugs tested: {m}")
print(f"significant at q < 0.05: {(r.q < 0.05).sum()} / {m} "
      f"= {100*(r.q < 0.05).mean():.1f}%")
print(f"median observed spread (max-min censoring rate across cancer types): "
      f"{r.spread.median():.3f}")
print(f"median observed SD {r.obs_sd.median():.4f} vs median permuted SD {r.null_sd.median():.4f}"
      f"  -> ratio {r.obs_sd.median()/r.null_sd.median():.2f}x\n")

print("Top 12 by significance:")
cols = ["drug", "n", "n_types", "overall", "lo_type", "lo", "hi_type", "hi", "p", "q"]
print(r[cols].head(12).to_string(index=False, float_format=lambda v: f"{v:.3g}"))

print("\nLeast significant 5 (sanity — some drugs SHOULD be flat):")
print(r[cols].tail(5).to_string(index=False, float_format=lambda v: f"{v:.3g}"))
