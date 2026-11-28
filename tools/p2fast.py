"""P2, vectorised. Same test as p2.py, bincount instead of pandas groupby.

Pre-registered in docs/01 Section 4: within a partially-censored drug, does censoring rate
depend on cancer type beyond chance? If not, the project is a footnote and dies.
"""
import numpy as np
import pandas as pd

rng = np.random.default_rng(0)
NPERM = 5000

df = pd.read_excel("GDSC2.xlsx")
df["IC50"] = np.exp(df["LN_IC50"])
df["cens"] = (df["IC50"] > df["MAX_CONC"]).astype(np.float64)
df = df[df["TCGA_DESC"].notna() & (df["TCGA_DESC"] != "UNCLASSIFIED")]

rate = df.groupby("DRUG_NAME")["cens"].mean()
partial = rate[(rate > 0.05) & (rate < 0.95)].index
print(f"drugs total {df.DRUG_NAME.nunique()}, partially censored (5-95%): {len(partial)}")
print(f"curves in scope: {int(df.DRUG_NAME.isin(partial).sum()):,}\n")


def spread_sd(cens, codes, k, w, mean):
    """weighted SD of per-group censoring rates, vectorised over permutations"""
    sums = np.bincount(codes, weights=cens, minlength=k)
    rates = sums / w
    return np.sqrt(np.average((rates - mean) ** 2, weights=w))


rows = []
for d in partial:
    s = df[df.DRUG_NAME == d]
    vc = s["TCGA_DESC"].value_counts()
    s = s[s["TCGA_DESC"].isin(vc[vc >= 10].index)]
    if s["TCGA_DESC"].nunique() < 4 or len(s) < 100:
        continue
    codes, types = pd.factorize(s["TCGA_DESC"])
    cens = s["cens"].to_numpy()
    k = len(types)
    w = np.bincount(codes, minlength=k).astype(float)
    mean = cens.mean()

    obs_rates = np.bincount(codes, weights=cens, minlength=k) / w
    obs_sd = spread_sd(cens, codes, k, w, mean)

    null = np.empty(NPERM)
    perm = cens.copy()
    for i in range(NPERM):
        rng.shuffle(perm)
        null[i] = spread_sd(perm, codes, k, w, mean)
    p = (1 + int((null >= obs_sd).sum())) / (NPERM + 1)

    lo, hi = int(obs_rates.argmin()), int(obs_rates.argmax())
    rows.append(dict(drug=d, n=len(s), n_types=k, overall=mean,
                     spread=obs_rates.max() - obs_rates.min(),
                     obs_sd=obs_sd, null_sd=null.mean(), p=p,
                     lo_type=types[lo], lo=obs_rates[lo],
                     hi_type=types[hi], hi=obs_rates[hi]))

r = pd.DataFrame(rows).sort_values("p").reset_index(drop=True)
m = len(r)
q = r["p"].to_numpy() * m / np.arange(1, m + 1)
r["q"] = np.minimum.accumulate(q[::-1])[::-1].clip(max=1)

print(f"drugs tested: {m}")
print(f"significant at q < 0.05: {int((r.q < 0.05).sum())} / {m} = {100*(r.q<0.05).mean():.1f}%")
print(f"median spread (max-min censoring rate across cancer types): {r.spread.median():.3f}")
print(f"median obs SD {r.obs_sd.median():.4f} vs permuted {r.null_sd.median():.4f} "
      f"-> {r.obs_sd.median()/r.null_sd.median():.2f}x\n")

cols = ["drug", "n", "n_types", "overall", "lo_type", "lo", "hi_type", "hi", "p", "q"]
print("Top 12 by significance:")
print(r[cols].head(12).to_string(index=False, float_format=lambda v: f"{v:.3g}"))
print("\nLeast significant 5 (sanity — some drugs should be flat):")
print(r[cols].tail(5).to_string(index=False, float_format=lambda v: f"{v:.3g}"))
r.to_csv("p2_results.csv", index=False)
print("\nwrote p2_results.csv")
