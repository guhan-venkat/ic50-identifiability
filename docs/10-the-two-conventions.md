---
title: "GDSC extrapolates, CCLE caps. Applied to identical curves, capping inflates false positives 1.8x under a t-test and attenuates effect sizes by half in heavily-censored drugs."
status: RESULT, 2026-09-17. Not pre-registered; follows from docs/05. Code: tools/{convention,cap_pathology,cap_ranktest,cap_recovery_rank,cap_recovery_rank2,cap_attenuation}.py
date: 2026-09-17
---

# 0. The question, and why it can be asked cleanly here

The field's two flagship pharmacogenomic resources handle an incomplete dose-response curve
**differently**:

- **GDSC extrapolates** an IC50 beyond the tested range (`docs/03`: 77.6% of curves).
- **CCLE caps** incomplete curves at the maximum tested concentration (8 µM), noted in
  npj Precision Oncology 2024.

Both are defensible, and nobody has compared them, because normally each convention arrives
attached to a different experiment. Here they can be separated: **apply both rules to the same
GDSC2 curves.** Four encodings, identical data:

| arm | rule |
|---|---|
| **EXTRAP** | GDSC's published LN_IC50 |
| **CAP** | min(IC50, MAX_CONC) — CCLE's rule |
| **CAPNaN** | keep only established IC50s, drop the rest |
| **EMAXOBS** | 1 − minimum observed viability (bounded, model-free) |

Capping changes the value for **72.3%** of curves (verified). Afterwards, the median drug has
**78.0%** of its curves sharing one identical capped value (IQR 42.2–98.1%).

*(An earlier version of this line said 91%. That figure was written from assumption rather than
from the script's output, which had been cut off by a `tail`; re-measured directly it is 78.0%.
The two other numbers in this section — 72.3%, and the SD collapse 0.592 → 0.203 in §1 — were
re-verified against the data and are exact.)*

# 1. Statistical consequence — capping breaks the t-test

Null test: permute mutation labels within drug (destroys any association, preserves the response
distribution), 10,618 tests, three seeds, both conventions seeing the same permuted labels.

| test | EXTRAP | CAP | EMAXOBS | inflation (CAP) |
|---|---|---|---|---|
| **Welch t** | 5.11% | **9.18%** | 5.52% | **1.80×** |
| Mann-Whitney | 4.86% | 4.96% | 4.85% | 1.02× |

*(expected 5.00% under the null)*

At FDR q < 0.05 the t-test yields **363 false positives out of 10,618 pure-noise tests under
capping, against 1 under extrapolation.**

**Mechanism, confirmed directly.** Capping collapses the censored curves onto a point mass, which
shrinks the within-group variance a t-test divides by:

- median per-drug SD of log₁₀ IC50: **0.592 → 0.203** (66% smaller)
- for drugs > 90% censored: **0.470 → 0.049** (90% smaller)
- the extra "discoveries" concentrate exactly where collapsing is worst: CAP-only hits come from
  drugs with median censoring **0.910**, vs 0.665 for hits both conventions find
  (Mann-Whitney p = 2.8 × 10⁻⁷⁷)

> **A rank-based test removes the inflation completely.** So capping is not intrinsically invalid —
> it is invalid in combination with the parametric tests (t-tests, linear models) that this
> literature routinely uses.

# 2. Informational consequence — capping attenuates effect sizes, and no test repairs it

With Mann-Whitney (both conventions calibrated) and the tie-aware rank effect size
**A = P(mutant more sensitive) + ½P(tie)**, across 33,811 drug × gene tests:

| among 2,416 tests significant under either convention | |
|---|---|
| median \|A − 0.5\|, EXTRAP | **0.1577** |
| median \|A − 0.5\|, CAP | **0.1145** (ratio **0.726**) |
| capping attenuates the effect in | **75.8%** of them |
| paired Wilcoxon | **p = 1.6 × 10⁻²²⁰** |

**And the attenuation scales with censoring, exactly as the mechanism predicts:**

| drug censoring | n | \|A−0.5\| EXTRAP | CAP | ratio |
|---|---|---|---|---|
| ≤ 50% | 485 | 0.1631 | 0.1608 | **0.985** |
| 50–75% | 571 | 0.1607 | 0.1442 | 0.897 |
| 75–90% | 696 | 0.1587 | 0.1062 | 0.669 |
| **90–97%** | 664 | 0.1505 | 0.0705 | **0.468** |

Genome-wide, capping also detects **fewer** associations: 558 vs 791 at q < 0.05, with 311/500
top-hit agreement and Spearman of signed z = +0.826.

# 3. Two self-corrections inside this analysis

**3.1 A median-based direction estimator made capping look far worse than it is.** The first pass
scored effect *direction* by a median difference. Under capping, >50% of *both* groups can sit
exactly at the cap, so both medians equal MAX_CONC, the difference is zero, and the direction is
recorded as WRONG when it is actually **undefined**. That produced apparently catastrophic results —
BRAF/PLX-4720 at p = 7.1 × 10⁻⁴⁹ in the "wrong" direction. **With a tie-aware rank effect size all
three conventions get 15/15 canonical directions correct.** The earlier verdict — *"capping recovers
known biology worse"* — is **WITHDRAWN as stated**; the real deficit is attenuation, not direction.

**3.2 The canonical set is not representative.** On the 15 canonical associations CAP produced
*better* p-values than EXTRAP (mean signed −log₁₀p 19.97 vs 15.14). Genome-wide it produces
**fewer** significant hits (558 vs 791). The canonical set is a small, very-strong-effect subset
where capping's tie correction helps; across 33,811 tests, attenuation dominates. **Conclusions
drawn from a handful of textbook examples would have been wrong here.**

# 4. What to tell the field

1. **If you cap, do not use a t-test or a linear model.** The false-positive rate is 1.8× nominal
   and survives FDR correction 363 times in 10,618 pure-noise tests. Use rank-based statistics.
2. **Even with a rank test, capped data attenuates effect sizes** — by ~27% overall and by **more
   than half** for drugs above 90% censoring. Use capping to ask *whether* an association exists,
   never to say *how large* it is.
3. **Extrapolation has the opposite profile**: calibrated under both tests, better-preserved effect
   sizes, but the values are not concentrations (`docs/05`).
4. **`CAPNaN` — dropping censored curves entirely — is the worst option of all**: 50 significant
   associations genome-wide versus 791, and 6/14 canonical hits under the original scoring. Missing
   data is not solved by deleting it.

# 5. Why this matters beyond GDSC

This is the first like-for-like comparison of the two conventions, because it is the first done on
identical curves. The result is not "one resource is wrong" — it is that **the two flagship
resources encode the same experimental limitation in ways with opposite statistical failure modes**,
and anyone pooling them, or porting a method between them, inherits both.

---

# 6. Does this actually apply to CCLE? — an estimate, labelled as such

§1–2 applied CCLE's *rule* to GDSC's *curves*. That isolates the convention cleanly but leaves one
question open: is CCLE's point mass actually large? CCLE screens to **8 µM**. Using GDSC's own
measured IC50s as the reference:

| | |
|---|---|
| GDSC-established IC50s that lie above 8 µM | **16.0%** (8,587 of 53,772) |
| across all 240,324 curves, reported IC50 above 8 µM | 68.5% |
| GDSC curves actually screened to ≥ 8 µM (163,060 curves, 204 drugs): share establishing an IC50 | **22.3%** |

> **A CCLE-style 8 µM ceiling would leave roughly 78% of curves censored and capped** — essentially
> identical to GDSC2's own 77.6% at its own ceilings. An 8 µM ceiling is **not generous** relative
> to where these IC50s fall.

**This is an estimate from GDSC curves, not a measurement on CCLE.** CCLE uses a different assay,
cell-line panel and drug set, and its own censoring rate could differ. What it does establish is
that the point mass capping creates is unlikely to be small, so the t-test pathology in §1 is
expected to apply wherever a capped response variable is analysed parametrically.

**Direct measurement on CCLE remains the obvious next test** and is not done here: the DepMap
portal is behind a Cloudflare challenge and the figshare mirror carries CRISPR rather than drug
data. That is a gap, and it is recorded as one rather than papered over.

---

# 7. How much literature sits downstream (Europe PMC, live queries)

| query | hits |
|---|---|
| GDSC cited at all | **7,026** |
| GDSC + biomarker discovery | 4,038 |
| **GDSC + CCLE (pooled — the transport finding in `docs/07`)** | **1,948** |
| GDSC + IC50 + machine/deep learning | **1,665** |
| "drug response prediction" + IC50 | 682 |
| GDSC + "drug response prediction" | 607 |
| GDSC + "area under the dose-response curve" | 227 |

Growth of GDSC + "drug response prediction": **15 (2018) → 43 (2021) → 85 (2023) → 121 (2025)**,
with 120 already in a partial 2026. The affected literature is still accelerating.

**These are scope estimates, not a claim that every hit is affected** — a paper using AUC, or using
GDSC only for cell-line annotation, is untouched. What is precisely supported: for any analysis
whose target is GDSC's LN_IC50 across all pairs, 77.6% of that target was never measured
(`docs/03`), aggregate performance is inflated by up to +0.157 Spearman (`docs/04`), and pooling
with CCLE inherits both conventions' failure modes (§1–2, `docs/07`).
