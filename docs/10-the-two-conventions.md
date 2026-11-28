---
title: "GDSC extrapolates and CCLE caps. Applied to identical curves, capping inflates false positives 1.8 times under a t-test and attenuates effect sizes by half in heavily censored drugs."
status: result, 2026-09-17. Not pre-registered; follows from docs/05. Code: tools/{convention,cap_pathology,cap_ranktest,cap_recovery_rank,cap_recovery_rank2,cap_attenuation}.py
date: 2026-09-17
---

# 0. Question and design

The field's two main pharmacogenomic resources handle an incomplete dose-response curve
differently:

- GDSC extrapolates an IC50 beyond the tested range (`docs/03`: 77.6% of curves).
- CCLE caps incomplete curves at the maximum tested concentration (8 uM), as noted in
  npj Precision Oncology 2024.

Both choices can be justified, and nobody has compared them, because each convention normally
arrives attached to a different experiment. Here they can be separated by applying both rules to the
same GDSC2 curves. There are four encodings of identical data:

| Arm | Rule |
|---|---|
| EXTRAP | GDSC's published LN_IC50 |
| CAP | min(IC50, MAX_CONC), which is CCLE's rule |
| CAPNaN | keep only established IC50s, drop the rest |
| EMAXOBS | 1 - minimum observed viability (bounded, model-free) |

Capping changes the value for 72.3% of curves (verified). After capping, the median drug has 78.0%
of its curves sharing one identical capped value (IQR 42.2% to 98.1%).

An earlier version of this line said 91%. That figure was written from assumption and not from the
script's output, which had been cut off by a `tail`; measured directly it is 78.0%. The two other
numbers in this section (72.3%, and the SD collapse from 0.592 to 0.203 in section 1) were
re-verified against the data and are exact.

# 1. Statistical consequence: false positives under the t-test

The null test permutes mutation labels within drug, which destroys any association and preserves
the response distribution. It uses 10,618 tests and three seeds, and both conventions see the same
permuted labels.

| Test | EXTRAP | CAP | EMAXOBS | Inflation (CAP) |
|---|---|---|---|---|
| Welch t | 5.11% | 9.18% | 5.52% | 1.80x |
| Mann-Whitney | 4.86% | 4.96% | 4.85% | 1.02x |

The expected rate under the null is 5.00%.

At FDR q < 0.05 the t-test yields 363 false positives out of 10,618 pure-noise tests under capping,
against 1 under extrapolation.

The mechanism was confirmed directly. Capping collapses the censored curves onto a point mass, which
shrinks the within-group variance that a t-test divides by:

- the median per-drug SD of log10 IC50 falls from 0.592 to 0.203 (66% smaller);
- for drugs more than 90% censored it falls from 0.470 to 0.049 (90% smaller);
- the extra discoveries concentrate where the collapse is largest: CAP-only hits come from drugs
  with median censoring 0.910, against 0.665 for hits that both conventions find
  (Mann-Whitney p = 2.8e-77).

A rank-based test removes the inflation completely. Capping is therefore not invalid in itself. It
is invalid in combination with the parametric tests (t-tests, linear models) that this literature
routinely uses.

# 2. Informational consequence: attenuated effect sizes

Capping also attenuates effect sizes, and a change of test does not repair this. The comparison
uses Mann-Whitney (calibrated under both conventions) and the tie-aware rank effect size
A = P(mutant more sensitive) + 0.5 P(tie), across 33,811 drug-gene tests:

| Among 2,416 tests significant under either convention | |
|---|---|
| median \|A - 0.5\|, EXTRAP | 0.1577 |
| median \|A - 0.5\|, CAP | 0.1145 (ratio 0.726) |
| capping attenuates the effect in | 75.8% of them |
| paired Wilcoxon | p = 1.6e-220 |

The attenuation scales with censoring, as the mechanism predicts:

| Drug censoring | n | \|A - 0.5\| EXTRAP | CAP | Ratio |
|---|---|---|---|---|
| <= 50% | 485 | 0.1631 | 0.1608 | 0.985 |
| 50 to 75% | 571 | 0.1607 | 0.1442 | 0.897 |
| 75 to 90% | 696 | 0.1587 | 0.1062 | 0.669 |
| 90 to 97% | 664 | 0.1505 | 0.0705 | 0.468 |

Genome-wide, capping also detects fewer associations: 558 against 791 at q < 0.05, with 311/500
top-hit agreement and a Spearman of signed z of +0.826.

# 3. Two corrections made during this analysis

3.1. A median-based direction estimator made capping look far worse than it is. The first pass
scored the direction of an effect by a difference of medians. Under capping, more than 50% of both
groups can sit exactly at the cap, so both medians equal MAX_CONC and the difference is zero. The
direction is then recorded as wrong when it is in fact undefined. That produced results that looked
very bad, such as BRAF/PLX-4720 at p = 7.1e-49 in the "wrong" direction. With a tie-aware rank
effect size all three conventions get 15/15 canonical directions correct. The earlier conclusion,
"capping recovers known biology worse", is withdrawn as stated; the deficit is attenuation, not
direction.

3.2. The canonical set is not representative. On the 15 canonical associations CAP produced better
p-values than EXTRAP (mean signed -log10 p 19.97 against 15.14). Genome-wide it produces fewer
significant hits (558 against 791). The canonical set is a small subset with very strong effects,
where capping's tie correction helps; across 33,811 tests, attenuation dominates. Conclusions drawn
from a few textbook examples would have been wrong here.

# 4. Recommendations

1. With capped data, do not use a t-test or a linear model. The false-positive rate is 1.8 times
   nominal and survives FDR correction 363 times in 10,618 pure-noise tests. Use rank-based
   statistics.
2. Even with a rank test, capped data attenuate effect sizes, by about 27% overall and by more than
   half for drugs above 90% censoring. Capped data can show whether an association exists, but not
   how large it is.
3. Extrapolation has the opposite profile: it is calibrated under both tests and preserves effect
   sizes better, but the values are not concentrations (`docs/05`).
4. `CAPNaN`, which drops censored curves entirely, is the worst option: 50 significant associations
   genome-wide against 791, and 6/14 canonical hits under the original scoring. Deleting the
   censored curves does not solve the missing-data problem.

# 5. Relevance beyond GDSC

This is the first like-for-like comparison of the two conventions, because it is the first done on
identical curves. The result does not show that one resource is wrong. It shows that the two main
resources encode the same experimental limitation in ways that have opposite statistical failure
modes. Anyone who pools them, or ports a method from one to the other, inherits both.

---

# 6. Applicability to CCLE (an estimate)

Sections 1 and 2 applied CCLE's rule to GDSC's curves. That isolates the convention but leaves one
question open, which is whether CCLE's point mass is large. CCLE screens to 8 uM. Using GDSC's own
measured IC50s as the reference:

| | |
|---|---|
| GDSC-established IC50s that lie above 8 uM | 16.0% (8,587 of 53,772) |
| across all 240,324 curves, reported IC50 above 8 uM | 68.5% |
| GDSC curves screened to >= 8 uM (163,060 curves, 204 drugs): share establishing an IC50 | 22.3% |

A CCLE-style 8 uM ceiling would leave roughly 78% of curves censored and capped, nearly the same as
GDSC2's own 77.6% at its own ceilings. An 8 uM ceiling is not generous relative to where these
IC50s fall.

This is an estimate from GDSC curves, not a measurement on CCLE. CCLE uses a different assay,
cell-line panel and drug set, and its own censoring rate could differ. The estimate does establish
that the point mass created by capping is unlikely to be small. The t-test problem in section 1 is
therefore expected to apply wherever a capped response variable is analysed parametrically.

Direct measurement on CCLE is the obvious next test and is not done here: the DepMap portal is
behind a Cloudflare challenge and the figshare mirror carries CRISPR data rather than drug data.
This is recorded as a gap.

---

# 7. Size of the downstream literature (Europe PMC, live queries)

| Query | Hits |
|---|---|
| GDSC cited at all | 7,026 |
| GDSC + biomarker discovery | 4,038 |
| GDSC + CCLE (pooled; the transport finding in `docs/07`) | 1,948 |
| GDSC + IC50 + machine/deep learning | 1,665 |
| "drug response prediction" + IC50 | 682 |
| GDSC + "drug response prediction" | 607 |
| GDSC + "area under the dose-response curve" | 227 |

Hits for GDSC + "drug response prediction" grew from 15 (2018) to 43 (2021), 85 (2023) and
121 (2025), with 120 already in a partial 2026. The affected literature is still accelerating.

These are estimates of scope, not a claim that every hit is affected: a paper that uses AUC, or
uses GDSC only for cell-line annotation, is untouched. What is supported precisely is the following.
For any analysis whose target is GDSC's LN_IC50 across all pairs, 77.6% of that target was never
measured (`docs/03`) and aggregate performance is inflated by up to +0.157 Spearman (`docs/04`).
Pooling with CCLE inherits the failure modes of both conventions (sections 1 and 2, `docs/07`).
