---
title: "P3 result: mixed. The pre-registered AUROC threshold was not met (0.720 against 0.80); three unplanned analyses support the claim more strongly than the planned one."
status: Result, 2026-09-16. Pre-registered in docs/01 section 4. Code: tools/{features,p3}.py
date: 2026-09-16
---

# 0. Decision

P3 is mixed. The pre-registered primary prediction, "the censorship classifier achieves
AUROC >= 0.80", was not met: the median AUROC is 0.720. The pre-registered kill condition
(AUROC <= 0.6) was not triggered, so the project continues. I record the stated threshold as not
met and do not reinterpret the prediction after the fact.

The pre-registered secondary prediction, "conventional model performance is markedly worse
restricted to uncensored pairs", was clearly met.

# 1. Setup

Features come from Cell Model Passports: 969 cell lines by 422 features (62 tissue/cancer-type
one-hots, 357 driver-gene flags, MSI, mutational burden, ploidy). Expression is not yet included
(see section 4). All cross-validation is 5-fold over held-out cell lines. 162 drugs qualified (at
least 250 curves, and at least 30 in each class).

# 2. Pre-registered tests

| test | pre-registered threshold | result | outcome |
|---|---|---|---|
| censorship classifier AUROC | >= 0.80 | median 0.720, IQR [0.675, 0.777]; only 29/162 drugs (17.9%) reach 0.80 | not met |
| conventional regression worse on identified pairs | "markedly" | Spearman falls from 0.417 to 0.344; Wilcoxon p = 1.69 x 10^-12 over 159 drugs | met |

Conventional LN_IC50 regression looks about 21% better than it is. A fifth of its apparent rank
skill disappears when the evaluation is restricted to the pairs where an IC50 exists.

# 3. Three unplanned analyses, each stronger than the planned one

## 3.1 The binary flag alone

A regression of LN_IC50 on the binary "uninformative" flag alone, with no biological features,
explains a third of the target:

| | |
|---|---|
| median R2 across 249 drugs | 0.334 |
| mean R2 | 0.315 |
| p90 | 0.582 |
| drugs where the flag alone explains > 50% of LN_IC50 variance | 58 / 249 (23%) |

## 3.2 Apparent skill and censorship predictability

Apparent skill follows censorship predictability. Across the 162 drugs, the Spearman correlation
between censorship AUROC and regression Spearman is +0.676. The drugs on which drug-response
models appear to perform best are the drugs whose censorship status is easiest to predict. This
is the claim of P3, measured directly instead of through the AUROC proxy.

## 3.3 Consistency across drugs

The effect is paired and consistent, and is not driven by a few drugs. The drop from 0.417 to
0.344 is significant at p = 1.7 x 10^-12 by paired Wilcoxon test across 159 drugs.

# 4. The AUROC threshold and the feature set

The 0.80 threshold was pre-registered without specifying a feature set, and it was then tested
with mutation and tissue features only. Transcriptomics is the dominant feature type in this
literature and is absent here, so the threshold may have been tested with a weaker model than it
was set for. Expression features are being added (`expr.py`), and P3 will be re-run and reported
both ways. The mutation-only number stands as recorded, whatever the expression result is.

I state this before seeing the expression result, so that a later improvement cannot be presented
as if it had been the original finding.

# 5. What this result does and does not support

Supported: conventional drug-response models derive a material part of their apparent performance
from predicting whether a curve is informative, and not from predicting potency. Three independent
measurements agree (the secondary test in section 2, section 3.1 and section 3.2).

Not supported: the strong form, "censorship is highly predictable from cell-line biology." At a
median AUROC of 0.720 it is predictable, but only moderately, with the features tested so far.

# 6. Status

P1 is met (`docs/03`) and P2 is met (`docs/02`). P3 is mixed. P4 (amended to a hurdle model,
`docs/03` section 4) and P5 are outstanding.

---

# 7. P3 re-run with expression (`p3b.py`): threshold still not met, claim substantially strengthened

I added 100 expression PCs (from the top 2,000 variable genes of 41,143, in 944 cell lines) to the
422 mutation/tissue features. 161 drugs are comparable.

| metric | mut + tissue | + expression |
|---|---|---|
| censorship AUROC (median) | 0.721 | 0.756 |
| drugs reaching AUROC >= 0.80 | 18.0% | 26.1% |
| regression Spearman, all pairs | 0.418 | 0.539 |
| regression Spearman, identified pairs only | 0.344 | 0.382 |
| inflation (all minus identified) | +0.073 | +0.157 |

The pre-registered AUROC threshold of 0.80 is still not met (0.756). The improvement over the
mutation-only features is real (paired Wilcoxon p = 7.7 x 10^-14) but does not reach the stated
threshold. The primary prediction of P3 is recorded as not met under both feature sets.

## 7.1 Unplanned result on the gain from expression

This result was not planned, and it is the more important one. Adding transcriptomics raised
apparent rank performance by +0.121 (from 0.418 to 0.539). Only +0.038 of that is skill at
predicting potency (from 0.344 to 0.382).

So 69% of the benefit of adding expression data is better prediction of censorship, and not better
prediction of potency. The inflation more than doubled (from +0.073 to +0.157) when the model
improved.

This is the opposite of what one would assume. A stronger feature set does not dilute the
artifact. It exploits the artifact more, because the distinction between flat and responsive
curves is the easiest signal in the target and a better model finds it first. Any future
improvement on this benchmark measured against LN_IC50 is therefore suspect by default.

The Spearman correlation between censorship AUROC and apparent regression skill remains strongly
positive, at +0.586 (it was +0.676).
