---
title: "A stronger learner does not close the gap to the reliability ceiling. Ridge and gradient boosting are tied, the MLP is worse, and all sit near 39% of the ceiling."
status: result, 2026-09-17. Code: tools/models_strong.py
date: 2026-09-17
---

# 0. Objection addressed

Every model in `docs/06` was ridge or logistic regression. The obvious objection to the whole
ceiling argument is that ridge is weak. On that view, the gap between achieved performance (about
0.32) and the reliability ceiling (0.885, `docs/08` section 7) says more about the estimator than
about the data.

I compared four learners on identical features and identical held-out-cell-line folds. There are
205 features: tissue, cancer type, top-40 driver mutations, MSI, mutational burden, ploidy and 100
expression PCs. The comparison covers 133 drugs with at least 250 curves and at least 60 identified
pairs. The learners were scored on the uncontaminated target, the profile-likelihood IC50 on
identified pairs only.

# 1. Result

| Learner | Potency Spearman | % of the 0.885 ceiling | Detection AUROC |
|---|---|---|---|
| Ridge | 0.345 | 39% | 0.761 |
| GBM (histogram gradient boosting) | 0.338 | 38% | 0.759 |
| MLP (hidden layers of 128 and 32) | 0.272 | 31% | 0.722 |
| GBM classifier (detection head) | - | - | 0.741 |

Paired Wilcoxon against ridge:

| | Potency | Detection |
|---|---|---|
| GBM | -0.007 (p = 0.594, not significant) | -0.001 (p = 1.1e-4) |
| MLP | -0.073 (p = 1.6e-16) | -0.039 (p = 5.8e-21) |

Gradient boosting is statistically indistinguishable from ridge, and the MLP is clearly worse. The
best learner reaches 39% of the ceiling, leaving a gap of 0.540.

# 2. What the result establishes and what it does not

The result establishes that, within the per-drug regime, model class is not the binding constraint.
A non-linear learner with access to interactions does not beat a linear one, so the gap to the
ceiling is not an artefact of having used ridge throughout. Either the features do not carry the
information, or the mapping is hard to learn.

It does not establish that no model can do better. There are two limits:

1. The MLP is sample-starved, which is not the same as being shown not to work. Each per-drug model
   sees about 750 training rows against 205 features. That is a bad regime for a neural network, and
   its deficit is most likely a capacity mismatch and not evidence that neural networks cannot help
   here.
2. The pan-drug regime is the one modern papers use: a single model over all of about 230,000
   pairs, sharing information across drugs. It was tested separately in `docs/06` section 2.4, where
   pan-drug potency Spearman was 0.302 against about 0.32 per-drug, and detection fell from 0.766
   to 0.668. Sharing across drugs did not help either, though a purpose-built multi-task
   architecture with drug-structure inputs remains untested here.

# 3. Consequence for the project's central claim

`docs/08` section 7 withdrew the strong form of the claim, "measurement noise is the binding
constraint". The reason was that for the well-measured 22.4% the ceiling is 0.885 and models reach
about 0.32, which is a large modelling gap and not a noise floor.

The present result goes one step further. The gap is real and is not closed by a stronger
estimator, at least not within the per-drug or simple pan-drug regimes tested. The statement that
the evidence supports is therefore the following.

Where an IC50 is established, the measurement is good (replicates agree to 1.53-fold, Spearman
0.783) and the ceiling is high (0.885). Models reach 39% of it, and none of gradient boosting, an
MLP or pan-drug sharing improves on ridge. The headroom is real, but nobody has yet shown how to use
it, and this project does not either.

That statement is more useful for the field than either "the data are too noisy" or "just use a
bigger model". I held both of those positions at some point in this project and gave each up on the
evidence.

# 4. Status

This was the last outstanding experiment. The full programme is complete: P1, P2, P3, P4, P5,
external validation on GDSC1, reliability ceilings, the two-conventions comparison, the constructive
proposal, and the learner comparison. See `docs/09` for the synthesis.
