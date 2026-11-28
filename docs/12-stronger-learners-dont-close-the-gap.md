---
title: "a stronger learner does not close the gap to the reliability ceiling. Ridge = gradient boosting > MLP, and all sit near 39% of it."
status: RESULT, 2026-09-17. Code: tools/models_strong.py
date: 2026-09-17
---

# 0. The objection this answers

Every model in `docs/06` was ridge or logistic regression. The obvious objection to the whole
ceiling argument is that ridge is weak, so the gap between achieved performance (≈0.32) and the
reliability ceiling (0.885, `docs/08` §7) says more about the estimator than about the data.

Four learners, **identical features** (205: tissue, cancer type, top-40 driver mutations, MSI,
mutational burden, ploidy, 100 expression PCs), identical held-out-cell-line folds, 133 drugs with
≥250 curves and ≥60 identified pairs. Scored on the uncontaminated target: profile-likelihood IC50,
identified pairs only.

# 1. Result

| learner | potency Spearman | % of the 0.885 ceiling | detection AUROC |
|---|---|---|---|
| **RIDGE** | **0.345** | **39%** | **0.761** |
| GBM (histogram gradient boosting) | 0.338 | 38% | 0.759 |
| MLP (128→32) | 0.272 | 31% | 0.722 |
| GBM classifier (detection head) | — | — | 0.741 |

Paired Wilcoxon against ridge:

| | potency | detection |
|---|---|---|
| GBM | −0.007 (**p = 0.594**, not significant) | −0.001 (p = 1.1e-4) |
| MLP | **−0.073 (p = 1.6e-16)** | −0.039 (p = 5.8e-21) |

> **Gradient boosting is statistically indistinguishable from ridge; the MLP is clearly worse.
> The best learner reaches 39% of the ceiling, leaving a gap of 0.540.**

# 2. What this does and does not establish

**Establishes:** within the per-drug regime, **model class is not the binding constraint.** A
non-linear learner with access to interactions does not beat a linear one, so the gap to the
ceiling is not an artefact of having used ridge throughout. Either the features do not carry the
information, or the mapping is genuinely hard.

**Does not establish** that no model can do better. Two honest limits:

1. **The MLP is sample-starved, not disproven.** Each per-drug model sees ~750 training rows against
   205 features. That is a bad regime for a neural network, and its deficit is most likely capacity
   mismatch rather than evidence that neural networks cannot help here.
2. **The pan-drug regime is the one modern papers use** — a single model over all ~230,000 pairs,
   sharing information across drugs. That was tested separately in `docs/06` §2.4: pan-drug potency
   Spearman **0.302** against ~0.32 per-drug, with detection collapsing from 0.766 to 0.668.
   **Sharing across drugs did not help either**, though a purpose-built multi-task architecture with
   drug-structure inputs remains untested here.

# 3. Consequence for the project's central claim

`docs/08` §7 withdrew the strong form — *"measurement noise is the binding constraint"* — because
for the well-measured 22.4% the ceiling is 0.885 and models reach ~0.32, which is a large modelling
gap rather than a noise floor.

**This result sharpens that further.** The gap is real and is **not** closed by a stronger
estimator, at least not within the per-drug or simple pan-drug regimes tested. So the honest
statement is:

> Where an IC50 is established, the measurement is good (replicates agree to 1.53×, ρ = 0.783) and
> the ceiling is high (0.885). Models reach 39% of it, and **neither gradient boosting, an MLP, nor
> pan-drug sharing improves on ridge.** The headroom is real but nobody has yet shown how to use it,
> and this project does not either.

That is a more useful statement for the field than either "the data are too noisy" or "just use a
bigger model", and both of those were positions this project held at some point and abandoned on
evidence.

# 4. Status

This was the last outstanding experiment. The full programme — P1, P2, P3, P4, P5, external
validation on GDSC1, reliability ceilings, the two-conventions comparison, the constructive
proposal, and the learner comparison — is complete. See `docs/09` for the synthesis.
