---
title: "P4. The correction changes the answers but does not improve them. An information limit, not a modelling bug."
status: result, 2026-09-16. P4 was pre-registered in docs/01 section 4 and amended to a hurdle model in docs/03 section 4. Code: tools/p4{,b,c,d}.py, cure_em.py
date: 2026-09-16
---

# 0. Decision

The pre-registered P4 test is met: corrected and standard models produce materially different
sensitivity rankings (Spearman 0.51 to 0.75, against a bar of < 0.95). However, no corrected arm
predicts potency better than plain ridge regression on GDSC's own extrapolated LN_IC50. I report
that as the result and have not tried to work around it.

Combined with `docs/05`, the conclusion is that this is an information limit and not a modelling
bug. A better estimator cannot recover potency information that was never measured.

# 1. Arms

| Arm | Description |
|---|---|
| STANDARD | ridge on GDSC's LN_IC50, all pairs (what the field does) |
| TOBIT | right-censored gaussian likelihood at log(MAX_CONC) (as pre-registered) |
| HURDLE | P(identified) x potency \| identified, CI-weighted (the `docs/03` amendment) |
| CURE-EM | mixture of a responder probability and a censored potency for responders |

The features are 422 mutation and tissue features plus 100 expression PCs. Evaluation is on
held-out cell lines, against uncontaminated ground truth (the profile-likelihood IC50 on identified
pairs only).

# 2. Results

## 2.1 Untuned (`p4.py`)

| Metric | STANDARD | TOBIT | HURDLE |
|---|---|---|---|
| potency Spearman (identified) | 0.303 | 0.290 | 0.247 |
| detection AUROC | 0.757 | 0.735 | 0.756 |
| precision@10 | 0.500 | 0.400 | 0.400 |

The hurdle's potency head trains on about 160 samples where STANDARD gets about 750, and every arm
shared `alpha = 50`. That puts the hurdle at a disadvantage that says nothing about the method, so
this run was not final and I repeated it with per-arm tuning.

## 2.2 Tuned (`p4b.py`)

| Metric | STANDARD | HURDLE | CURE (L-BFGS) |
|---|---|---|---|
| potency Spearman | 0.318 | 0.303 | 0.167 |
| detection AUROC | 0.766 | 0.766 | 0.664 |
| precision@10 | 0.400 | 0.500 (p = 0.0056) | 0.400 |

Tuning closed most of the hurdle's potency gap (0.247 to 0.303), and the hurdle now has the best
precision@10, the metric most relevant to decisions. STANDARD still leads on potency rank.

## 2.3 Circularity check (`p4c.py`)

Potency was scored against my profile-likelihood IC50, and the POINT label also comes from my fit,
which could make the evaluation circular. I re-scored against GDSC's own LN_IC50.

| Scoring target | STANDARD | HURDLE |
|---|---|---|
| my profile-likelihood IC50 | 0.318 | 0.303 |
| GDSC's own LN_IC50 | 0.406 | 0.340 |

The ordering of the arms is preserved under both targets. STANDARD is trained on GDSC's target, so
scoring against it favours STANDARD, which is the conservative direction for the conclusion drawn
here.

## 2.4 Held-out drugs (`p4c.py`)

This test was pre-registered and had been outstanding. It uses a pan-drug model with GroupKFold by
drug, on 234,130 pairs by 450 features (205 cell and 245 drug).

| Metric | STANDARD | HURDLE |
|---|---|---|
| potency Spearman (identified) | 0.302 | 0.262 |
| detection AUROC | 0.668 | 0.667 |

Potency generalises to unseen drugs about as well as to unseen cell lines (0.30 against 0.32), but
detection falls from 0.766 to 0.668. Predicting whether a new drug will be measurable in a given
cell line is much harder than predicting it for a drug already in the training set.

# 3. Two corrections to the CURE arm

The cure model's poor result in section 2.2 came from two errors of mine, and neither is a property
of the method.

1. Non-convergence (`curecheck.py`). At the 250-iteration budget used in `p4b.py`, 8 of 12 drugs
   had not converged, and 2 of 12 failed even at 2,500. Restarts disagreed in 9 of 12, and gradient
   norms reached 819,661 and 151,778.
2. Over-parameterisation (`sigmafloor.py`). Refitting by EM gave restart agreement in 12/12 (direct
   L-BFGS: 3/12), but sigma was pinned at its lower bound in 7/12 drugs, which I initially read as
   an unidentified mixture. That reading was wrong. With 20 expression PCs instead of 205 features,
   sigma stabilises above the floor in 8/8 drugs and is identical across floors of 0.20, 0.08 and
   0.03. The degeneracy came from 411 parameters on about 750 observations.

Withdrawn: "the cure mixture is not identified by the data." It is identified at an appropriate
dimension. I made the claim from an optimiser artefact.

`p4d.py` re-runs all arms on a reduced, equally sized feature set with EM and adequate iterations.
The result will be appended in section 5 when the run completes.

# 4. Why the correction does not improve prediction

`docs/05` supplies the mechanism. The extrapolated IC50 is ordinally informative: it correlates at
0.867 to 0.890 with bounded measures and produces the same associations with zero sign flips. It
behaves as a crude monotone summary of partial response. STANDARD therefore gets, in effect, 5
times more training data, including the 78% of pairs where a hurdle model can contribute only a
binary bit, and those extrapolated values still carry the ordering.

The corrected models are therefore not wrong. They discard usable ordinal signal in exchange for
semantic validity. For ranking, that is a bad trade. For any statement in concentration units, it
is the only valid option.

# 5. Status

P1 met, P2 met, P3 mixed, P5 met. For P4, the pre-registered comparison is met (the rankings
differ) and the performance claim is negative.

The summary of the project at this point is not that I built a better model. It is that 78% of a
benchmark used by hundreds of papers does not measure what it reports. The ordering survives and
the semantics do not, and no estimator can recover the missing information. The deliverable is a
re-scored benchmark, an evaluation protocol that separates the two kinds of skill, and a
screening-design fix.

---

# 6. P4d: the fair four-arm comparison

This section reports the completed run. All arms use an identical reduced feature set (tissue, the
top 20 driver mutations and 40 expression PCs) with per-arm ridge tuning, and CURE is fitted by EM
with adequate iterations. The evaluation is on a seeded random subset of 50 drugs. The subset was
fixed before any result was seen. CURE-EM costs roughly 100 times as much as the ridge arms, so the
full 149 would not complete.

| Metric | STANDARD (full features) | STANDARD (reduced) | HURDLE | CURE-EM |
|---|---|---|---|---|
| potency Spearman (identified) | 0.288 | 0.304 | 0.285 | 0.251 |
| detection AUROC | 0.765 | 0.765 | 0.757 | 0.713 |
| precision@10 | 0.400 | 0.500 | 0.400 | 0.400 |
| precision@20 | 0.400 | 0.425 | 0.425 | 0.400 |

Paired Wilcoxon tests against STANDARD (reduced), same features:

| Arm | Potency | Detection | prec@10 | prec@20 |
|---|---|---|---|---|
| HURDLE | -0.019 (p = 0.039) | -0.008 (p = 3.4e-4) | -0.100 (p = 0.69) | +0.000 (p = 0.53) |
| CURE-EM | -0.053 (p = 6.0e-4) | -0.052 (p = 1.3e-8) | -0.100 (p = 0.76) | -0.025 (p = 0.76) |

## 6.1 Outcome

Fixing the optimiser helped CURE substantially compared with the non-converged L-BFGS version in
section 2.2 (potency 0.167 to 0.251, detection 0.664 to 0.713). This confirms that the diagnosis in
section 3 was right and that the original CURE number was an artefact. A cure model that is
correctly specified, converged and given the same features still loses to plain ridge on GDSC's
extrapolated LN_IC50.

No censoring-aware arm wins. The result in section 0 stands, now on a properly run comparison.

## 6.2 A result from section 2.2 that does not replicate

`p4b.py` reported that HURDLE beat STANDARD on precision@10 (+0.100, p = 0.0056). Here the same
comparison gives -0.100 at p = 0.69. With k = 10 the metric moves in steps of 0.1, and its median
is unstable across drug subsets. The precision@10 win in p4b should be treated as noise, and no
claim in this project rests on it. Precision@20 is flat for every arm.

This is the sixth claim withdrawn in this project, and the only one that was in the project's
favour before it was withdrawn.
