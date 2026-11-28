---
title: "P4 — the correction changes the answers but does not improve them. An information limit, not a modelling bug."
status: RESULT, 2026-09-16. P4 pre-registered in docs/01 §4, amended to a hurdle model in docs/03 §4. Code: tools/p4{,b,c,d}.py, cure_em.py
date: 2026-09-16
---

# 0. Decision

> **The pre-registered P4 test PASSES** — corrected and standard models produce materially
> different sensitivity rankings (Spearman **0.51–0.75**, bar was < 0.95).
> **But no corrected arm predicts potency better than plain ridge regression on GDSC's own
> extrapolated LN_IC50.** That is reported as the result, not worked around.
>
> Combined with `docs/05`, the conclusion is that **this is an information limit, not a modelling
> bug.** Potency information that was never measured cannot be recovered by a better estimator.

# 1. Arms

| arm | description |
|---|---|
| **STANDARD** | ridge on GDSC's LN_IC50, all pairs — what the field does |
| **TOBIT** | right-censored gaussian likelihood at log(MAX_CONC) — as pre-registered |
| **HURDLE** | P(identified) × potency \| identified, CI-weighted — the `docs/03` amendment |
| **CURE-EM** | mixture: responder probability + censored potency for responders |

Features: 422 mutation/tissue + 100 expression PCs. Evaluation on **held-out cell lines**, against
uncontaminated ground truth (profile-likelihood IC50 on identified pairs only).

# 2. Results

## 2.1 Untuned (`p4.py`) — and why it was not the final word

| | STANDARD | TOBIT | HURDLE |
|---|---|---|---|
| potency Spearman (identified) | **0.303** | 0.290 | 0.247 |
| detection AUROC | 0.757 | 0.735 | 0.756 |
| precision@10 | **0.500** | 0.400 | 0.400 |

The hurdle's potency head trains on ~160 samples where STANDARD gets ~750, and every arm shared
`alpha = 50`. That is a handicap, not a finding, so the run was repeated with per-arm tuning.

## 2.2 Tuned (`p4b.py`)

| | STANDARD | HURDLE | CURE (L-BFGS) |
|---|---|---|---|
| potency Spearman | **0.318** | 0.303 | 0.167 |
| detection AUROC | 0.766 | 0.766 | 0.664 |
| precision@10 | 0.400 | **0.500** (p = 0.0056) | 0.400 |

Tuning closed most of the hurdle's potency gap (0.247 → 0.303) and it now **wins precision@10**,
the most decision-relevant metric. STANDARD still leads on potency rank.

## 2.3 Circularity check (`p4c.py`) — the evaluation is not rigged

Potency was scored against **my** profile-likelihood IC50, and the POINT label also comes from my
fit. Re-scored against GDSC's own LN_IC50:

| scoring target | STANDARD | HURDLE |
|---|---|---|
| my profile-likelihood IC50 | 0.318 | 0.303 |
| GDSC's own LN_IC50 | 0.406 | 0.340 |

**Arm ordering preserved under both.** STANDARD is trained on GDSC's target, so scoring against it
favours STANDARD — the conservative direction for the conclusion being drawn.

## 2.4 Held-out DRUGS (`p4c.py`) — pre-registered and previously outstanding

Pan-drug model, GroupKFold by drug, 234,130 pairs × 450 features (205 cell + 245 drug):

| | STANDARD | HURDLE |
|---|---|---|
| potency Spearman (identified) | 0.302 | 0.262 |
| detection AUROC | **0.668** | 0.667 |

Potency generalises to unseen drugs about as well as to unseen cell lines (0.30 vs 0.32), but
**detection collapses from 0.766 to 0.668** — predicting whether a *new* drug will be measurable in
a given cell line is much harder than for a drug already in the training set.

# 3. Two self-corrections on the CURE arm

**The cure model's poor showing in §2.2 was my fault, twice, and neither failure is a property of
the method.**

1. **Non-convergence** (`curecheck.py`). At the 250-iteration budget used in `p4b.py`, **8 of 12
   drugs had not converged**; 2 of 12 failed even at 2,500; restarts disagreed in 9 of 12; gradient
   norms reached 819,661 and 151,778.
2. **Over-parameterisation** (`sigmafloor.py`). Refitting by **EM** gave restart agreement in
   **12/12** (direct L-BFGS: 3/12), but σ pinned at its lower bound in 7/12 drugs — which I
   initially read as an unidentified mixture. **That reading was wrong.** With 20 expression PCs
   instead of 205 features, **σ stabilises above the floor in 8/8 drugs and is identical across
   floors of 0.20, 0.08 and 0.03.** The degeneracy was 411 parameters on ~750 observations.

> **WITHDRAWN: "the cure mixture is not identified by the data."** It is identified at an
> appropriate dimension. The claim was made from an optimiser artefact.

`p4d.py` re-runs all arms on a reduced, equally-sized feature set with EM and adequate iterations.
**Result appended in §5 when it completes.**

# 4. Why the correction does not win — the mechanism

`docs/05` supplies it. Extrapolated IC50 is **ordinally informative**: it correlates 0.867–0.890
with bounded measures and produces the same associations with zero sign flips. It behaves as a
crude monotone summary of partial response. STANDARD therefore gets, in effect, **5× more training
data** — including the 78% of pairs where a hurdle model can only contribute a binary bit — and
those fabricated values still carry the ordering.

So the corrected models are not *wrong*; they are **discarding usable ordinal signal in exchange
for semantic validity.** For ranking, that is a bad trade. For any statement in concentration
units, it is the only valid option.

# 5. Status

P1 **PASS** · P2 **PASS** · P3 **MIXED** · **P4: pre-registered comparison PASSES (rankings differ),
performance claim NEGATIVE** · P5 **PASS**.

The honest headline is not "we built a better model." It is:

> **78% of a benchmark used by hundreds of papers does not measure what it reports. The ordering
> survives; the semantics do not; and no estimator can recover the missing information. The
> deliverable is a re-scored benchmark, an evaluation protocol that separates the two kinds of
> skill, and a screening-design fix.**

---

# 6. P4d — the fair four-arm comparison, completed

All arms on an **identical reduced feature set** (tissue + top-20 driver mutations + 40 expression
PCs), per-arm ridge tuning, and CURE fitted by **EM** with adequate iterations. Evaluated on a
**seeded random subset of 50 drugs** (the subset was fixed before any result was seen; CURE-EM costs
roughly 100× the ridge arms, so the full 149 would not complete).

| | STANDARD (full feats) | STANDARD (reduced) | HURDLE | CURE-EM |
|---|---|---|---|---|
| potency Spearman (identified) | 0.288 | **0.304** | 0.285 | 0.251 |
| detection AUROC | 0.765 | **0.765** | 0.757 | 0.713 |
| precision@10 | 0.400 | 0.500 | 0.400 | 0.400 |
| precision@20 | 0.400 | 0.425 | 0.425 | 0.400 |

Paired Wilcoxon vs STANDARD (reduced), same features:

| arm | potency | detection | prec@10 | prec@20 |
|---|---|---|---|---|
| HURDLE | −0.019 (p = 0.039) | −0.008 (p = 3.4e-4) | −0.100 (p = 0.69) | +0.000 (p = 0.53) |
| CURE-EM | −0.053 (p = 6.0e-4) | −0.052 (p = 1.3e-8) | −0.100 (p = 0.76) | −0.025 (p = 0.76) |

## 6.1 Verdict

**Fixing the optimiser helped CURE substantially** — potency 0.167 → 0.251, detection 0.664 → 0.713
versus the broken L-BFGS version in §2.2 — which confirms that §3's diagnosis was right and that the
original CURE number was an artefact. **But a correctly-specified, converged, fairly-featured cure
model still loses to plain ridge on GDSC's extrapolated LN_IC50.**

No censoring-aware arm wins. The result in §0 stands, now on a properly-run comparison.

## 6.2 A number from §2.2 that does NOT replicate

`p4b.py` reported HURDLE beating STANDARD on precision@10 (+0.100, p = 0.0056). **Here the same
comparison gives −0.100 at p = 0.69.** With k = 10 the metric moves in steps of 0.1 and its median
is unstable across drug subsets. **The p4b precision@10 win should be treated as noise**, and no
claim in this project rests on it. Precision@20 is flat for every arm.

> This is the sixth claim withdrawn in this project, and the only one that was in the project's favour
> before being withdrawn.
