---
title: "Reliability ceilings, and a correction. The ceiling depends on the quantity predicted; see section 7, which supersedes sections 0 and 3."
status: result, 2026-09-16. Not pre-registered; follows from the GDSC1 replication. Sections 0 and 3 are superseded by section 7. Code: tools/{ceiling,within_rep,rep_ic50}.py
date: 2026-09-16
---

# 0. Result

Plate replicates are the same drug and the same cell lines measured twice by the same lab with the
same assay on different plates. They agree at within-drug Spearman rho = 0.572 (53,441 replicate
pairs, 262 drugs). Across assays (GDSC1 against GDSC2) the agreement falls to rho = 0.428.

Reliability bounds prediction: no predictor can correlate with a measurement beyond sqrt(rho).
Drug-response prediction is therefore capped at rho of about 0.756 within a screen and about 0.654
across screens. The best model in this project reaches 0.318, which is 42% of the within-assay
ceiling.

> Superseded by section 7. This section used replicate agreement on mean viability to bound IC50
> prediction, which is a mismatch. Refitting and comparing IC50 to IC50 gives within-drug
> rho = 0.783 and a ceiling of 0.885, so models are at 36% of it. The claim that "measurement noise
> is the binding constraint" is withdrawn for the well-measured subset. Sections 1, 2, 4 and 5
> stand. Sections 0 and 3 are superseded.

# 1. Within-drug reliability

Pooled across drugs, GDSC1 and GDSC2 IC50s correlate at r = 0.885 for established pairs
(`docs/07`). Most of that correlation is between-drug variance (Bortezomib is potent and
Cyclophosphamide is not), which no model needs to predict.

The task given to models is within a drug and across cell lines, that is, to say which lines
respond to a given drug. Within-drug is therefore the right unit, and measured that way reliability
is much lower.

| Comparison | Pooled across drugs | Within drug |
|---|---|---|
| GDSC1 vs GDSC2, established pairs | 0.885 | 0.391 |
| GDSC1 vs GDSC2, all pairs | 0.813 | 0.428 |
| GDSC2 plate replicates (same assay) | 0.694 | 0.572 |

Reporting the pooled figure makes the data look four times more reproducible than they are for the
question being asked.

# 2. Separating noise from assay difference

The comparison of GDSC1 with GDSC2 confounds noise with assay chemistry (Syto60 against
CellTitre-Glo). GDSC2 contains 53,441 (cell line, drug) pairs screened on two or more independent
plates by the same lab with the same protocol and the same assay, which isolates noise.

| Comparison | Within-drug rho | Ceiling sqrt(rho) |
|---|---|---|
| same assay, different plate | 0.572 | 0.756 |
| different assay (GDSC1 vs GDSC2) | 0.428 | 0.654 |
| ratio | 1.34 | |

Most of the unreliability is assay noise, and crossing assays degrades reliability by a further
factor of 1.34. The ceiling is therefore a property of the measurement and not an artefact of
comparing two different screens.

# 3. Model performance relative to the ceiling

The best potency performance in this project, on held-out cell lines and on pairs that establish an
IC50, is Spearman 0.318 (`docs/06` section 2.2).

| Ceiling | Value | Fraction achieved |
|---|---|---|
| within-screen, sqrt(0.572) | 0.756 | 42% |
| cross-screen transport, sqrt(0.428) | 0.654 | 49% |

Models are not at the ceiling, so there is headroom, but the ceiling is low in absolute terms. Any
per-drug Spearman reported above about 0.76 against a single screen should be treated as evidence
of an easier evaluation (pooling drugs, random splits or leakage) and not of a better model.

# 4. Reliability and measurability

Across 73 drugs, the Spearman correlation between the fraction of curves with an established IC50
and the within-drug reliability is -0.122, so the two are close to unrelated. Reliability and
measurability are different axes, and the two failure modes are independent:

- Bortezomib: 92.6% of its curves establish an IC50, yet its within-drug reliability is 0.119. It
  kills nearly every line, so there is almost no true between-line variance for a replicate to
  agree about. Measurability is high and the information is near zero.
- Dabrafenib: only 5.4% of its curves establish an IC50, but among those the reliability is 0.870.
  This is a small, informative subset (BRAF-mutant lines).

A drug can be well measured and uninformative, or barely measured and highly informative. Any
curation of this benchmark needs both axes, and `GDSC2_rescored` now carries them.

# 5. Caveats

- Plate replicates share cell-line stock, passage and batch, so they understate true biological
  variability. The value rho = 0.572 is therefore an optimistic estimate of reliability, and the
  ceiling is an optimistic upper bound.
- The replicate statistic here is computed on mean viability across the dose series, not on a
  refitted IC50, because most replicate instances have too few points to refit independently.
- The sqrt(rho) ceiling is the classical attenuation bound and assumes classical measurement error.

# 6. Contribution to the project

The thesis is no longer only that "78% of the benchmark does not measure what it reports". It now
includes a quantified information budget:

1. 22.4% of curves establish the quantity they report (`docs/03`).
2. Of the ordering that survives, reliability caps any predictor at rho of about 0.76 (this
   document).
3. Models currently reach 42% of that.
4. Nothing transports across screens except an established IC50 (`docs/07`).

---

# 7. Correction: the ceiling depends on the quantity predicted, and section 0 overstated it

Section 2 computed replicate agreement on mean viability across the dose series, an AUC-like
quantity, and then used it to bound IC50 prediction. That is a mismatch, and it made the ceiling
look tighter than it is. I refitted each of 231,587 plate-replicate instances separately and
compared IC50 to IC50 (`rep_ic50.py`).

| Replicate statistic | n | Within-drug rho | Ceiling sqrt(rho) |
|---|---|---|---|
| mean viability, all replicate pairs (section 2) | 53,441 | 0.572 | 0.756 |
| IC50 vs IC50, both replicates establishing one | 9,273 | 0.783 | 0.885 |
| cross-assay (GDSC1 vs GDSC2), all pairs | 104,623 | 0.428 | 0.654 |

Two further figures support this. Replicates agree on identification status in 90.3% of the 53,441
pairs. Where both establish an IC50, the pooled agreement is r = 0.927 with a median difference of
0.184 log10 units (a factor of 1.53). That is much tighter than the factor of 2.2 seen across
assays.

## 7.1 Ceiling by task

| Task | Relevant reliability | Ceiling | Achieved | % of ceiling |
|---|---|---|---|---|
| predict an AUC-like response over all pairs | 0.572 | 0.756 | | |
| predict IC50 among pairs that establish one | 0.783 | 0.885 | 0.318 | 36% |
| transport across screens | 0.428 | 0.654 | | |

The potency metric used throughout `docs/06` is the middle row. The correct comparison is therefore
0.318 against a ceiling of 0.885, which is 36% of the ceiling and not the 42% stated in section 3.

## 7.2 Consequence for the noise claim

Withdrawn: "the binding constraint on this field is measurement noise, not model capacity." For the
well-measured 22.4% of curves, reliability is 0.783 and models reach 0.318. That is a large
modelling gap and not a noise floor. Noise is the binding constraint for the other 77.6% and for
cross-screen transport (ceiling 0.654), but not for the task the field reports.

The corrected statement is narrower and still useful:

1. Where an IC50 is established, the measurement is good (replicates agree within a factor of 1.53,
   rho = 0.783) and models are far from its ceiling, so there is headroom.
2. Where it is not established, no estimator helps (`docs/06`).
3. Across screens, transport is capped at 0.654 regardless of model quality.

The measurement is better than I implied, and the models are further from the ceiling than I
implied. Both corrections point the same way: the problem this project identified concerns
semantics and coverage, and not the precision of what was measured.
