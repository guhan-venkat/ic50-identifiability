---
title: "reliability ceilings, and a correction. The right ceiling depends on the quantity predicted; see Section 7, which supersedes Sections 0 and 3."
status: RESULT, 2026-09-16. Not pre-registered; follows from the GDSC1 replication. Sections 0 and 3 SUPERSEDED by Section 7. Code: tools/{ceiling,within_rep,rep_ic50}.py
date: 2026-09-16
---

# 0. The result

> The same drug, the same cell lines, measured twice **by the same lab with the same assay on
> different plates**, agree at **within-drug Spearman ρ = 0.572** (53,441 replicate pairs, 262
> drugs). Across assays (GDSC1 vs GDSC2) it falls to **ρ = 0.428**.
>
> Reliability bounds prediction: no predictor can correlate with a measurement beyond **√ρ**.
> So drug-response prediction is capped at **ρ ≈ 0.756 within a screen** and **≈ 0.654 across
> screens** — and the best model in this project reaches **0.318, i.e. 42% of the within-assay
> ceiling.**
>
> **SUPERSEDED — see Section 7.** This section used replicate agreement on *mean viability* to
> bound *IC50* prediction, which is a mismatch. Refitting IC50-to-IC50 gives within-drug
> rho = 0.783 and a ceiling of **0.885**, so models sit at **36%** of it, and the claim that
> "measurement noise is the binding constraint" is **withdrawn** for the well-measured subset.
> Sections 1, 2, 4 and 5 stand; Sections 0 and 3 are superseded.

# 1. Why within-drug is the right unit

Pooled across drugs, GDSC1 and GDSC2 IC50s correlate at **r = 0.885** for established pairs
(`docs/07`). That number is mostly **between-drug** variance — Bortezomib is potent, Cyclophosphamide
is not — which no model needs to predict.

The task models are actually given is **within drug, across cell lines**: *which lines respond to
this drug?* Measured that way, reliability collapses:

| | pooled across drugs | **within drug** |
|---|---|---|
| GDSC1 vs GDSC2, established pairs | 0.885 | **0.391** |
| GDSC1 vs GDSC2, all pairs | 0.813 | **0.428** |
| GDSC2 plate replicates (same assay) | 0.694 | **0.572** |

Reporting the pooled figure makes the data look four times more reproducible than it is for the
question being asked.

# 2. Noise or assay difference? — decomposed

The GDSC1/GDSC2 comparison confounds *noise* with *assay chemistry* (Syto60 vs CellTitre-Glo). GDSC2
contains **53,441 (cell line, drug) pairs screened on two or more independent plates** — same lab,
same protocol, same assay — which isolates noise.

| comparison | within-drug ρ | ceiling √ρ |
|---|---|---|
| **same assay, different plate** | **0.572** | **0.756** |
| different assay (GDSC1 vs GDSC2) | 0.428 | 0.654 |
| ratio | 1.34× | |

**Most of the unreliability is assay noise**, with a further 1.34× degradation when crossing
assays. So the ceiling is not an artefact of comparing two different screens — it is a property of
the measurement.

# 3. Where the field sits

Best potency performance in this project, held-out cell lines, on pairs that establish an IC50:
**Spearman 0.318** (`docs/06` §2.2).

| ceiling | value | fraction achieved |
|---|---|---|
| within-screen (√0.572) | 0.756 | **42%** |
| cross-screen transport (√0.428) | 0.654 | 49% |

There is real headroom — models are not at the ceiling — but the ceiling is **low in absolute
terms**, and any per-drug Spearman reported above ~0.76 against a single screen should be treated
as evidence of an easier evaluation (pooling drugs, random splits, or leakage) rather than of a
better model.

# 4. Reliability and measurability are different axes

Spearman(fraction of curves with an established IC50, within-drug reliability) = **−0.122** across
73 drugs — essentially unrelated. The two failure modes are independent:

- **Bortezomib**: 92.6% of its curves establish an IC50, yet within-drug reliability is **0.119** —
  it kills nearly everything, so there is almost no true between-line variance for a replicate to
  agree about. High measurability, near-zero information.
- **Dabrafenib**: only 5.4% establish an IC50, but among those reliability is **0.870** — a small,
  genuinely informative subset (BRAF-mutant lines).

**A drug can be well measured and uninformative, or barely measured and highly informative.** Any
curation of this benchmark needs both axes; `GDSC2_rescored` now carries them.

# 5. Caveats

- Plate replicates share cell-line stock, passage and batch, so they **understate** true biological
  variability. ρ = 0.572 is therefore an **optimistic** estimate of reliability, making the ceiling
  an optimistic upper bound.
- The replicate statistic here is computed on mean viability across the dose series, not on a
  refitted IC50, because most replicate instances have too few points to refit independently.
- √ρ is the classical attenuation bound and assumes classical measurement error.

# 6. What this adds to the project

The thesis is no longer only *"78% of the benchmark does not measure what it reports"*. It is now a
quantified **information budget**:

1. **22.4%** of curves establish the quantity they report (`docs/03`).
2. Of the ordering that survives, reliability caps any predictor at **ρ ≈ 0.76** (here).
3. Models currently reach **42%** of that.
4. Nothing transports across screens except an established IC50 (`docs/07`).

---

# 7. CORRECTION — the ceiling depends on which quantity is being predicted, and §0 overstated it

§2 computed replicate agreement on **mean viability across the dose series** — an AUC-like
quantity — and then used it to bound **IC50** prediction. That is a mismatch, and it made the
ceiling look tighter than it is. Refitting each of **231,587 plate-replicate instances**
separately and comparing IC50 to IC50 (`rep_ic50.py`):

| replicate statistic | n | within-drug ρ | ceiling √ρ |
|---|---|---|---|
| mean viability, all replicate pairs (§2) | 53,441 | 0.572 | 0.756 |
| **IC50 vs IC50, both replicates establishing one** | **9,273** | **0.783** | **0.885** |
| cross-assay (GDSC1 vs GDSC2), all pairs | 104,623 | 0.428 | 0.654 |

Supporting figures: replicates agree on **identification status in 90.3%** of the 53,441 pairs;
where both establish an IC50 the pooled agreement is **r = 0.927** with a median difference of
**0.184 log₁₀ (1.53×)** — much tighter than the 2.2× seen across assays.

## 7.1 Which ceiling applies to what

| task | relevant reliability | ceiling | achieved | % of ceiling |
|---|---|---|---|---|
| predict an AUC-like response over **all** pairs | 0.572 | 0.756 | — | — |
| **predict IC50 among pairs that establish one** | **0.783** | **0.885** | 0.318 | **36%** |
| transport across screens | 0.428 | 0.654 | — | — |

The potency metric used throughout `docs/06` is the middle row. **So the correct comparison is
0.318 against a ceiling of 0.885 — 36% of ceiling, not the 42% stated in §3.**

## 7.2 What this does to the claim

> **WITHDRAWN: "the binding constraint on this field is measurement noise, not model capacity."**
> For the well-measured 22.4%, reliability is **0.783** and models reach **0.318**. That is a large
> modelling gap, not a noise floor. Noise binds hard for the *other* 77.6% and for cross-screen
> transport (ceiling 0.654) — but not for the task the field actually reports.

The corrected statement is narrower and still useful:

1. Where an IC50 is established, the measurement is **good** (1.53× replicate agreement, ρ = 0.783)
   and models are nowhere near its ceiling — **there is real headroom**.
2. Where it is not established, no estimator helps (`docs/06`).
3. Across screens, transport is capped at 0.654 regardless of model quality.

**The measurement is better than I implied; the models are further from the ceiling than I
implied.** Both corrections push the same way: the problem this project identified is about
**semantics and coverage**, not about the precision of what was actually measured.
