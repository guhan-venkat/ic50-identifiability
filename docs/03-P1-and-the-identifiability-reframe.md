---
title: "P1 RESULT + the reframe it forced — 77.6% of GDSC2 establishes no IC50 at all, and Tobit is the wrong model"
status: RESULT, 2026-09-16. P1 pre-registered in docs/01 §4. Code: tools/{normalize,p1,decompose,hillfit,classify,sensitivity}.py
date: 2026-09-16
---

# 0. Decisions

> **P1 PASSES**, exactly: censored fraction from raw wells **72.3%** vs fitted-flag **72.3%**,
> difference **0.0 pp** against a 5 pp threshold.
>
> **And P1 forced a reframe that supersedes the pre-registered model choice.** Censoring is not one
> phenomenon, and **plain Tobit — what `docs/01` §4 P4 specified — is the wrong model.** The
> corrected analysis is a *hurdle* model. Reasoning below; the pre-registration is amended, not
> quietly abandoned.

# 1. P1 — independent reconstruction from raw wells

15,069,449 raw wells → per-plate normalisation
`viab = (I − median(B)) / (median(NC-1) − median(B))` across **16,354 plates**, every one with a
positive control window (median 29,720 intensity units).

- **3,335,969 drug wells** normalised; viability median 0.939, only 0.03% < 0 and 0.07% > 1.5.
- **242,190 reconstructed (cell line, drug) curves** vs 242,036 in GDSC's fitted file — **0.06%
  difference**, so the curve set is reproduced.
- Concentration grids match the published `MAX_CONC` for **100.0%** of curves within 1%.

| | |
|---|---|
| censored by fitted flag (IC50 > MAX_CONC) | **72.3%** |
| censored empirically (observed viability never ≤ 0.5) | **72.3%** |
| difference | **0.0 pp** (threshold 5 pp) → **PASS** |
| per-curve agreement of the two flags | 94.0% |
| fit-flagged censored: median **minimum** viability | **0.825** |
| fit-flagged censored: median viability at top dose | **0.888** |
| fit-flagged observed: median minimum viability | 0.249 |

**In ~174,000 curves the cells are still at 89% viability at the highest dose ever administered,
and an IC50 is published for every one.** This is now established without using GDSC's curve model
at all — the criterion "did observed viability ever reach 0.5" needs no fitting.

# 2. The lead P1 opened: censoring is two different things

Tobit assumes the event *would* occur at a higher dose — the observation is merely right-censored.
But a curve with no dose-response has **no finite IC50 to censor**; the quantity does not exist.
Different missingness, different model.

First pass (threshold on total viability drop, noise RMSE 0.083):

| | curves | of censored | GDSC's reported IC50 |
|---|---|---|---|
| **FLAT** (drop < 0.10) | 84,071 | 48.4% | median **121.9 µM = 18.5× above anything tested** |
| **DECLINING** (drop ≥ 0.10) | 89,635 | 51.6% | median 29.8 µM = 4.0× above max tested |

**Face validity, unplanned and strong.** Most-DECLINING drugs are real clinical agents — MK-1775
(WEE1), Pictilisib (PI3K), PD0325901 (MEK), Taselisib, Gemcitabine, MK-2206 (AKT). Most-FLAT are
overwhelmingly **tool compounds and chemical probes** — SGC-CBP30 (an SGC probe by name),
BDILV000379a (BAZ2A/B), GSK626616AC (DYRK1A), MIRA-1, Picolinici-acid. The split separates drugs
from probes without being told what either is.

# 3. Replacing the threshold with the question that matters

A drop threshold is arbitrary, and a per-curve slope test on 5 residual df is badly underpowered
(minimum detectable total drop **0.189**, against an observed median drop of 0.084 — the test
cannot see what it is being asked about). So the threshold approach was **discarded**, not tuned.

**The right question is what the data CONSTRAIN.** Per curve, fit
`viab(c) = E∞ + (1−E∞)/(1 + (c/EC50)^h)` by weighted least squares with a heteroscedastic
σ(viability), grid over (EC50, h) with E∞ solved analytically, then take a **profile-likelihood
interval on the absolute IC50** (the concentration where viability = 0.5, which exists only if
E∞ < 0.5). Three possible states: **POINT** (finite CI), **LOWER** (bound only), **UNINFORMATIVE**
(the data are compatible with no IC50 existing).

## 3.1 Control first (null control)

**Where the data are informative, the independent fit must reproduce GDSC's own IC50.**

| | linear-σ | **Hill-σ (primary)** |
|---|---|---|
| Pearson r, my log₁₀ IC50 vs GDSC's, POINT curves | 0.961 | **0.977** |
| median difference | −0.108 log₁₀ (1.28×) | −0.109 |
| within 0.5 log₁₀ | 96.4% | — |

**PASS.** The machinery agrees with GDSC precisely where GDSC has data to agree about.

## 3.2 The result

| state | curves | share |
|---|---|---|
| **POINT** — IC50 identified, finite CI | 53,772 | **22.4%** |
| **LOWER** — lower bound only | **0** | **0.0%** |
| **UNINFORMATIVE** — compatible with the drug never reaching 50% kill | 186,552 | **77.6%** |

> **GDSC publishes a finite IC50 for all 240,324.**

- **`LOWER = 0` is itself a finding.** With a 7-point design you either identify the IC50 or you
  learn nothing; a curve that has not crossed 50% does not even yield a usable lower bound, because
  you cannot exclude that it plateaus above 50%.
- Among POINT curves the CI is **median 0.191 log₁₀ wide (1.55-fold)**; **98.4%** are narrower than
  10-fold. **So 22.0% of the whole benchmark has an IC50 known to within 10-fold.**
  *(Correction: an earlier version of this line quoted 0.38 log₁₀ / 2.4-fold / 91.9% / 16.6%. Those
  are the **linear-σ** values, but §3.3 designates the **Hill-σ** fit as primary and the released
  `GDSC2_rescored` uses it. The Hill-σ figures above are the correct ones; the linear-σ run gives
  0.383 log₁₀ and 91.6% under 10-fold across its 44,080 POINT curves.)*
- Per drug, only **38 of 285** drugs have ≥50% usable curves; 127 of 285 reach ≥10%. The most
  usable are exactly the pan-active cytotoxics — Sepantronium (99.5%), MG-132, Bortezomib,
  Romidepsin.

## 3.3 Robustness, and a prediction of mine that was wrong

σ was first estimated from **linear**-fit residuals, which contain sigmoid misfit as well as noise.
I predicted the properly-derived **Hill**-residual σ would push UNINFORMATIVE **up**. **It went
down** (81.9% → 77.6%), because the Hill σ is *smaller* across most of the viability range and only
larger near 1.0. The linear-σ run was therefore mildly anti-conservative, and **the Hill-σ figure
(77.6%) is the primary number.** It also agrees better with GDSC (r = 0.977 vs 0.961).

χ² calibration confirms the likelihood is honest: median weighted SSE/df = **1.047** (1.0 = exact).

# 4. Consequence: the pre-registered model is amended

`docs/01` §4 P4 specified **Tobit**. That is now wrong for two independent reasons:
1. Tobit models right-censoring toward a value that exists. For most of the 77.6% it does not.
2. There is **no `LOWER` class at all**, so there is no censored-but-bounded regime for Tobit to
   exploit.

**The corrected artifact is a two-part (hurdle) model:**
- **Part 1 — responds at all?** A binary head. This is where most of the information is, and
  `docs/02`'s P2 already showed this label is strongly biological (ABT737 0.00 censored in LAML;
  AZ960 0.00 in LCML).
- **Part 2 — if it responds, how potent?** A regression head on log IC50, **weighted by the inverse
  width of each curve's profile-likelihood CI**, so 2.4-fold and 9-fold curves do not count equally.

The field's standard setup — one regression over IC50 for all pairs — forces a single continuous
target across two regimes, one of which has no target to speak of.

**This amendment is recorded before any model is trained.** P3 and P5 stand as written; P4's
comparison becomes *standard regression vs the hurdle model*, with Tobit retained as a third arm so
the pre-registered specification is still reported.

# 5. Status

P1 **PASS**. P2 **PASS** (`docs/02`). P3, P4, P5 outstanding. The reframe strengthens the project
and was forced by the data, not chosen for convenience — the threshold analysis that would have
supported an easier story was discarded for being underpowered.
