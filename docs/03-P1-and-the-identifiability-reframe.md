---
title: "P1 result and the change of model that followed: 77.6% of GDSC2 establishes no IC50, and Tobit is the wrong model"
status: Result, 2026-09-16. P1 pre-registered in docs/01 section 4. Code: tools/{normalize,p1,decompose,hillfit,classify,sensitivity}.py
date: 2026-09-16
---

# 0. Decisions

P1 is met. The censored fraction computed from raw wells is 72.3% and the fraction from the fitted
flag is 72.3%, a difference of 0.0 pp against a 5 pp threshold.

The P1 analysis also led to a change that supersedes the pre-registered model choice. Censoring is
more than one phenomenon, and plain Tobit, which `docs/01` section 4 (P4) specified, is the wrong
model. The corrected analysis uses a hurdle model. The reasoning is given below, and the
pre-registration is amended on the record.

# 1. P1: independent reconstruction from raw wells

The 15,069,449 raw wells were normalised per plate as
`viab = (I - median(B)) / (median(NC-1) - median(B))`. There are 16,354 plates, and every one has a
positive control window (median 29,720 intensity units).

- 3,335,969 drug wells were normalised. Median viability is 0.939, with 0.03% of wells below 0 and
  0.07% above 1.5.
- The reconstruction gives 242,190 (cell line, drug) curves against 242,036 in GDSC's fitted file,
  a difference of 0.06%, so the curve set is reproduced.
- The concentration grids match the published `MAX_CONC` to within 1% for 100.0% of curves.

| | |
|---|---|
| censored by fitted flag (IC50 > MAX_CONC) | 72.3% |
| censored empirically (observed viability never <= 0.5) | 72.3% |
| difference | 0.0 pp (threshold 5 pp), met |
| per-curve agreement of the two flags | 94.0% |
| fit-flagged censored: median minimum viability | 0.825 |
| fit-flagged censored: median viability at top dose | 0.888 |
| fit-flagged observed: median minimum viability | 0.249 |

In about 174,000 curves the cells are still at 89% viability at the highest dose administered, and
an IC50 is published for every one of them. This is established without using GDSC's curve model,
because the criterion of whether observed viability ever reached 0.5 needs no fitting.

# 2. Two kinds of censoring

Tobit assumes that the event would occur at a higher dose, so that the observation is
right-censored. A curve with no dose-response has no finite IC50 to censor, because the quantity
does not exist. The two cases are different kinds of missingness and need different models.

A first pass used a threshold on the total viability drop (noise RMSE 0.083):

| | curves | of censored | GDSC's reported IC50 |
|---|---|---|---|
| flat (drop < 0.10) | 84,071 | 48.4% | median 121.9 uM, 18.5 times above the highest tested concentration |
| declining (drop >= 0.10) | 89,635 | 51.6% | median 29.8 uM, 4.0 times above the highest tested concentration |

A face-validity check, which was not planned, agrees strongly with the split. The drugs with the
most declining curves are clinical agents: MK-1775 (WEE1), Pictilisib (PI3K), PD0325901 (MEK),
Taselisib, Gemcitabine and MK-2206 (AKT). The drugs with the most flat curves are overwhelmingly
tool compounds and chemical probes: SGC-CBP30 (an SGC probe by name), BDILV000379a (BAZ2A/B),
GSK626616AC (DYRK1A), MIRA-1 and Picolinici-acid. The split separates drugs from probes without
any information about which compound is which.

# 3. Profile-likelihood classification in place of the threshold

A drop threshold is arbitrary, and a per-curve slope test on 5 residual df is underpowered.
The minimum detectable total drop is 0.189, against an observed median drop of 0.084, so the test
cannot detect the effect it is meant to test. I therefore discarded the threshold approach and did
not tune it.

The question I asked instead is what the data constrain. For each curve I fitted
`viab(c) = E_inf + (1 - E_inf)/(1 + (c/EC50)^h)` by weighted least squares with a heteroscedastic
sigma(viability), on a grid over (EC50, h) with E_inf solved analytically. I then took a
profile-likelihood interval on the absolute IC50 (the concentration where viability = 0.5, which
exists only if E_inf < 0.5). A curve is in one of three states: `POINT` (finite CI), `LOWER` (bound
only) or `UNINFORMATIVE` (the data are compatible with no IC50 existing).

## 3.1 Control, run first (null control)

Where the data are informative, the independent fit must reproduce GDSC's own IC50.

| | linear-sigma | Hill-sigma (primary) |
|---|---|---|
| Pearson r, my log10 IC50 vs GDSC's, `POINT` curves | 0.961 | 0.977 |
| median difference | -0.108 log10 (1.28-fold) | -0.109 |
| within 0.5 log10 | 96.4% | not reported |

The control is met. The independent fit agrees with GDSC on the curves where the data are
informative.

## 3.2 Result

| state | curves | share |
|---|---|---|
| `POINT`: IC50 identified, finite CI | 53,772 | 22.4% |
| `LOWER`: lower bound only | 0 | 0.0% |
| `UNINFORMATIVE`: compatible with the drug never reaching 50% kill | 186,552 | 77.6% |

GDSC publishes a finite IC50 for all 240,324 curves.

- `LOWER = 0` is itself a finding. With a 7-point design, a curve either identifies the IC50 or
  gives no information about it. A curve that has not crossed 50% does not yield a usable lower
  bound, because a plateau above 50% cannot be excluded.
- Among `POINT` curves the median CI width is 0.191 log10 (1.55-fold), and 98.4% are narrower than
  10-fold. So 22.0% of the whole benchmark has an IC50 known to within 10-fold.
  (Correction: an earlier version of this line quoted 0.38 log10, 2.4-fold, 91.9% and 16.6%. Those
  are the linear-sigma values, but section 3.3 designates the Hill-sigma fit as primary and the
  released `GDSC2_rescored` uses it. The Hill-sigma figures above are the correct ones. The
  linear-sigma run gives 0.383 log10 and 91.6% under 10-fold across its 44,080 `POINT` curves.)
- Per drug, only 38 of 285 drugs have at least 50% usable curves, and 127 of 285 reach at least
  10%. The drugs with the most usable curves are the pan-active cytotoxics: Sepantronium (99.5%),
  MG-132, Bortezomib and Romidepsin.

## 3.3 Robustness, and a prediction that was wrong

Sigma was first estimated from linear-fit residuals, which contain sigmoid misfit as well as
noise. I predicted that the sigma derived from Hill-fit residuals would raise the `UNINFORMATIVE`
share. It lowered the share, from 81.9% to 77.6%, because the Hill sigma is smaller across most of
the viability range and larger only near 1.0. The linear-sigma run was therefore mildly
anti-conservative, and the Hill-sigma figure (77.6%) is the primary number. The Hill-sigma fit
also agrees better with GDSC (r = 0.977 against 0.961).

A chi-square check confirms that the likelihood is calibrated: the median weighted SSE/df is
1.047 (1.0 would be exact).

# 4. Amendment to the pre-registered model

`docs/01` section 4 (P4) specified Tobit. That choice is now wrong for two independent reasons:
1. Tobit models right-censoring toward a value that exists. For most of the 77.6% it does not
   exist.
2. There is no `LOWER` class, so there is no censored-but-bounded regime for Tobit to use.

The corrected artifact is a two-part (hurdle) model:
- Part 1: whether the curve responds at all. This is a binary head. Most of the information is
  here, and P2 in `docs/02` already showed that this label is strongly biological (ABT737 0.00
  censored in LAML; AZ960 0.00 in LCML).
- Part 2: how potent the drug is, if the curve responds. This is a regression head on log IC50,
  weighted by the inverse width of each curve's profile-likelihood CI, so that 2.4-fold and 9-fold
  curves do not count equally.

The standard setup in the field, one regression over IC50 for all pairs, forces a single
continuous target across two regimes, one of which has no target.

This amendment is recorded before any model is trained. P3 and P5 stand as written. The P4
comparison becomes standard regression against the hurdle model, with Tobit retained as a third
arm so that the pre-registered specification is still reported.

# 5. Status

P1 is met. P2 is met (`docs/02`). P3, P4 and P5 are outstanding. The change of model strengthens
the project. It was required by the data and was not chosen for convenience: the threshold
analysis, which would have supported a simpler account, was discarded because it was underpowered.
