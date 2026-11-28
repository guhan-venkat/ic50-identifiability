---
title: "External validation — the censoring replicates in an independent screen, extrapolated IC50s replicate poorly, and AUC does not transport at all"
status: RESULT, 2026-09-16. Not pre-registered; run as external validation. Code: tools/replicate.py
date: 2026-09-16
---

# 0. Why GDSC1 is a real external test

GDSC1 is a separate experiment from GDSC2: **different assay chemistry** (Syto60 vs CellTitre-Glo),
different plate layouts, different drug panel, run years apart — with overlapping cell lines and
drugs. **333,161 curves, 378 drugs, 970 cell lines**, and **104,623 (cell line, drug) pairs measured
in both screens.**

This tests the core claim with no modelling at all:

> If an extrapolated IC50 is a real property of a (drug, cell line) pair, it should reproduce in an
> independent screen. If it is a curve-fitting artefact, it should not.

*Prediction was stated in the script before running: agreement high where both screens establish an
IC50, poor where neither does.*

# 1. The censoring replicates

**GDSC1 censoring rate (IC50 > MAX_CONC): 60.2%**, against GDSC2's 72.3% by the identical rule.
The phenomenon is not an artefact of one screen, one assay, or one drug panel. The lower rate is
consistent with GDSC1's larger panel and generally higher top concentrations.

# 2. Replication of the IC50 itself

| overlapping subset | n | Pearson r | median fold apart | >10× apart |
|---|---|---|---|---|
| **both screens established an IC50** | 17,511 | **0.885** | **2.2×** | **8.2%** |
| only GDSC1 established | 20,613 | 0.747 | 7.5× | 42.9% |
| only GDSC2 established | 6,122 | 0.711 | 3.6× | 24.2% |
| **neither established one** | 60,377 | **0.605** | 3.0× | **16.3%** |
| all | 104,623 | 0.813 | 2.6× | — |

The prediction holds. Measured IC50s reproduce well (r = 0.885, typically within 2.2-fold).
Extrapolated ones reproduce **substantially worse** (r = 0.605) with **twice the rate of >10-fold
disagreement** — and the worst case is where the two screens *disagree about whether an IC50 exists
at all* (up to 42.9% more than 10-fold apart).

**This independently confirms both halves of `docs/05`'s thesis at once:** the extrapolated values
are *not* noise (r = 0.605 is far above zero — they carry real ordinal signal), and they are *not*
measurements (0.605 vs 0.885, 16.3% vs 8.2%).

# 3. The surprise — AUC does not transport, and this corrects `docs/05`

`docs/05` recommended preferring **AUC** as a bounded measure with valid semantics. The replication
test contradicts that:

| | AUC r | IC50 r |
|---|---|---|
| all overlapping pairs | 0.629 | **0.813** |
| both established | 0.520 | **0.885** |

AUC replicates *worse* than the measure it was supposed to replace. The mechanism, tested directly:

| | n | AUC r | IC50 r |
|---|---|---|---|
| **same** max concentration in both screens | 37,845 | **0.737** | 0.856 |
| **different** max concentration | 66,778 | 0.595 | 0.787 |
| both established, same window | 6,531 | 0.661 | **0.917** |
| both established, different window | 10,980 | 0.470 | 0.858 |

Only **36.2%** of overlapping pairs were screened over the same window (ratio p10 0.20×, p90 2.00×).
**AUC is integrated over each screen's own concentration range, so it is not a property of the
drug–cell-line pair at all — it is a property of the pair *and the experimental design*.** When the
designs match, AUC recovers most of its agreement (0.595 → 0.737); IC50 barely depends on it.

> **CORRECTION to `docs/05` §4 recommendation 2.** "Prefer AUC or observed Emax" is right **only
> within a single screen with a fixed concentration design.** Across screens — and anyone pooling
> GDSC1 with GDSC2, or GDSC with CCLE, is doing exactly that — **AUC does not transport, and an
> established IC50 does.** This is the fourth claim of mine corrected by its own evidence.

# 4. The consolidated recommendation, now evidence-backed on two screens

1. **Within one screen, for ranking:** AUC, observed Emax, or LN_IC50 — they agree ordinally
   (ρ 0.87–0.89, zero sign flips, `docs/05` §2).
2. **Across screens, or for any absolute statement:** use only the **22.4% of curves that establish
   an IC50**, and carry its confidence interval. Nothing else transports.
3. **Never** read an extrapolated IC50 as a concentration (`docs/05` §3).
4. **Report the concentration window** alongside any AUC. Without it the number is uninterpretable,
   and 63.8% of cross-screen comparisons are silently comparing different windows.

# 5. Status

This was the strongest remaining test and the project passes it. The thesis now rests on:
raw-well reconstruction (`docs/03`), a profile-likelihood identifiability analysis validated at
r = 0.977 against GDSC itself, biological face validity (`docs/02`), clinical exposure
(`docs/05`), and **independent experimental replication at n = 104,623** (here).

---

# 6. A concrete difference between the two screens, found while building §2

Processing GDSC1's raw wells surfaced something the fitted files hide: **the two screens normalise
against different negative controls.**

| screen | negative-control tag present | what it is |
|---|---|---|
| GDSC2 | **`NC-1`** (plus a little `NC-0`) | DMSO-treated cells — controls for the vehicle |
| GDSC1 | **`NC-0`** only | untreated cells — media plus cells, no vehicle |

A pipeline written for GDSC2 silently produces **zero usable curves** on GDSC1, because the control
table comes back empty and the join drops everything. That is how this was found.

**Why it matters for §2.** Viability is defined as
`(I − blank) / (negative control − blank)`, so the denominator is a *different quantity* in the two
screens. Any DMSO effect on growth is divided out in GDSC2 and not in GDSC1. That is a systematic,
multiplicative difference on top of the assay-chemistry difference (Syto60 vs CellTitre-Glo), and it
**plausibly contributes to the cross-assay reliability of ρ = 0.428** reported in `docs/08`.

It does not affect the §2 conclusions, which compare *published* IC50s and AUCs computed by GDSC's
own pipeline in each screen. But it is a real reason to expect cross-screen agreement to be
imperfect for reasons that have nothing to do with biology, and it strengthens the recommendation in
`docs/11`: a measure defined at a fixed concentration inside the tested range is preferable
precisely because it depends on fewer of these conventions.
