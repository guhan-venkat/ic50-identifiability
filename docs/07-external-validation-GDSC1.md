---
title: "External validation in GDSC1. The censoring replicates in an independent screen, extrapolated IC50s replicate poorly, and AUC does not transport."
status: result, 2026-09-16. Not pre-registered; run as external validation. Code: tools/replicate.py
date: 2026-09-16
---

# 0. GDSC1 as an external test

GDSC1 is a separate experiment from GDSC2. It used a different assay chemistry (Syto60 against
CellTitre-Glo), different plate layouts and a different drug panel, and it was run years apart, but
the cell lines and drugs overlap. GDSC1 has 333,161 curves, 378 drugs and 970 cell lines, and
104,623 (cell line, drug) pairs were measured in both screens.

This tests the central claim with no modelling. If an extrapolated IC50 is a real property of a
(drug, cell line) pair, it should reproduce in an independent screen. If it is a curve-fitting
artefact, it should not.

The prediction was stated in the script before it was run: agreement would be high where both
screens establish an IC50 and poor where neither does.

# 1. Replication of the censoring

The censoring rate in GDSC1 (IC50 > MAX_CONC) is 60.2%, against 72.3% in GDSC2 by the identical
rule. The censoring is therefore not an artefact of one screen, one assay or one drug panel. The
lower rate is consistent with GDSC1's larger panel and generally higher top concentrations.

# 2. Replication of the IC50

| Overlapping subset | n | Pearson r | Median fold apart | More than 10-fold apart |
|---|---|---|---|---|
| both screens established an IC50 | 17,511 | 0.885 | 2.2 | 8.2% |
| only GDSC1 established | 20,613 | 0.747 | 7.5 | 42.9% |
| only GDSC2 established | 6,122 | 0.711 | 3.6 | 24.2% |
| neither established one | 60,377 | 0.605 | 3.0 | 16.3% |
| all | 104,623 | 0.813 | 2.6 | |

The prediction holds. Measured IC50s reproduce well (r = 0.885, typically within 2.2-fold).
Extrapolated ones reproduce substantially worse (r = 0.605), with twice the rate of disagreement by
more than 10-fold. Agreement is worst where the two screens disagree about whether an IC50 exists
at all (up to 42.9% more than 10-fold apart).

This is independent support for both parts of the thesis in `docs/05`. The extrapolated values are
not noise (r = 0.605 is far above zero, so they carry ordinal signal), and they are not
measurements (0.605 against 0.885, and 16.3% against 8.2%).

# 3. AUC does not transport across screens (correction to `docs/05`)

`docs/05` recommended preferring AUC as a bounded measure with valid semantics. The replication
test contradicts that recommendation, which I did not expect.

| Pairs | AUC r | IC50 r |
|---|---|---|
| all overlapping pairs | 0.629 | 0.813 |
| both established | 0.520 | 0.885 |

AUC replicates worse than the measure it was meant to replace. I tested the mechanism directly.

| Subset | n | AUC r | IC50 r |
|---|---|---|---|
| same max concentration in both screens | 37,845 | 0.737 | 0.856 |
| different max concentration | 66,778 | 0.595 | 0.787 |
| both established, same window | 6,531 | 0.661 | 0.917 |
| both established, different window | 10,980 | 0.470 | 0.858 |

Only 36.2% of overlapping pairs were screened over the same window (ratio p10 0.20, p90 2.00). AUC
is integrated over each screen's own concentration range, so it is a property of the pair and of
the experimental design, and not of the drug and cell-line pair alone. When the designs match, AUC
recovers most of its agreement (0.595 to 0.737). The IC50 barely depends on the window.

Correction to `docs/05` section 4, recommendation 2. "Prefer AUC or observed Emax" is right only
within a single screen with a fixed concentration design. Across screens, AUC does not transport
and an established IC50 does. Anyone who pools GDSC1 with GDSC2, or GDSC with CCLE, is comparing
across screens. This is the fourth of my claims to be corrected by the project's own evidence.

# 4. Consolidated recommendations, supported on two screens

1. Within one screen, for ranking, use AUC, observed Emax or LN_IC50. They agree ordinally
   (rho 0.87 to 0.89, zero sign flips, `docs/05` section 2).
2. Across screens, or for any absolute statement, use only the 22.4% of curves that establish an
   IC50, and carry the confidence interval with each value. Nothing else transports.
3. Do not read an extrapolated IC50 as a concentration (`docs/05` section 3).
4. Report the concentration window alongside any AUC. Without it the number cannot be interpreted,
   and 63.8% of cross-screen comparisons compare different windows without saying so.

# 5. Status

This was the strongest remaining test, and the project passes it. The thesis now rests on raw-well
reconstruction (`docs/03`) and a profile-likelihood identifiability analysis validated at r = 0.977
against GDSC itself. It also rests on biological face validity (`docs/02`), clinical exposure
(`docs/05`), and independent experimental replication at n = 104,623 (this document).

---

# 6. Different negative controls in the two screens

While processing GDSC1's raw wells for section 2, I found a difference that the fitted files do not
show: the two screens normalise against different negative controls.

| Screen | Negative-control tag present | What it is |
|---|---|---|
| GDSC2 | `NC-1` (with a few `NC-0`) | DMSO-treated cells (controls for the vehicle) |
| GDSC1 | `NC-0` only | untreated cells (media plus cells, no vehicle) |

A pipeline written for GDSC2 produces zero usable curves on GDSC1 without raising an error, because
the control table comes back empty and the join drops every row. That is how I found the
difference.

This matters for section 2. Viability is defined as `(I - blank) / (negative control - blank)`, so
the denominator is a different quantity in the two screens. Any DMSO effect on growth is divided
out in GDSC2 and not in GDSC1. This is a systematic, multiplicative difference on top of the
difference in assay chemistry (Syto60 against CellTitre-Glo), and it plausibly contributes to the
cross-assay reliability of rho = 0.428 reported in `docs/08`.

It does not affect the conclusions of section 2, which compare published IC50s and AUCs computed by
GDSC's own pipeline in each screen. It is, however, a reason to expect imperfect cross-screen
agreement that has nothing to do with biology. It also strengthens the recommendation in `docs/11`:
a measure defined at a fixed concentration inside the tested range is preferable because it depends
on fewer of these conventions.
