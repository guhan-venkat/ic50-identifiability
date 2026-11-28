---
title: "The constructive proposal and its trade-off: bounded, semantically valid measures recover about 60% of the associations that an extrapolated IC50 does"
status: result, 2026-09-17. Code: tools/{fixedconc,fixedconc_genomewide,fixedconc_cross,perdrug_ref,viab_at_cmax}.py
date: 2026-09-17
---

# 0. Question and answer

`docs/03` to `docs/10` mostly say what not to do. A criticism without a replacement is worth much
less than one with a replacement. The question here is therefore whether there is a response measure
that is both semantically valid and as informative as the extrapolated IC50.

There is not, and the gap is quantified. The best bounded measures recover about 60% of the
associations that an extrapolated IC50 finds. They gain valid semantics and cross-screen
transportability at a real loss of statistical power. That trade-off is unavoidable and is not a
failure of any particular measure.

# 1. Candidates

| Measure | Definition | Coverage |
|---|---|---|
| EXTRAP | GDSC's LN_IC50 (the incumbent) | 100% |
| EMAXOBS | 1 - minimum observed viability | 100% |
| VIAB@1 uM | viability interpolated at a fixed global 1 uM, inside the tested range | 93.5% |
| REF_MED | viability at a per-drug reference, the drug's own median established IC50 | 99.9% |
| REF_STEEP | viability where the drug's median curve is steepest | 94.8% |
| VIAB@Cmax | viability at the drug's clinical Cmax | 29/40 PK drugs |

All except EXTRAP are bounded and require no extrapolation.

# 2. Genome-wide comparison (30,321 drug-gene tests, Mann-Whitney, tie-aware effect size)

| Measure | Significant at q < 0.05 | Relative to EXTRAP | Spearman with EXTRAP | Sign flips |
|---|---|---|---|---|
| EXTRAP | 713 | 1.00x | 1.000 | - |
| EMAXOBS | 450 | 0.63x | 0.890 | 0.09% |
| REF_MED (per-drug) | 428 | 0.60x | 0.888 | 0.00% |
| VIAB@1 uM (global) | 228 | 0.32x | 0.662 | 0.59% |
| REF_STEEP | 231 | 0.32x | 0.698 | 0.62% |

Observed Emax and VIAB@C with a per-drug reference are nearly tied and are clearly the best of the
bounded measures. Neither matches the extrapolated IC50 in raw power to find associations.

## 2.1 A recommendation withdrawn

An earlier draft of this document recommended VIAB@1 uM on the strength of the 15 canonical
associations, where it scored 14.45 against EXTRAP's 15.14 ("95% of the signal at 93.5% coverage").
Genome-wide it finds 228 significant associations against 713, which is 32%. I withdrew the
recommendation on the same day I made it.

The reason is clear in hindsight and was predictable. A global 1 uM reference is saturating for
nanomolar drugs (Bortezomib) and inert for weak ones (Temozolomide), so it has little variance to
work with for most of the panel. The canonical set is dominated by BRAF, MEK, EGFR and PI3K
inhibitors that happen to act near 1 uM.

This is the second time in two days that a conclusion drawn from the canonical set was wrong
genome-wide; the first was capping in `docs/10` section 3.2. The canonical set is useful for
checking direction and catching gross errors. It must not be used to rank measures.

The per-drug reference corrects the problem. REF_MED nearly doubles the power of VIAB@1 uM (428
against 228), raises agreement with EXTRAP from 0.662 to 0.888, and reduces sign flips to zero.

# 3. Transport across screens

Transport across screens is where the bounded measures do better. `docs/07` showed that AUC does
not transport, because it is integrated over each screen's own window. `VIAB@C` is independent of
the window by construction. I tested this like for like, recomputing the same quantity from raw
wells in both GDSC1 and GDSC2. There are 105,562 overlapping pairs and 122 drugs, and only 37.3% of
the pairs share a concentration window:

| Measure | Overall r | Same window | Different window | Drop |
|---|---|---|---|---|
| AUC-like | 0.584 | 0.642 | 0.562 | 0.079 |
| VIAB@1 uM | 0.649 | 0.664 | 0.639 | 0.025 |

VIAB@C behaves as it was designed to: it is three times less window-dependent than AUC and has
better overall cross-screen agreement. This is the one axis on which a bounded fixed-concentration
measure clearly beats the alternatives.

# 4. VIAB@Cmax, the clinically anchored version

VIAB@Cmax anchors the per-drug reference to each drug's clinical Cmax. It is defined for 29 of 40
drugs with clinical PK; the other 11 are the drugs that `docs/05` section 3.1 found were never
screened to their own Cmax. On the 7 canonical associations where both are defined it beats EXTRAP
on 5 of 7, with all directions correct.

Read directly, it gives the median viability at clinically achievable exposure and the share of
lines that the drug drives below 50%:

| Drug | Median viab@Cmax | % of lines below 50% |
|---|---|---|
| Irinotecan | 0.658 | 35% |
| Vorinostat | 0.754 | 15% |
| Dasatinib | 0.795 | 17% |
| Trametinib | 0.838 | 10% |
| Dabrafenib | 0.922 | 6% |
| Gefitinib | 0.950 | 2% |
| Ribociclib | 0.967 | 1% |
| Lenalidomide | 1.002 | 0% |

At concentrations that patients achieve, most approved targeted agents reduce viability below 50% in
fewer than 10% of cell lines in a 72-hour assay.

This is a statement about the assay's window, not about the drugs. Cell lines are not tumours, and
72-hour continuous exposure is not chronic dosing. Several of these agents act through mechanisms
that a short-term viability readout cannot see at all: Lenalidomide is immunomodulatory, and
anti-angiogenic and differentiating agents are likewise invisible. Short-term viability at clinical
exposure is a narrow window onto drug activity, and the IC50 has been obscuring how narrow.
VIAB@Cmax is proposed for clinically framed questions, on about 29 drugs, not as a general-purpose
replacement.

# 5. Final recommendation

1. Within one screen, for modelling and biomarker discovery, use observed Emax, or VIAB@C with a
   per-drug reference. They are equivalent (0.63 and 0.60 times EXTRAP's power, Spearman about
   0.89, about 0% sign flips) and both are bounded and semantically valid.
2. Across screens, use VIAB@C. It is three times less window-dependent than AUC (drop 0.025 against
   0.079) and agrees better overall (0.649 against 0.584).
3. Never use a global fixed reference across a panel spanning nanomolar to millimolar; it costs
   two-thirds of the signal.
4. For clinically framed questions, use VIAB@Cmax, reported with the fraction of drugs whose screen
   never reached Cmax. That fraction is itself a finding.
5. If raw power to find associations is the aim, the extrapolated IC50 is still the best measure,
   and it must then never be interpreted as a concentration (`docs/05`). This is the trade-off. It
   exists because the extrapolated value borrows information from the shape of the whole curve,
   including the region where nothing was observed.

# 6. Why the trade-off is unavoidable

The extrapolated IC50 is not free information. It is a model-based summary that uses the tail of
the fitted curve. That is why it carries more association signal, and also why it is not a
measurement (`docs/03`, `docs/07`: it replicates at r = 0.605 against 0.885 for established values).
A bounded measure does not use the unobserved region, and it loses power as a result.

The appropriate response is therefore to report a pair of quantities in place of a single chosen
measure. The pair is a bounded measure for anything interpreted in physical units, and the
identification status alongside it, so that a reader knows which curves carry an IC50 at all. This
is what `GDSC2_rescored` provides.
