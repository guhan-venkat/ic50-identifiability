---
title: "Final synthesis (supersedes docs/09 where they differ). What public cancer drug screens measure, across nine screens and five laboratories."
status: final, 2026-09-24. Integrates docs/01-12 with the extension (docs/13 pre-registration, docs/14 results). This is the basis of the manuscript.
---

# Addendum, 2026-11-19 (pre-submission pass; details in docs/14, last four sections)

Where this addendum and the sections below differ, the addendum takes precedence.
- The screens come from six laboratories, not five (Sanger, Broad, Genentech, FIMM, OHSU/LBNL, UHN).
- Identification states. P3, docs/12, E7 and E8 had been scored on the linear-sigma states, and I
  reran them on the primary states. The E7 potency share is 0.9% (95% CI 0.6% to 1.2%), not 0.5%.
  The target splits 71.3 / 11.8 / 13.7 / 3.2%. About half of transcriptomics' gain is censoring
  detection, not 69%. Ridge reaches 0.349 (154 drugs) and the network 0.317. P3a is 0.706 / 0.740
  and is still not met.
- General sensitivity ties per-drug ridge on potency (0.358 against 0.354 on 132 common drugs,
  P = 0.49) and is better on detection (AUROC 0.80 against 0.75). It does not "beat every
  feature-based model"; that statement came from comparing models scored on different
  identification states.
- E17, published architectures (GraphDRP, tCNNS, DeepCDR; pre-registered in docs/13). On random
  pairs, pooled r is 0.937 / 0.928 (GraphDRP / DeepCDR), drug identity accounts for 80% to 83%, and
  potency for 1.0% / 0.5%. On new cell lines, potency is 0.11 / 0.25 against 0.35 for ridge. On new
  drugs, DeepCDR reaches 0.337 against 0.299 for the training-only general-sensitivity score, GS
  (P = 0.41). On random pairs, GraphDRP reaches 0.49 against 0.30 for GS, so the models learn
  line-specific signal, but only for lines they have seen.
- E18 gives drug-clustered 95% CIs for every main rate. E19 shows that the 77.6% is 76.7% to 79.2%
  across thresholds of 90% to 99%, with LOWER = 0 at all of them. The median CI width (0.19 log10)
  is the grid step.
- Audit (tools/verify_manuscript.py). Of 285 drugs, 47 (not 38) are identified in half their
  curves. In the nine-screen refit, 6 of 1.73M curves (not 0) are lower-bound-only. The P4 rank
  correlations are 0.51 to 0.90. The 40.7% rescue rests on 63,392 curves. The "39x" is a median
  ratio. Canonical associations grow in effect size (8 of 10 also in significance).
- Release v2. The Liston and Davis Cmax table replaces the uncited hand-entered table, and there is
  a public variant without GDSC's own columns (GDSC's terms grant internal research use only).

# 1. Main finding

Across nine public cell-line drug screens from five laboratories (1.73 million dose-response
curves), 31% to 74% of curves never establish an IC50. For these curves no half-maximal
concentration is compatible with the data (profile likelihood, calibrated per screen). For the same
22 drugs the share runs from 37% to 73% depending on the screen's top concentration. Under a Hill
model with a free lower plateau an incomplete curve can never bound the IC50 even from below, so
every published value for these curves is a statement about the fitting model. GDSC's model fixes
the plateau at zero and shares a position effect across all drugs tested on a cell line. The
published IC50 of an unidentified curve therefore tracks the line's behaviour on other drugs
(within-drug rho = 0.569 with that behaviour, against 0.22 for anything measured on the curve
itself).

# 2. Measured consequences

| Use of the data | Problem | Measurement |
|---|---|---|
| machine learning | the pooled metric that papers report is drug identity plus censoring | the drug mean alone gives r = 0.844; a strong model's explained variance is 82.9% between-drug, 8.7% identification, 7.8% extrapolated tail and 0.5% potency |
| machine learning | the potency signal that models do reach is mostly drug-agnostic | a line's response to unrelated drugs ranks potency at rho = 0.36 to 0.39, above per-drug ridge (0.345), gradient boosting, per-drug MLP and a pan-drug multi-task network with structure (0.25 to 0.32) |
| machine learning | better features exploit censoring | 69% of transcriptomics' gain is censorship prediction (docs/04) |
| biomarker discovery | capping (CCLE's convention) invalidates the t-test | on CCLE's own data, 18.4% false positives (3.7 times nominal); on GDSC2 under the same rule, 20.0% (4.0 times); 25% for mutations in 8 to 10 lines; 539 capped t-test "hits" in CCLE fall to 13 under a rank test |
| biomarker discovery | extrapolation imports general sensitivity | 766 IC50 associations fall to 265 after adjusting for general sensitivity (Emax: 382 to 202); all canonical pairs strengthen |
| clinical translation | unidentified IC50s are not reachable exposures | 84.0% are above clinical Cmax (Liston and Davis, 53 drugs), against 25.1% of identified ones; 6 approved drugs were screened below Cmax and are < 5% identified |

# 3. What remains valid and the replacement target

- Where an IC50 is identified, it is a good measurement. Replicates agree to 1.53-fold, with
  within-drug rho = 0.783 (ceiling 0.885). In simulation, the classifier's intervals cover the
  truth 92.7% of the time and 2.2% of identified calls are false.
- Identification is biological. It depends on lineage in 181/188 drugs and on genotype within
  lineage (22/22 canonical pairs in the right direction). It also depends partly on proliferation
  rate (slower lines are less often identified in 89% of drugs; 9% of the lineage effect).
- A bounded per-drug target (viability at the drug's median identified IC50, VIAB@REF) is more
  reproducible across plates than the extrapolated IC50 (0.669 against 0.618). It trains models
  that rank potency at least as well as GDSC's own IC50 does (+0.011, p = 0.003). It does not
  transport across laboratories better than AUC.
- A higher top concentration identifies about 20 points more of the unidentified curves (40.7%
  against 15.0% at a similar dose).

# 4. Pre-registered outcomes, extension (docs/13)

| | Outcome |
|---|---|
| E1a majority unidentified in the major screens | met for GDSC1, GDSC2, CCLE, gCSI, CTRPv2; not met for PRISM (42%) |
| E1b CCLE 60% to 90% | not met (56.6%) |
| E1 kill (CTRPv2 identifies a majority) | not triggered (46.2% identified) |
| E2 identified pairs replicate better across labs | met in 15/15 lab pairs |
| E3 bounded measures transport better | not met |
| E4 capping invalidates the t-test on CCLE | met (3.7 times nominal) |
| E5 genotype within lineage | met |
| E6 growth rate confounds identification | met |
| E7 the commonly reported metric is mostly drug identity | met |
| E8 multi-task network does not beat ridge | met |
| E9 higher dose rescues < 1/3 | not met on the gross rate (40.7%), met on the net rate (20.5 points) |
| E10 bounded targets train as well | met |

# 5. Claims withdrawn or corrected (cumulative)

docs/09 section 4 lists six. The extension adds:
7. Prior-work attribution: the observation about extrapolation and capping is from Pozdeyev et al.
   2016, not npj Precision Oncology 2024.
8. The estimate of about 78% for CCLE in docs/10 section 6: the measured value is 55% to 57%.
9. The t-test inflation of 1.80 times in docs/10: this came from a conservative subset, and the
   inflation is 4 times overall.
10. docs/11 section 5, "across screens use VIAB@C": withdrawn across laboratories (E3, E14).
11. "The published IC50 transports best across labs" (interim E3): a selection artefact (E14).
12. "Extrapolation destroys tail signal across labs" (interim E2b): an artefact of PharmacoGx's
    missing values. GDSC's own extrapolations keep tail signal, about half of it borrowed (E13).
13. "11 times above clinical exposure" in docs/05: the ratio is 39 times for the 16 least-identified
    drugs on the citable Cmax table (the drug set changed).

# 6. Limitations

- Plasma Cmax is a crude reference for a 72-hour in vitro exposure; tumour exposure and metabolites
  differ.
- The general-sensitivity score uses the same line's other measured responses. It is a diagnostic
  and cannot be deployed as a predictor for an unseen line.
- The cross-laboratory analyses rely on PharmacoDB's harmonised processing, and PharmacoGx IC50s
  are missing for most unidentified curves.
- Doubling times come from a different laboratory's culture (gCSI).
- The limit "No published deep-learning code base was re-run" was closed on 2026-11-19: E17
  retrained GraphDRP, tCNNS and DeepCDR (docs/14 E17).
- Profile intervals are about 1.5 times too narrow for plate-to-plate variation (E21: the noise
  model is per well, with no plate effect). Widening the noise model raises the unidentified share
  to 80.0%.
- Replicate ceilings use plates that share cell stock, so they overstate reproducibility.

# 7. Addendum, 2026-11-20: robustness pass (E20-E23, docs/13 and docs/14)

- E20. With the lower plateau fixed at zero (GDSC's own model), 21.7% of GDSC2 curves bound the
  IC50 in range, against 22.4% identified. Of the unidentified curves, 98.5% still cannot exclude
  an IC50 above the top dose, and 14% reject full kill. The main result is not an artefact of the
  free plateau. E20c was not met (half the curves have no upper limit at all, so the slope floor
  cannot move it).
- E21. On 53,262 plate-replicated pairs, identification agrees for 90.4% (94.1% expected), but the
  intervals are 1.48 times too narrow for plate-to-plate variation (E21b was not met). Widening the
  noise model gives 80.0% unidentified, so the main result errs on the low side.
- E22. The decomposition holds on GDSC1 (drug identity 88.1%, potency 1.3%) and on CTRPv2 AAC
  (80.3%, 8.9%; a bounded target carries more within-drug signal).
- E23. A censored within-drug concordance index scores models without imputing unidentified values
  (ridge 0.745 against 0.60 to 0.69 for published architectures on new cell lines; drug-only
  predictors 0.5). E23c was not met: rankings by pooled r and by this score agree more than
  predicted.
- The classifier and the score are packaged as `ic50id/`, which reproduces the released states on
  99.999% of curves.
- Correction: "98.4% narrower than tenfold" was computed on all fitted curves; on the released set
  it is 98.5%.
