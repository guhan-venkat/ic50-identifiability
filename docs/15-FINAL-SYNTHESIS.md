---
title: "FINAL SYNTHESIS (supersedes docs/09 where they differ). What public cancer drug screens measure, across nine screens and five laboratories."
status: FINAL, 2026-09-24. Integrates docs/01-12 with the extension (docs/13 pre-registration, docs/14 results). This is the basis of the manuscript.
---

# Addendum, 2026-11-19 (pre-submission pass; details in docs/14, last four sections)

Where this addendum and the sections below differ, the addendum wins.
- **Six laboratories, not five** (Sanger, Broad, Genentech, FIMM, OHSU/LBNL, UHN).
- **Identification states.** P3, docs/12, E7 and E8 had been scored on the linear-sigma states;
  rerun on the primary states: E7 potency share **0.9%** (95% CI 0.6-1.2%), not 0.5%; target
  71.3 / 11.8 / 13.7 / 3.2%; transcriptomics' gain is **about half** censoring detection, not 69%;
  ridge 0.349 (154 drugs), network 0.317, P3a 0.706 / 0.740 (still fails).
- **General sensitivity ties per-drug ridge** on potency (0.358 vs 0.354 on 132 common drugs,
  P = 0.49) and beats it on detection (AUROC 0.80 vs 0.75). It does not "beat every feature-based
  model"; that came from comparing models scored on different identification states.
- **E17, published architectures** (GraphDRP, tCNNS, DeepCDR; pre-registered docs/13): random-pair
  pooled r 0.937 / 0.928 (GraphDRP / DeepCDR), 80-83% drug identity, potency 1.0% / 0.5%. New cell
  lines: potency 0.11 / 0.25 vs ridge 0.35. New drugs: DeepCDR 0.337 vs training-only GS 0.299
  (P = 0.41). Random pairs: GraphDRP 0.49 vs GS 0.30, so models learn line-specific signal, but only
  for lines they have seen.
- **E18** drug-clustered 95% CIs for every headline rate; **E19** the 77.6% is 76.7-79.2% across
  90-99% thresholds, LOWER = 0 at all of them; the median CI width (0.19 log10) is the grid step.
- **Audit (tools/verify_manuscript.py):** 47 of 285 drugs (not 38) identified in half their curves;
  6 of 1.73M curves (not 0) are lower-bound-only in the nine-screen refit; P4 rank correlations
  0.51-0.90; 63,392 curves behind the 40.7% rescue; "39x" is a median ratio; canonical associations
  grow in effect size (8 of 10 also in significance).
- **Release v2:** Liston & Davis Cmax replaces the uncited hand table; public variant without
  GDSC's own columns (GDSC's terms grant internal research use only).

# 1. The finding

Across nine public cell-line drug screens from five laboratories (1.73 million dose-response
curves), **31% to 74% of curves never establish an IC50**: no half-maximal concentration is
compatible with the data (profile likelihood, calibrated per screen). For the same 22 drugs the
share runs from 37% to 73% depending on the screen's top concentration. Under a Hill model with a
free lower plateau an incomplete curve can never bound the IC50 even from below, so every
published value for these curves is a statement about the fitting model. GDSC's model fixes the
plateau at zero and shares a position effect across all drugs tested on a cell line; the published
IC50 of an unidentified curve therefore tracks the line's behaviour on *other* drugs (within-drug
ρ = 0.569 with that behaviour, against 0.22 for anything measured on the curve itself).

# 2. Consequences, each measured

| use of the data | what goes wrong | number |
|---|---|---|
| machine learning | the pooled metric papers report is drug identity plus censoring | drug mean alone r = 0.844; a strong model's explained variance is 82.9% between-drug, 8.7% identification, 7.8% extrapolated tail, **0.5% potency** |
| machine learning | the potency signal models do reach is mostly drug-agnostic | a line's response to unrelated drugs ranks potency at ρ = 0.36-0.39, above per-drug ridge (0.345), gradient boosting, per-drug MLP and a pan-drug multi-task network with structure (0.25-0.32) |
| machine learning | better features exploit censoring | 69% of transcriptomics' gain is censorship prediction (docs/04) |
| biomarker discovery | capping (CCLE's convention) breaks the t-test | CCLE's own data: 18.4% false positives (3.7×); GDSC2 under the same rule 20.0% (4.0×); 25% for mutations in 8-10 lines; 539 capped t-test "hits" in CCLE shrink to 13 under a rank test |
| biomarker discovery | extrapolation imports general sensitivity | 766 IC50 associations → 265 after adjusting for general sensitivity (Emax 382 → 202); canonical pairs all strengthen |
| clinical translation | unidentified IC50s are not reachable exposures | 84.0% above clinical Cmax (Liston & Davis, 53 drugs) vs 25.1% of identified; 6 approved drugs screened below Cmax and < 5% identified |

# 3. What survives, and the replacement

- Where an IC50 is identified, it is a good measurement: replicates agree to 1.53-fold,
  within-drug ρ = 0.783 (ceiling 0.885); the classifier's intervals cover the truth 92.7% of the
  time and only 2.2% of identified calls are false (simulation).
- Identification is biological: lineage in 181/188 drugs; genotype within lineage (22/22 canonical
  pairs in the right direction); partly proliferation rate (slower lines less often identified
  in 89% of drugs; 9% of the lineage effect).
- A bounded per-drug target (viability at the drug's median identified IC50, VIAB@REF) is more
  reproducible across plates than the extrapolated IC50 (0.669 vs 0.618) and trains models that rank
  potency at least as well as GDSC's own IC50 (+0.011, p = 0.003). It does **not** transport across
  laboratories better than AUC.
- A higher top concentration identifies ~20 points more of the unidentified curves (40.7% vs 15.0%
  at a similar dose).

# 4. Pre-registered outcomes, extension (docs/13)

| | outcome |
|---|---|
| E1a majority unidentified in the major screens | PASS for GDSC1, GDSC2, CCLE, gCSI, CTRPv2; **FAIL for PRISM** (42%) |
| E1b CCLE 60-90% | **FAIL** (56.6%) |
| E1 kill (CTRPv2 identifies a majority) | not triggered (46.2% identified) |
| E2 identified replicate better across labs | PASS, 15/15 lab pairs |
| E3 bounded measures transport better | **FAIL** |
| E4 capping breaks the t-test on CCLE | PASS (3.7×) |
| E5 genotype within lineage | PASS |
| E6 growth rate confounds identification | PASS |
| E7 headline metric is mostly drug identity | PASS |
| E8 multi-task network does not beat ridge | PASS |
| E9 higher dose rescues < 1/3 | **FAIL** gross (40.7%), pass net (20.5 points) |
| E10 bounded targets train as well | PASS |

# 5. Claims withdrawn or corrected (cumulative)

docs/09 §4 lists six. The extension adds:
7. Prior-work attribution: the extrapolation/capping observation is Pozdeyev et al. 2016, not npj
   Precision Oncology 2024.
8. docs/10 §6's ~78% estimate for CCLE: measured 55-57%.
9. docs/10's 1.80× t-test inflation: conservative subset; 4× overall.
10. docs/11 §5 "across screens use VIAB@C": withdrawn across laboratories (E3, E14).
11. "The published IC50 transports best across labs" (interim E3): selection artefact (E14).
12. "Extrapolation destroys tail signal across labs" (interim E2b): artefact of PharmacoGx's missing
    values; GDSC's own extrapolations keep tail signal, about half of it borrowed (E13).
13. docs/05's "11× above clinical exposure": 39× for the 16 least-identified drugs on the
    citable Cmax table (the drug set changed).

# 6. Honest limits

- Plasma Cmax is a crude reference for a 72-hour in vitro exposure; tumour exposure and metabolites
  differ.
- The general-sensitivity score uses the same line's other measured responses; it is a diagnostic,
  not a deployable predictor for an unseen line.
- The cross-laboratory analyses rely on PharmacoDB's harmonised processing; PharmacoGx IC50s are
  missing for most unidentified curves.
- Doubling times come from a different laboratory's culture (gCSI).
- ~~No published deep-learning code base was re-run~~ Closed 2026-11-19: E17 retrained GraphDRP,
  tCNNS and DeepCDR (docs/14 E17).
- Profile intervals are about 1.5 times too narrow for plate-to-plate variation (E21: the noise
  model is per well, with no plate effect); widening it raises the unidentified share to 80.0%.
- Replicate ceilings use plates that share cell stock; they overstate reproducibility.

# 7. Addendum, 2026-11-20: robustness pass (E20-E23, docs/13 and docs/14)

- **E20.** With the lower plateau fixed at zero (GDSC's own model), 21.7% of GDSC2 curves bound the
  IC50 in range against 22.4% identified; 98.5% of unidentified curves still cannot exclude an IC50
  above the top dose; only 14% reject full kill. The headline is not an artefact of the free
  plateau. E20c failed (half the curves have no upper limit at all, so the slope floor cannot move
  it).
- **E21.** On 53,262 plate-replicated pairs, identification agrees 90.4% (94.1% expected), but the
  intervals are 1.48 times too narrow for plate-to-plate variation (E21b failed). Widening the
  noise model gives 80.0% unidentified: the headline errs low.
- **E22.** The decomposition holds on GDSC1 (drug identity 88.1%, potency 1.3%) and CTRPv2 AAC
  (80.3%, 8.9%; a bounded target carries more within-drug signal).
- **E23.** A censored within-drug concordance index scores models without imputing unidentified
  values (ridge 0.745 vs published architectures 0.60 to 0.69 on new cell lines; drug-only
  predictors 0.5). E23c failed: rankings by pooled r and by this score agree more than predicted.
- Packaged as `ic50id/` (classifier + score), reproducing the released states on 99.999% of curves.
- Correction: "98.4% narrower than tenfold" was computed on all fitted curves; on the released set
  it is 98.5%.
