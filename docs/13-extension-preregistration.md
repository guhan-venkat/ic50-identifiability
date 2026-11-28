---
title: "EXTENSION PRE-REGISTRATION. Does the finding hold outside Sanger, and do the open gaps close?"
status: PRE-REGISTERED 2026-09-23, written after the PharmacoDB download started and BEFORE any curve from CCLE, CTRPv2, gCSI, PRISM, FIMM, GRAY or UHNBreast was inspected.
date: 2026-09-23
---

# 0. Why an extension

docs/09 §7 lists what the project did not establish. The largest gap is that everything was
measured on Sanger screens (GDSC1, GDSC2). CCLE's capping rule was tested by applying it to GDSC
curves. A reader at the Broad, Genentech or FIMM can fairly say the phenomenon may be specific to
Sanger's 7-point, 1000-fold design.

**New data route.** PharmacoDB (pharmacodb.ca, public GraphQL API, no login) serves per-dose
viability for ten studies, re-processed with one pipeline (PharmacoGx) and mapped to Cellosaurus
identifiers. Fetched with `tools/fetch_pharmacodb.py`. The DepMap portal remains Cloudflare-gated
and is not needed. CCLE's own 2015 release (per-dose medians and its capped IC50) was also
downloaded directly from `data.broadinstitute.org/ccle_legacy_data`.

# 1. Experiments and predictions (fixed before looking)

## E1. Identification across nine screens
Refit every curve in every screen with the same profile-likelihood machinery as docs/03, using a
screen-specific noise model estimated from that screen's own Hill residuals.

- **Prediction E1a.** In every screen with a majority of targeted agents (CCLE, CTRPv2, gCSI,
  PRISM, GDSC1), **more than half** of curves establish no IC50. Screens dominated by cytotoxics,
  or with very wide concentration ranges, may fall below half, and that is allowed.
- **Prediction E1b.** CCLE measured directly lands **between 60% and 90%** non-identified,
  bracketing the docs/10 §6 estimate of ~78%.
- **Kill.** If CTRPv2 (16 doses, typically up to ~10-66 µM) establishes an IC50 for the majority
  of its curves, the problem is a GDSC design artefact and the paper must say so in the title.

## E2. Cross-laboratory replication, stratified by identification
For (cell line, drug) pairs measured in GDSC2 and in another lab's screen (CTRPv2, gCSI, CCLE,
FIMM), correlate log IC50 within drug.

- **Prediction E2.** Pairs where both screens establish an IC50 replicate better than pairs where
  neither does, in every lab pairing with ≥ 500 overlapping pairs and ≥ 10 drugs.
- **Secondary.** Most of the pairwise disagreement documented in the 2013 to 2016 GDSC/CCLE
  consistency debate sits in pairs where at least one screen never established the value.
- **Kill.** Identified-identified agreement no better than neither-neither across labs.

## E3. Does bounded-measure transport hold across laboratories?
docs/11 §3 showed VIAB@C loses 0.025 when windows differ against AUC's 0.079, but only between two
Sanger screens. Repeat against CTRPv2 and gCSI.

- **Prediction E3.** VIAB@C (computed from each screen's raw doses, interpolated, no
  extrapolation) is less window-dependent than AUC across labs.
- **Kill.** VIAB@C drops at least as much as AUC between matched and mismatched windows.

## E4. CCLE's capping pathology, on CCLE's own data
Using CCLE's published IC50 (capped at 8 µM) and Cell Model Passports mutations, rerun the
docs/10 permutation null.

- **Prediction E4.** Welch t-test false-positive rate > 1.3× nominal on CCLE's capped IC50;
  Mann-Whitney within 1.1× nominal. (Only 24 drugs, so the estimate is noisier than docs/10.)

## E5. Censoring depends on genotype within lineage (docs/02 caveat 2)
Per drug × driver gene, a Cochran-Mantel-Haenszel test of identification status against mutation,
stratified by cancer type. Compared with a label-permutation null within cancer type.

- **Prediction E5.** More drug × gene tests significant at q < 0.05 than the permutation null
  gives, and the canonical pairs (BRAF with BRAF/MEK inhibitors, EGFR with EGFR inhibitors,
  ERBB2 with lapatinib) are among them in the correct direction.

## E6. Proliferation rate as a confounder of identification
Hafner et al. (Nat Methods 2016) showed that IC50 and Emax are confounded by division rate. If
slow-growing lines are systematically the unidentified ones, part of what docs/02 calls
biological is a growth-rate nuisance.

- **Prediction E6.** Within drug, after adjusting for cancer type, longer doubling time predicts
  non-identification in more drugs than a permutation null gives. The size of this effect is
  reported whatever it is; it is not expected to explain most of the docs/02 lineage effect.

## E7. How the field's headline metric decomposes
The common evaluation (random pair split, one pan-drug model, pooled Pearson on LN_IC50 across
all pairs) mixes between-drug variance, censoring detection and within-drug potency.

- **Prediction E7.** A predictor that knows only the drug identity reaches pooled Pearson ≥ 0.75
  on GDSC2 LN_IC50. Within-drug potency on identified pairs contributes less than 10% of the
  pooled explained variance of a typical model.

## E8. A modern multi-task network with drug structure
docs/12's MLP was sample-starved. Train one pan-drug network on GPU with cell-line features and
drug fingerprints, jointly predicting identification, potency and Emax, evaluated on held-out cell
lines under the docs/04 protocol.

- **Prediction E8.** Potency Spearman on identified pairs within drug does not exceed per-drug ridge
  (0.345) by more than 0.03. Reported whichever way it falls.

## E9. Would a higher top concentration help?
For pairs unidentified in GDSC2 and measured in a screen that tested higher concentrations, what
fraction becomes identified?

- **Prediction E9.** Fewer than one third. Most unidentified GDSC2 curves are flat, not shifted, so
  more concentration mostly does not produce an IC50.

## E10. Bounded targets for model training (docs/09 §7 gap)
Per-drug ridge trained on LN_IC50, Emax, per-drug VIAB@C and AUC. For each, report accuracy as a
fraction of that target's own plate-replicate ceiling, and cross-screen transport of predictions.

- **Prediction E10.** Fraction of ceiling is similar across targets (within 0.1), and the bounded
  targets transport across screens at least as well as LN_IC50 predictions do.

## E16. The conventions measured on PRISM's own curves (docs/09 §7 gap, second half)
Written 2026-10-21, before any PRISM association test was run (commit 0700669, where it was numbered E15; renamed E16 because docs/14 already has an E15). E4 closed the CCLE half of the gap.
PRISM does not cap: through PharmacoDB, the IC50 of a curve that never reaches 50% is mostly left
missing (76% of unidentified PRISM curves). Same permutation null as E4 (whole mutation profiles
shuffled across the lines screened for each drug), PRISM curves from PharmacoDB, Cell Model
Passports mutations. Arms:
  CAP     CCLE's rule on PRISM: log10 IC50 capped at the top concentration, missing set to the cap
  DROP    PharmacoGx IC50 as distributed, missing left missing (the convention users actually get)
  BOUNDED PRISM AAC

- **Prediction E16a.** CAP: Welch t false-positive rate > 1.3× nominal; Mann-Whitney ≤ 1.1×.
- **Prediction E16b.** DROP: both tests within 1.1× nominal. This is close to guaranteed, because
  under a shuffled-label null the missingness cannot depend on the labels. It is a sanity check,
  not evidence that dropping is harmless.
- **Prediction E16c.** DROP's cost is power, not false positives: with Mann-Whitney at q < 0.05,
  DROP finds fewer real associations than BOUNDED on the same drug × gene tests.

## E17. Published drug-response architectures under the paper's evaluation (docs/15 §6 limit)
Written 2026-11-19 12:10 ET, before any E17 model was trained or any E17 input file was built.
The manuscript's stated limit: "No published deep-learning code base was re-run; E7's gradient
boosting reproduces the pooled performance range those papers report." An ML reviewer will ask for
the published models themselves.

**Models** (architecture ported layer for layer from each official repository, PyTorch, molecular
graphs batched densely; published optimiser, learning rate, batch size and target transform):
  GraphDRP  Nguyen et al. 2022 (GINConvNet: 5 GIN layers on the drug graph, 3-layer 1D CNN on the
            735 GDSC genomic features; target 1/(1+e^(-0.1 LN_IC50)), sigmoid output; Adam 1e-4,
            batch 1024, up to 300 epochs, best validation MSE kept)
  tCNNS     Liu et al. 2019 (1D CNN on one-hot SMILES 188 x 28 and on the 735 genomic features;
            same target transform; Adam 1e-4, batch 100, stop after 10 epochs without validation
            improvement)
  DeepCDR   Liu et al. 2020 (GCN 256-256-256-100 on the drug graph with global max pooling; gene
            expression branch; regression on LN_IC50; Adam 1e-3, batch 64, patience 10).
            Deviation, fixed now: the 34,673-locus mutation matrix and methylation are not
            available for GDSC2's lines, so the mutation branch takes the same 735 genomic features
            through a dense branch shaped like the expression branch, and methylation is omitted.
Inputs: the 735 binary genomic features GDSC distributed with GraphDRP (PANCANCER_Genetic_feature,
by COSMIC ID); expression = the 2,000 top-variance genes used by E8; drugs = the 241 GDSC2 drugs
with PubChem structures. Pairs = E7's pairs restricted to lines with all inputs and drugs with
structure. Early stopping uses 10% of the training groups (pairs, cell lines or drugs), as in E8.
**Folds = E7's folds** (random pairs KFold(5, seed 0); held-out cells and held-out drugs
GroupKFold(5)), so E7's drug-mean, additive and gradient-boosting predictions are compared on the
identical test rows.

**Scoring** (identical to E7/E8/E11): pooled Pearson r on log10 IC50; exact split of explained
variance into between-drug, identification flag, extrapolated tail, potency on identified curves;
within-drug detection AUROC; within-drug potency Spearman against the profile-likelihood IC50 on
identified curves (drugs with >= 250 curves and >= 60 identified for the held-out-cell comparison).
Baselines on the same folds: per-drug ridge (205 features, alpha 200) and a general-sensitivity
score built ONLY from training rows (a line's mean within-drug rank over other drugs, the drug's
pathway excluded; no features). Under held-out cells that score is unavailable for a new line, so
the E11 feature-predicted version is used.

- **Prediction E17a (random pairs, the field's protocol).** Each published model reaches pooled
  r >= 0.85, and potency among identified curves supplies < 10% of its explained variance.
- **Prediction E17b (held-out cell lines).** No published model's median potency rho on identified
  curves exceeds per-drug ridge on the same folds by more than 0.03.
- **Prediction E17c (held-out drugs).** The best published model's median potency rho exceeds the
  training-only general-sensitivity score by less than 0.05.
- **What would change the paper.** If any model's potency share is >= 10% under random pairs, or it
  beats ridge by > 0.03 under held-out cells, the "what models learn" section is restricted to the
  model classes in E7/E8 and this result is reported against it.
- Compute: cloud GPUs (Modal).

## E20-E23. Pre-submission robustness
Written 2026-11-20, before any E20-E23 script was written or run. These come from a review of the
finished manuscript for the objections a reviewer would raise first. Compute is desktop CPU. Every
analysis uses the primary (Hill-sigma) states unless stated.

### E20. Does the 77.6% depend on the free lower plateau?
The primary model lets the lower plateau float, so any incomplete curve also fits "no IC50". GDSC's
own model fixes the bottom at zero (full kill). Refit every GDSC2 curve (curves.parquet) with
E_inf fixed at 0, on the primary EC50 x Hill grid (70 x 8, h from 0.3 to 5), the primary sigma
(sigma_hill.npy) and the primary 80 IC50 bins (IC50 = EC50 when E_inf = 0). Profile 95% interval
[lo, hi] at delta 3.84. Each curve is put in one of three groups against its own top dose
(log10 MAX_CONC): **in range** (hi <= top dose), **straddling** (lo <= top dose < hi) or **above
range** (lo > top dose). Also: the likelihood-ratio statistic of full kill against the free plateau,
D = SSE(fixed) - SSE(free); full kill is rejected when D > 3.84 (conservative, since E_inf = 0 is
on the boundary; 2.71 reported beside it). Slope sensitivity: the fixed-bottom fit is repeated with
the Hill grid restricted to h >= 0.5 and to h >= 1.0.

- **Prediction E20a.** The share of curves "in range" under full kill is within 5 points of the
  primary identified share (22.4%).
- **Prediction E20b.** Of curves unidentified under the primary model, >= 90% cannot exclude an
  IC50 above their top dose under full kill (straddling or above range).
- **Prediction E20c.** For those curves the upper end of the full-kill interval is set by the slope
  assumption, not the data: its median moves by more than one log10 unit when the slope floor is
  raised from 0.3 to 1.0.
- **Prediction E20d.** Fewer than half of unidentified curves reject full kill (D > 3.84): most are
  unidentified because the dose range ended, not because a plateau was measured.
- **What would change the paper.** If E20a fails because many more curves are bounded in range
  under full kill, the headline is restated as model-dependent, with both numbers.

### E21. Are the intervals calibrated on real replicate data?
E12 checked calibration on curves simulated from the model itself. GDSC2 screened 53,441 pairs on
two or more plates. Plate-level curves are built from raw wells exactly as in rep_ic50.py (pairs with
>= 2 plates of >= 5 wells; the first two plates by barcode order). Each plate curve is fitted with
the primary procedure (sigma from the linear-fit prediction and sigma_hill.npy, as in hillfit.py).
States use the primary grid. Intervals use a grid twice as fine (140 EC50 values, 160 IC50 bins),
because most primary intervals are one 0.19-log10 bin wide. For pairs identified on both plates,
z = (m_A - m_B) / sqrt(se_A^2 + se_B^2), with m the interval midpoint and se = (width + one bin) /
(2 x 1.96). **Expectation under the model:** simulate both plates of every pair from that pair's
primary fit (hillfit_hs.parquet) at each plate's own concentrations with the primary noise model,
refit with identical code, and compute the same statistics. The simulation absorbs grid and
finite-sample effects, so observed minus simulated isolates extra between-plate variation.

- **Prediction E21a.** Observed agreement on identification state between plates is within 5 points
  of the simulated agreement.
- **Prediction E21b.** The robust SD of z (1.4826 x MAD) on real pairs is at most 1.3 times the
  simulated one: real intervals are at most about 30% too narrow.
- **What would change the paper.** If E21b fails, the manuscript says the intervals are calibrated
  in simulation but too narrow on replicate data by the measured factor, and every claim about
  interval width is restated with that factor. If sigma is too small, the no-IC50 fit is rejected
  too often, so the unidentified share would be an underestimate; that direction is reported.

### E22. Is the metric decomposition specific to GDSC2?
E7 and E17 decompose the pooled metric on GDSC2 only. Repeat E7 (DRUG, ADD and GBM predictors,
identical settings and features; random pairs KFold(5, shuffle, seed 0) and held-out cell lines
GroupKFold(5)) on two more screens:
  GDSC1   rebuilt from GDSC1 raw wells with the GDSC2 pipeline unchanged (normalize.py, hillfit.py
          with linear sigma, sigmacheck.py, hillfit.py with GDSC1's own Hill sigma; states by the
          release.py rule). Target: GDSC1's published LN_IC50 (release 8.5), joined on
          (SANGER_MODEL_ID, DRUG_ID). GDSC1 is what GraphDRP, tCNNS and DeepCDR were first
          benchmarked on.
  CTRPv2  the nine-screen states (e1_fits.parquet). Target: AAC as distributed by PharmacoDB (the
          bounded target much of the field trains on for CTRP). Lines mapped to Cell Model Passports
          IDs by normalized name (lowercase alphanumerics) against model_name and synonyms;
          ambiguous names dropped. Duplicate (line, compound) curves: keep the one with most
          points, then lowest exp_id. No pathway indicators (CTRPv2 has no harmonized pathway
          annotation in these files).
Only lines with E7's features. Potency rho uses the profile-likelihood midpoint (GDSC1) or the
nine-screen profile midpoint (CTRPv2, sign flipped so that higher = more sensitive matches AAC).

- **Prediction E22a.** GDSC1, random pairs: drug identity alone gives pooled r >= 0.75, and potency
  on identified curves supplies < 10% of GBM's explained variance (E7's prediction, unchanged).
- **Prediction E22b.** CTRPv2 AAC, random pairs: between-drug differences supply >= 50% of GBM's
  explained variance and potency on identified curves < 10%.
- **Prediction E22c.** On both screens, under held-out cell lines, GBM's median within-drug potency
  rho on identified curves is below 0.45.
- **What would change the paper.** If E22a or E22b fails, the "what models learn" section is
  restricted to GDSC2 and the failure is reported.

### E23. One within-drug, censoring-aware score (a metric, not a blind test)
The manuscript recommends two numbers (detection AUROC and potency rho). A single score that uses
every curve without imputing a value: within each drug, a concordance index over comparable pairs.
Two identified curves are compared by their profile-likelihood IC50 (midpoint; pairs in the same
0.19 bin not compared). An identified curve i and an unidentified curve j are compared, with j the
more resistant, only when i's IC50 is <= j's top tested dose. Two unidentified curves are not
compared. A pair is concordant when the prediction orders it the same way; prediction ties count
0.5. Score = median over drugs with >= 10 identified and >= 10 unidentified curves. Reported with
its two parts (identified-identified and identified-unidentified concordance) and the share of
comparable pairs of each kind. Scored on every saved E7/E17 prediction (DRUG, ADD, GBM, ridge, GS,
GraphDRP, tCNNS, DeepCDR; random pairs, held-out cells, held-out drugs) and on E22's predictions.
These predictions were already scored by AUROC and rho, so E23 is not blind; what is fixed here is
the definition. Ceiling: the same score with plate A's mean viability predicting plate B (E21 data).

- **Property E23a (by construction).** The drug-mean predictor scores exactly 0.5 within every drug,
  whatever its pooled r.
- **Prediction E23b.** On held-out cell lines no published architecture scores above per-drug ridge.
- **Prediction E23c.** The ordering of predictors by random-pair pooled r and by held-out-cell score
  disagree: Kendall tau < 0.5 over the six predictors scored on both.

# 2. Discipline carried over

Every number comes from a saved output. Canonical associations check direction only. A failed
prediction is written up as failed. Anything found that contradicts docs/01-12 is corrected in
place and listed.
