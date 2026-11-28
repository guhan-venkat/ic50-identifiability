---
title: "Extension results. The finding holds in five laboratories; potency supplies 0.5% of a strong model's explained variance under the field's pooled metric; CCLE's capped IC50 inflates the t-test's false-positive rate on CCLE's own data."
status: Results, written as each experiment completes (2026-09-23 onward). Predictions in docs/13 were fixed before any of these data were inspected.
date: 2026-09-23
---

# 0. Two corrections to the project record, found during the extension

1. A prior-work attribution was wrong. docs/01 section 2 credited npj
   Precision Oncology 2024 (Ovchinnikova et al.) with the sentence "The GDSC extrapolated data from
   incomplete curves outside of the range of tested concentrations that produced high and
   inaccurate IC50 values" and with the CCLE 8 uM observation. The full text of that paper contains
   neither. The sentence is from Pozdeyev et al., Oncotarget 2016 (verified in full text), who also
   showed that capping inflated the GDSC-CCLE IC50 correlation on 15 shared drugs. Wang et al.
   (eLife 2020) quantified the extra uncertainty of IC50s beyond the top concentration and chose
   AUC because of it. Bouhaddou et al. (Nature 2016) showed that about 85% of CCLE/CGP pairs are
   insensitive and warned that fitting sigmoids to them distorts consistency conclusions.
   Ovchinnikova et al. 2024 is the right citation for a different point (drug identity dominates
   pan-drug evaluation).
2. docs/10 section 6 estimated that an 8 uM ceiling would leave about 78% of curves censored.
   Measured directly, CCLE is 55.3% capped in its own release, 56.6% unidentified by the docs/03
   refit and 52.5% by the model-free criterion (E1). The estimate was high by about 20 points
   because CCLE's 24 drugs include more cytotoxics than GDSC2's panel. The pre-registered band
   (60% to 90%) was not met.

# E5. Identification depends on genotype within lineage, but sparsely  (`tools/e5_genotype_censoring.py`)

Cochran-Mantel-Haenszel tests of identification (identified vs not) against genotype (mutant vs
wild type), stratified by cancer type; 32,318 drug x gene tests (175 drugs, 220 genes). Null: whole
mutation profiles shuffled within cancer type, three seeds.

| | observed | null (mean of 3) |
|---|---|---|
| q < 0.05 | 16 | 1.7 |
| nominal p < 0.05 | 6.34% | 4.97% |

- Every canonical pair points in the expected direction, 22 of 22 (BRAF with dabrafenib,
  trametinib, selumetinib, PD0325901; EGFR with afatinib, osimertinib; PIK3CA with five PI3K
  inhibitors; NRAS and KRAS with MEK inhibitors; TP53 with Nutlin-3a inverted, OR 0.014).
- Three reach q < 0.05 within lineage: TP53/Nutlin-3a (p = 5e-21), PIK3CA/alpelisib (OR 6.8,
  p = 1e-8), BRAF/dabrafenib (OR 22.9, p = 3e-6). TP53-mutant lines are less often identified for
  oxaliplatin (OR 0.24), dactinomycin (0.09) and 5-FU (0.28), the known p53 dependence of DNA
  damage response.
- Prediction E5: met (hits are about 9 times the null; canonical directions correct).

E5b, like for like (`tools/e5b_lineage_adjusted.py`). The same lineage-adjusted rank test
(partial correlation of mutation with the within-drug response rank, both residualised on cancer
type) on the same 32,324 drug x gene tests, for three encodings:

| encoding | q < 0.05 | null q < 0.05 | nominal p < 0.05 (null) |
|---|---|---|---|
| identified (binary) | 33 | 1 | 6.64% (4.58%) |
| LN_IC50 (extrapolated) | 92 | 0 | 9.29% (5.24%) |
| observed Emax | 50 | 0 | 7.82% (5.02%) |

Within lineage, genotype associations are far rarer than in unadjusted analyses (docs/05 found 838
unadjusted for LN_IC50): most pharmacogenomic signal in GDSC2 is lineage. What is left is carried
best by the extrapolated IC50; Emax carries 0.54 times as many associations and the binary label
0.36 times. The ordering matches docs/05 and docs/11 (bounded measures about 0.6 times, the binary
collapse worst), now shown on the within-lineage signal as well.

# E7. The pooled metric most papers report decomposes into drug identity, censoring and almost no potency  (`tools/e7_metric_decomposition.py`)

The target. Share of the total sum of squares of GDSC2 log10 IC50 (234,130 pairs):

| component | share |
|---|---|
| between drugs | 71.3% |
| within drug, identified vs not | 10.7% |
| within drug, among unidentified curves (extrapolated tail) | 15.6% |
| within drug, among identified curves (potency) | 2.4% |

The predictors. Out-of-fold, 5 folds. Pooled Pearson r is what most papers report.

| split | predictor | pooled r | between-drug | flag | tail | potency | within-drug r | detection AUROC | potency rho |
|---|---|---|---|---|---|---|---|---|---|
| random pairs | drug mean only | 0.844 | 100% | 0% | 0% | 0% | - | 0.48 | - |
| random pairs | drug + cell-line mean (no features) | 0.904 | 87.2% | 6.5% | 5.9% | 0.3% | 0.677 | 0.82 | 0.328 |
| random pairs | gradient boosting, 205 features | 0.927 | 82.9% | 8.7% | 7.8% | 0.5% | 0.724 | 0.86 | 0.418 |
| held-out cells | gradient boosting | 0.888 | 90.4% | 6.3% | 3.4% | -0.1% | 0.513 | 0.76 | 0.262 |
| held-out drugs | gradient boosting | 0.366 | 11.1% | 42.7% | 42.8% | 3.4% | 0.694 | 0.85 | 0.392 |

(Columns 4 to 7 are the exact split of the model's explained sum of squares along the same nesting
as the target decomposition.)

- Prediction E7: met on both counts. Drug identity alone gives pooled r = 0.844 (bar 0.75).
  Potency among identified curves supplies 0.5% of a strong model's explained variance under the
  random split and nothing under held-out cell lines (bar < 10%).
- A model with no biological features (drug mean + cell-line mean) reaches pooled r = 0.904 and a
  within-drug potency rho of 0.328 under the random split. That is about what ridge with
  expression reaches on held-out cells (0.345, docs/12). Random pair splits let the cell line's
  general sensitivity leak.
- Pooled r = 0.927 is in the range published deep models report on GDSC (e.g. DeepCDR, 0.923).
- Prior work: Ovchinnikova et al. 2024, Branson et al. 2025 and Codicè et al. 2025 showed that
  drug identity or target statistics drive much of reported performance. What is new here is the
  three-way split that isolates censoring detection and the extrapolated tail, and the size of
  the potency component: 2.4% of the target and 0.5% of the explained variance.

# E1. Identification across nine screens  (`tools/e1_multiscreen_fit.py`)

The uncalibrated run (plain SD noise model) is complete. The calibrated run (robust sigma,
per-screen chi-square rescaling), which is the primary one, is in progress; its table will be
filled in when it completes.

Uncalibrated, for the record:

| screen | curves | doses | top (median) | chi-square per df | unidentified | never <= 0.5 |
|---|---|---|---|---|---|---|
| CCLE | 11,589 | 8 | 8 uM | 0.95 | 57.1% | 52.5% |
| CTRPv2 | 379,533 | 16 | 66 uM | 0.78 | 54.1% | 45.8% |
| FIMM | 2,561 | 5 | 10 uM | 1.56 | 58.8% | 53.7% |
| GDSC1 | 368,495 | 9 | 10 uM | 0.75 | 66.9% | 61.3% |
| GDSC2 | 210,361 | 7 | 10 uM | 1.30 | 73.4% | 69.3% |
| GRAY | 9,756 | 9 | 66.7 uM | 0.02 (broken) | 80.0% | 32.9% |
| PRISM | 726,814 | 8 | 10 uM | 1.63 | 42.0% | 36.5% |
| UHNBreast | 648 | 9 | 30 uM | 0.12 | 29.9% | 25.2% |
| gCSI | 16,688 | 9 | 10 uM | 0.72 | 55.7% | 51.3% |

The kill condition in docs/13 was that CTRPv2, with 16 doses up to about 66 uM, would establish an
IC50 for most of its curves. It does not (45.9% identified). The problem is not a GDSC design
artefact.

# E6. Proliferation rate confounds identification, but does not explain the lineage effect  (`tools/e6_growth_rate.py`)

gCSI doubling times (Haverty et al. 2016) matched to 437 GDSC2 lines, 112,225 curves, 158 drugs.
Per drug, partial correlation with log doubling time after residualising on cancer type; null
shuffles doubling times within cancer type.

| outcome | drugs q < 0.05 (null) | median partial r | direction |
|---|---|---|---|
| identified (binary) | 66 / 158 (0) | -0.093 | slower lines are less often identified in 89% of drugs |
| within-drug rank of LN_IC50 | 114 / 158 | +0.176 | slower lines have a higher IC50 in 94% |

- The strongest effects are antimitotics and cell-cycle agents: vinorelbine (r = -0.32),
  BI-2536 (PLK1, -0.33), vinblastine, docetaxel, WEE1 inhibitor, pevonedistat. This is the
  division-number dependence Hafner et al. (2016) and Fallahi-Sichani et al. (2013) describe.
- Growth rate is not what docs/02 measured, however. For identification, cancer type gives a
  median McFadden R-squared of 0.136; doubling time alone gives 0.013, i.e. 9% of the lineage
  effect; both together give 0.152. The lineage dependence of identification survives adjustment.
- Prediction E6: met as stated (effect in more drugs than the null, not most of the lineage
  effect). Consequence for the paper: part of every IC50-based label, identified or not, tracks
  how fast the line divides in 72 hours. That is an argument for GR metrics, which this project
  did not test (gCSI publishes them; GDSC2 does not have the time-zero counts needed).
- Caveat: doubling times come from a different laboratory's culture of the same lines.

# E8. A pan-drug multi-task network with drug structure does not beat per-drug ridge  (`tools/e8_multitask_net.py`)

One network over all 234,130 pairs (944 lines, 294 drugs; 241 with PubChem structures as 2,048-bit
Morgan fingerprints, the rest flagged), cell input 2,422 features (422 mutation/tissue + 2,000
top-variance genes), trained on an RTX 5060 Ti with early stopping on held-out lines. 138 drugs
(>= 250 curves, >= 60 identified). Potency = Spearman against the profile-likelihood IC50 on
identified pairs.

| held-out cell lines | potency rho | detection AUROC | vs ridge (paired Wilcoxon) | % of 0.885 ceiling |
|---|---|---|---|---|
| per-drug ridge (205 features) | 0.334 | 0.763 | - | 38% |
| NET-STD (trained on LN_IC50) | 0.309 | 0.756 | -0.025 (p = 3e-5) | 35% |
| NET-MT, LN_IC50 head | 0.301 | 0.755 | -0.027 (p = 1e-6) | 34% |
| NET-MT, potency head | 0.239 | 0.753 | -0.070 (p = 3e-13) | 27% |

- Prediction E8: met. The network does not exceed ridge (it is worse). The limit stated in docs/12
  ("the MLP is sample-starved") is now closed: sharing across drugs, drug structure, cell features
  12 times richer and GPU training do not close the gap.
- The dedicated potency head, trained only on identified pairs, is the worst arm. With about 22%
  of pairs identified it sees a fifth of the data, and the extrapolated values it discards still
  carry ordinal information (docs/05, docs/06).
- An unplanned result, which became E11: on held-out drugs the same network ranks cell lines
  within an unseen drug at potency rho = 0.413 (detection 0.831), better than on held-out cell
  lines. E7's gradient boosting showed the same (0.392 vs 0.262).

# E11. Most within-drug "potency" that models capture is the cell line's general sensitivity  (`tools/e11_general_sensitivity.py`)

GS is a line's mean within-drug response rank over other drugs (the drug and any duplicate
removed; in the strict version its whole pathway removed). It uses no features and no information
about the drug being scored. 160 drugs, same scoring as E8.

| predictor | potency rho | detection AUROC |
|---|---|---|
| GS, drug left out | 0.365 | 0.802 |
| GS, whole pathway left out | 0.362 | 0.800 |
| GS from bounded Emax, pathway left out | 0.365 | 0.794 |
| GS predicted from the 205 features (held-out lines) | 0.271 | 0.709 |
| per-drug ridge, same folds | 0.349 | 0.749 |

- A cell line's measured response to unrelated drugs predicts its potency for a new drug better
  than its genome and transcriptome do, and better on detection by 0.05 AUROC.
- Per-drug ridge beats predicted GS by only +0.059 (p = 7e-14, better in 74% of drugs), and its
  predictions correlate at rho = 0.738 with predicted GS. Most of what a per-drug model learns is
  the general axis.
- The drug-specific residue is concentrated where pharmacogenomic markers are known: per-drug
  ridge gains +0.37 over GS in ERK/MAPK inhibitors and +0.51 in EGFR inhibitors, against
  -0.01 to +0.06 in mitosis, cell-cycle, cytoskeleton and chromatin drugs.
- What GS is: cancer type explains 34% of it, doubling time 7% alone (41.8% together on the 437
  lines with doubling times); suspension lines are much more sensitive (median rank 0.27 vs
  0.55). The rest is a cell-intrinsic property these features do not capture.
- Prior work: Geeleher et al. (Genome Biol 2016) described a general level of drug sensitivity
  and showed that adjusting for it improves biomarker discovery. New here: it is the dominant
  component of the within-drug potency signal that models reach, and it beats feature-based models.
- Consequence for the ceiling argument (docs/08, docs/12): the gap from about 0.35 to 0.885 is not
  one modelling problem. Roughly, it is a drug-agnostic axis worth about 0.36 that features
  predict poorly (0.27), plus drug-specific signal that is large only for a few pathways.

# P5 on a citable Cmax source  (`tools/p5_liston.py`)

The hand-entered Cmax table (40 drugs, no per-drug citation) was the weakest part of the project
(docs/05 section 6.3). Liston & Davis (Clin Cancer Res 2017;23:3489-98, Tables 1-2) list Cmax at
the highest recommended dose for every FDA-approved small-molecule oncology drug, from the label or
one selected primary PK study. The tables were parsed from the article HTML (PMC5511563). 53 GDSC2
drugs match (49,150 curves). Where two regimens are listed, the higher Cmax is used (conservative).

Validation of the old table. For the 34 drugs in both, the median ratio hand/Liston is 1.04, 85%
are within 3 times, 97% are within 10 times, and Spearman is 0.946. The one bad entry was
vinblastine (hand 0.5 uM, Liston 0.035 uM, 14 times).

Excluded: bleomycin, whose Liston entry (1,000,000 ng/mL after 15 mg/m2, i.e. 706 uM) is
implausible by orders of magnitude and is almost certainly a units error in the source.

| IC50 above clinical Cmax | identified | not identified |
|---|---|---|
| total Cmax (primary) | 25.1% | 84.0% |
| Cmax x 3 | 14.7% | 73.0% |
| Cmax / 3 | 39.3% | 89.4% |
| free Cmax (Liston protein binding, 50 drugs) | 45.0% | 90.4% |

Per drug (45 drugs with >= 5 curves in each group): median 16.7% vs 97.0%; higher when
unidentified in 96% of drugs (Wilcoxon p = 1.1e-8). The original P5 (24.2% vs 85.1%) reproduces on
a citable source.

Screening design, restated on Liston. 22 of 53 drugs are screened to a top concentration below
their clinical Cmax. Six of them are also identified in < 5% of curves, so the screen cannot say
whether they act at clinical exposure:

| drug | top tested / Cmax | identified | GDSC median IC50 (uM) |
|---|---|---|---|
| cyclophosphamide (prodrug) | 0.08 | 0.0% | 191 |
| vismodegib | 0.30 | 0.3% | 142 |
| dacarbazine (prodrug) | 0.58 | 0.4% | 260 |
| erlotinib | 0.64 | 3.6% | 17.6 |
| temozolomide | 0.80 | 2.4% | 596 |
| rucaparib | 0.83 | 0.9% | 55.2 |

Rapamycin leaves the list: Liston's Cmax (0.016 uM) is below GDSC2's top concentration. 16 of 53
drugs are identified in < 5% of curves; for them the median reported IC50 is 121 uM against a
median Cmax of 1.76 uM (39 times; docs/05 said 11 times on the hand table and a different drug
set).

# E12. The profile-likelihood classifier is calibrated  (`tools/e12_coverage.py`)

Parametric simulation: 20,000 random GDSC2 curves, each curve's own Hill-sigma fit and
concentrations taken as truth, new viabilities drawn with the heteroscedastic noise model, refit
with identical code.

| truth | n | called POINT | 95% CI covers truth |
|---|---|---|---|
| IC50 exists, inside tested range | 4,975 | 89.2% | 92.7% |
| IC50 exists, above tested range | 2,596 | 4.6% | - |
| no IC50 (Einf >= 0.5) | 12,429 | 0.8% (false) | - |

- Of all POINT calls, 2.2% have no true IC50, so the identified set contains few curves without
  one.
- Coverage is 92.7% against nominal 95%, a small shortfall attributable to the finite IC50 grid
  and to sigma being evaluated at the observed rather than the true viability.
- The simulated UNINFORMATIVE share (76.7%) reproduces the real one (77.6%).
- LOWER = 0 in simulation as well: the absence of lower bounds is structural, not empirical. Under
  a Hill model with a free lower asymptote, any curve that has not crossed 50% is also fit
  acceptably by a plateau above 50%, so the data can never bound the IC50 from below. An
  extrapolated IC50 is therefore a statement of the assumption that the curve eventually reaches
  zero (GDSC's model fixes the bottom asymptote), not of the data. This is the most direct way to
  state the thesis.

# E10. For model training, a bounded per-drug target loses nothing measurable  (`tools/e10_targets.py`)

Plate-replicate reliability of each target, rebuilt from raw wells (53,441 pairs on >= 2 plates,
231,587 replicate instances), within drug, median over drugs; then per-drug ridge (205 features,
held-out cell lines, 160 drugs).

| target | replicate rho | ceiling sqrt(rho) | ridge accuracy (own target) | % of own ceiling | potency rho on identified pairs |
|---|---|---|---|---|---|
| extrapolated log IC50 (2-parameter refit, bottom fixed at 0) | 0.618 | 0.786 | 0.400 | 51% | 0.288 |
| GDSC's LN_IC50 (multilevel fit) | - | - | 0.522 | - | 0.343 |
| observed Emax | 0.668 | 0.817 | 0.455 | 56% | 0.303 |
| AUC over the tested window | 0.572 | 0.757 | 0.370 | 49% | 0.318 |
| viability at a per-drug reference (VIAB@REF) | 0.669 | 0.818 | 0.423 | 52% | 0.351 |

Paired against training on GDSC's LN_IC50 (potency on identified pairs): VIAB@REF +0.011
(p = 0.0026, n = 158); AUC -0.011 (p = 2e-5); Emax -0.034 (p = 2e-19).

- Prediction E10: met. Each target reaches 49% to 56% of its own ceiling (spread 0.07 < 0.1).
- The bounded targets are more reproducible across plates than the extrapolated IC50 (0.67 vs
  0.62). The extrapolated value adds fitting variance on top of the measurement.
- A model trained on VIAB@REF ranks potency at least as well as one trained on GDSC's own
  LN_IC50. docs/11 found that bounded measures recover about 60% of biomarker associations; for
  prediction the cost disappears. The constructive recommendation is therefore stronger than
  docs/11 stated: train on VIAB@REF, and nothing measurable is lost on the task the field reports.
- GDSC's multilevel IC50 (Vis et al. 2016) is better predicted than a per-curve 2-parameter
  refit (0.522 vs 0.400), consistent with it borrowing strength across curves. Its replicate
  reliability cannot be computed from single-plate refits, so it has no own-ceiling entry.

# E4. On CCLE's own data the capped IC50 inflates t-test false positives; the docs/10 figure was conservative  (`tools/e4_ccle_capping.py`)

CCLE 2015 release: 24 drugs, 449 lines with Cell Model Passports mutations, 55.3% of IC50s capped
at 8 uM. Null: whole mutation profiles shuffled across the lines screened for each drug (20
permutations, 69,220 null tests); every drug x driver gene with >= 8 mutants. The same code was
run on GDSC2 with CCLE's rule applied to GDSC's IC50 (3 permutations, 213,264 null tests).
Undefined tests (every line at the cap) are scored as not significant.

| false-positive rate at p < 0.05 | Welch t | Mann-Whitney |
|---|---|---|
| CCLE, published capped IC50 | 18.39% (3.68x) | 4.51% |
| CCLE, extrapolated IC50 for the same curves (PharmacoGx) | 6.28% (1.26x) | 4.75% |
| CCLE, activity area (bounded) | 7.53% (1.51x) | 4.99% |
| GDSC2, capped | 19.96% (3.99x) | 4.57% |
| GDSC2, extrapolated (published) | 5.21% (1.04x) | 4.80% |
| GDSC2, 1 - AUC (bounded) | 8.74% (1.75x) | 4.91% |

Prediction E4: met (the bar was > 1.3 times for the t-test and <= 1.1 times for Mann-Whitney).

Real associations at q < 0.05 on CCLE: 539 under the capped t-test, 13 under Mann-Whitney. On
GDSC2: 11,941 vs 1,032.

The inflation scales with capping and with rarity of the mutation (GDSC2 null):

| drug capped fraction | <= 0.5 | 0.5-0.75 | 0.75-0.9 | 0.9-0.95 | 0.95-0.98 | 0.98-0.99 | > 0.99 |
|---|---|---|---|---|---|---|---|
| capped t-test FPR | 6.6% | 12.0% | 21.7% | 41.9% | 56.1% | 60.4% | 11.6%* |

\* above 99% capped, 19% of tests are undefined (all lines at the cap) and so cannot be significant.

| mutant lines | 8-10 | 11-15 | 16-25 | 26-50 | 51-100 | > 100 |
|---|---|---|---|---|---|---|
| capped t-test FPR | 25.2% | 21.9% | 18.6% | 14.2% | 9.3% | 7.4% |
| extrapolated IC50 | 5.3% | 5.3% | 5.2% | 5.1% | 4.8% | 5.1% |

CCLE by capped fraction: 7.1% (<= 25% capped) rising to 44.8% (> 90%); per-drug Spearman 0.92.

Correction to docs/10. docs/10 reported 9.18% (1.80 times). That figure is reproducible under its
own restrictions: the 60 most frequently mutated genes and drugs with >= 30 identified curves,
which excludes the regimes where the inflation is largest (rare mutations, heavily capped drugs).
Top-60 genes on all drugs gives 12.6%. Over all testable drug x gene pairs the inflation is 4
times, and 5 times for mutations carried by 8 to 10 lines. The mechanism is unchanged: a point
mass at the cap collapses the variance of small groups. The docs/10 statement was correct but
conservative; the manuscript reports the general figure with its dependence on group size and
capped fraction.

# E1 (final). Identification across nine screens, calibrated noise model  (`tools/e1_multiscreen_fit.py`)

Robust sigma per screen, with one scale factor per screen so that the median chi-square per df
matches its expectation. 1,726,445 curves.

| screen | lab | curves | doses | top (median) | sigma scale | chi-square per df | not identified | never <= 0.5 (model-free) |
|---|---|---|---|---|---|---|---|---|
| GDSC2 | Sanger | 210,361 | 7 | 10 uM | 1.56 | 0.84 | 73.9% | 69.3% |
| GDSC1 | Sanger | 368,495 | 9 | 10 uM | 1.53 | 0.89 | 66.4% | 61.3% |
| FIMM | FIMM | 2,561 | 5 | 10 uM | 2.26 | 0.69 | 58.7% | 53.7% |
| CCLE | Broad/Novartis | 11,589 | 8 | 8 uM | 1.51 | 0.87 | 56.6% | 52.5% |
| gCSI | Genentech | 16,688 | 9 | 10 uM | 1.34 | 0.89 | 55.5% | 51.3% |
| CTRPv2 | Broad | 379,533 | 16 | 66 uM | 1.29 | 0.95 | 53.8% | 45.8% |
| PRISM | Broad | 726,814 | 8 | 10 uM | 1.88 | 0.87 | 42.2% | 36.5% |
| GRAY | OHSU/LBNL | 9,756 | 9 | 66.7 uM | 1.36 | 0.89 | 40.2% | 32.9% |
| UHNBreast | UHN Toronto | 648 | 9 | 30 uM | 1.35 | 0.89 | 30.7% | 25.2% |

- LOWER = 0 in every screen, including CTRPv2's 16-dose, 33,000-fold design.
- Uncalibrated (plain SD) run for comparison: 57.1, 54.1, 58.8, 66.9, 73.4, 80.0 (GRAY, broken
  sigma), 42.0, 29.9, 55.7%. Calibration changes no screen by more than 1 point except GRAY, whose
  raw noise model was corrupted by outlier responses.
- GDSC2 through PharmacoDB's processing gives 73.9% against 77.6% from my raw-well pipeline.
- Prediction E1a: met for CCLE, CTRPv2, gCSI and GDSC1 (> 50%); not met for PRISM (42.2%). PRISM
  is a pooled, barcoded 5-day assay with noisier viability (sigma scale 1.88; responses above 100%
  common), a different design from the others. GRAY and UHNBreast are small breast panels rich in
  cytotoxics and screened to 30 to 67 uM; below half was allowed for them.
- Prediction E1b: not met. CCLE's 56.6% is below the 60% to 90% band (the docs/10 estimate of
  about 78% was too high).
- Kill condition not met: CTRPv2 identifies 46.2%, not a majority. The phenomenon is not a GDSC
  design artefact. Across the six screens with >= 10,000 curves it ranges from 42% to 74%.

# E2. Cross-laboratory replication by identification  (`tools/e2_crosslab.py`, `tools/e2b_neither_stratum.py`)

Pairs matched through PharmacoDB identifiers. Within-drug Spearman of log IC50 (PharmacoGx values),
median over drugs with >= 20 shared lines.

- Pairs identified in both screens replicate better than pairs identified in neither in 15 of 15
  lab pairs (both: median 0.43; e.g. GDSC2-CCLE 0.57, CCLE-gCSI 0.74, GDSC2-CTRPv2 0.49).
  Prediction E2: met.
- A caveat changes the interpretation of the "neither" stratum. PharmacoGx returns no IC50 for
  61% to 76% of unidentified curves, so its "neither" correlation (median 0.04) is computed on a
  selected minority. It must not be read as "extrapolated values carry nothing".
- Check with an extrapolation that exists for every curve (GDSC's own published IC50, GDSC1 vs
  GDSC2, 104,623 pairs, within drug): both identified 0.388 (80 drugs), neither identified 0.265
  (115 drugs), AUC in the neither stratum 0.184. GDSC's multilevel extrapolation keeps reproducible
  ordinal information in the tail, more than AUC does. This supports docs/05 ("ordinally
  informative") and shows that how much tail information an extrapolated IC50 keeps depends on the
  fitting pipeline.
- Bounded measures in the neither stratum, cross-lab (PharmacoDB curves): Emax 0.160, in-window
  AUC 0.178, AAC 0.206, VIAB@1 uM 0.194, VIAB@10 uM 0.204; both-identified stratum 0.36 to 0.43.
  The Emax spread is the same in both strata (IQR 0.23 vs 0.22), so this is not range restriction:
  resistant lines carry a small, reproducible partial-response signal.
- Withdrawn before it was written into anything: an interim reading that "extrapolation destroys
  reproducible tail signal across labs" came from the PharmacoGx subset; GDSC's own values
  contradict it.

# E3. Bounded measures do not transport better than AUC across laboratories  (prediction not met)

Median over lab pairs of the within-drug Spearman, same concentration window vs different:

| measure | all | same window | different window | drop |
|---|---|---|---|---|
| log IC50 (PharmacoGx) | 0.436 | 0.379 | 0.435 | -0.024 |
| AAC (PharmacoGx) | 0.372 | 0.415 | 0.355 | 0.062 |
| AUC over tested window | 0.297 | 0.357 | 0.286 | 0.062 |
| observed Emax | 0.330 | 0.386 | 0.306 | 0.080 |
| VIAB@1 uM | 0.353 | 0.354 | 0.327 | 0.062 |
| VIAB@10 uM | 0.387 | 0.375 | 0.387 | -0.020 |

- Prediction E3: not met. Across laboratories VIAB@1 uM is as window-dependent as AUC (drop 0.062
  each). docs/11 section 3 found VIAB@1 uM 3 times less window-dependent than AUC, but between two
  Sanger screens on the same cell stocks; that advantage does not generalise across laboratories.
  Same-window and different-window pairs are also different drugs, so these drops mix window
  effects with drug composition in both analyses.
- ~~The published log IC50 transports best overall~~ (corrected by E14, below: selection
  artefact). PharmacoGx returns no IC50 for most unidentified curves, so the log IC50 row is
  computed on a more responsive subset with a wider range.
- Correction to docs/11 section 5, recommendation 2 ("across screens use VIAB@C"): withdrawn.
  Across laboratories no bounded measure beats the IC50 as a ranking. The case for VIAB@REF rests
  on semantics, replicate reliability and trainability (E10), not on cross-lab transport.

# E9. A higher top concentration rescues a substantial minority  (prediction not met)

For pairs unidentified in one screen and screened in another to >= 3 times the top concentration
(median 6.6 times), the second screen identifies an IC50 in 40.7% of cases (excluding PRISM). The
rate is 15.0% when the second screen used a similar top concentration (the background rate of
disagreement). The median net rescue is 20.5 points over 23 screen pairs. Examples: GDSC2 to
CTRPv2 (13 times higher) 46.6% vs 11.5%; GDSC2 to CCLE 39.9% vs 14.8%; gCSI to CTRPv2 37.3 points
net.

- Prediction E9 ("fewer than one third"): not met on the gross rate (40.7%), met on the net rate
  (20.5 points). Either way, a meaningful fraction of unidentified curves are right-shifted
  rather than flat: extending the top concentration by about 5 to 10 times would identify roughly
  one in five of them. The majority stay unidentified.
- This sharpens the screening-design recommendation: for approved drugs screened below Cmax
  (P5-Liston), raising the top concentration is expected to recover a fifth to two fifths of
  their curves.

# E13. The ordinal information in GDSC's extrapolated IC50s is partly imported from other drugs  (`tools/e13_imported_information.py`)

Mechanism. GDSC fits IC50s with a multilevel model (Vis et al. 2016) that fixes the asymptotes at
100% and 0% (so it always extrapolates) and gives each cell line a position effect shared across
all drugs (verified in the paper's text: "both the parameters bpos and bshape are allowed to vary
across the cell lines"; "only bpos varies across cell line-drug pairs"). For a curve that never
reaches 50%, the data barely constrain position, so the published IC50 is pulled toward the line's
behaviour on other drugs.

Test 1. Within drug, Spearman of each encoding with GS (the line's mean rank over other drugs,
drug name and pathway excluded):

| encoding | identified curves (183 drugs) | unidentified curves (291 drugs) |
|---|---|---|
| GDSC published IC50 (pooled, extrapolated) | 0.500 | 0.569 |
| unpooled extrapolation of the same curve (2-parameter, bottom 0) | 0.382 | 0.221 |
| observed Emax | 0.449 | 0.220 |
| viability at top dose | 0.450 | 0.217 |
| 1 - AUC | 0.196 | -0.068 |

On unidentified curves the pooled IC50 exceeds the unpooled extrapolation by +0.307 (higher in
100% of 291 drugs, Wilcoxon p = 1.8e-49). The data themselves (Emax, top-dose viability, unpooled
fit) carry about 0.22; about 0.35 more comes from the model.

Test 2. GDSC2 vs GDSC1 (both screens fitted with the same kind of model), pairs unidentified in
both, 113 drugs: within-drug replication of the published IC50 is 0.265, falling to 0.144 after
partialling out GS; for AUC it is 0.184, falling to 0.180. About half of the extrapolated IC50's
cross-screen tail replication is shared general sensitivity imported into both screens' fits.

Consequence. docs/05's "ordinally informative" stands, but part of that information did not come
from the experiment that produced the curve. It is the cell line's response to other drugs,
borrowed by the fitting model. This also explains E7 and E11: models trained on LN_IC50 learn the
general-sensitivity axis because the target contains it.

# E13b. Most of the extrapolated IC50's extra biomarker power is imported general sensitivity  (`tools/e13b_biomarkers_gs.py`)

58,410 drug x gene Mann-Whitney tests (284 drugs, 214 genes) on within-drug ranks, raw and
residualised on GS (computed from other drugs' Emax ranks, pathway excluded, so the covariate
contains no extrapolation; Geeleher et al. 2016).

| encoding | raw q < 0.05 | GS-adjusted | retained |
|---|---|---|---|
| published IC50 | 766 | 265 | 28% |
| observed Emax | 382 | 202 | 41% |
| Emax / IC50 | 0.50 | 0.76 | |

- By drug censoring (IC50 raw to adjusted; Emax raw to adjusted): <= 50% censored, 109 to 23 and
  82 to 26; > 90% censored, 341 to 105 and 109 to 67.
- Lost IC50 hits are dominated by genes that shift general sensitivity: KRAS (123), CREBBP, MYC,
  NCOR2, BAX, EZH2, STAG2, KMT2D.
- Every canonical association survives and strengthens after adjustment: BRAF/dabrafenib
  q 2.9e-25 to 1.1e-28, PIK3CA/alpelisib 2.1e-8 to 9.6e-16, PIK3CA/pictilisib 3.8e-3 to 8.5e-8,
  TP53/Nutlin-3a 5.0e-50 to 3.9e-59, KRAS/trametinib 5.6e-8 to 6.6e-10.
- This refines docs/11. Bounded measures recover about 60% of the extrapolated IC50's
  associations raw, and 76% once general sensitivity is removed. Much of the IC50's advantage
  consists of associations that are not specific to the drug being tested. (Genes that change
  general sensitivity can still be biology worth knowing; they are not drug-specific biomarkers.)


# E14. Fair transport comparison, VIAB@REF across laboratories, and which curves a higher dose rescues  (`tools/e14_rescue_viabref.py`)

(a) Transport on identical pairs. Within-drug cross-lab Spearman, median over lab pairs, for the
176 compounds with a GDSC2 reference concentration (VIAB@REF interpolated from each screen's own
doses at the drug's median identified GDSC2 IC50; 410,021 curves):

| comparison | AAC | VIAB@1 uM | AUC (window) | VIAB@REF | log IC50 |
|---|---|---|---|---|---|
| pairs where every measure exists in both screens | 0.497 | 0.463 | 0.456 | 0.455 | 0.450 |
| all pairs, unreached IC50 ranked as most resistant | 0.392 | 0.352 | 0.343 | 0.332 | 0.268 |
| window drop (same - different), all pairs | 0.026 | -0.006 | 0.040 | -0.017 | -0.018 |

- Correction to E3. On identical pairs no measure transports clearly better than the others; the
  area-type AAC is best by about 0.04. When the IC50 must represent every curve, with unreached
  values treated as censored, it transports worst (0.268). The E3 statement that the log IC50
  transports best was a selection artefact.
- VIAB@REF is window-independent (drop -0.017) as designed, but its cross-lab agreement is not
  higher than AUC's. The case for VIAB@REF is semantic validity, within-screen replicate
  reliability (0.669 vs 0.618, E10) and trainability (E10); it is not superior cross-lab
  transport. The manuscript states it that way.

(b) Rescue by a higher dose. 66,151 unidentified curves (in GDSC2, GDSC1, CCLE or gCSI) with a
partner screen at >= 3 times the top concentration (PRISM excluded): 41.1% are identified in the
partner.

| viability at the top tested dose | <= 0.6 | 0.6-0.7 | 0.7-0.8 | 0.8-0.9 | 0.9-1.0 | > 1.0 |
|---|---|---|---|---|---|---|
| identified at the higher dose | 58.6% | 50.7% | 43.0% | 37.4% | 33.9% | 33.2% |

- AUROC for predicting rescue: viability at the top dose 0.600, minimum viability 0.589, fitted
  asymptote 0.590; all four features with the dose ratio 0.638 (5-fold CV). Curves already bending
  at the top dose are more often right-shifted, but a single curve says only a little about whether
  more concentration would identify it. Even curves that are flat at the top dose (viability
  > 0.9) are identified 33% to 34% of the time by a higher-dose screen, against 15.0% by a screen
  at a similar dose (E9). Part of the rescue therefore applies to flat curves too.

# E1c. On the same drugs, design decides how many curves are identified

22 compounds screened in at least five of GDSC2, GDSC1, CTRPv2, CCLE, gCSI and PRISM (5-FU,
AZD7762, AZD8055, bortezomib, crizotinib, dabrafenib, dasatinib, docetaxel, erlotinib, gefitinib,
gemcitabine, lapatinib, MK-2206, nilotinib, PLX4720, paclitaxel, palbociclib, pictilisib,
selumetinib, sorafenib, tanespimycin, vorinostat):

| screen | GDSC2 | GDSC1 | CCLE | gCSI | CTRPv2 | PRISM |
|---|---|---|---|---|---|---|
| not identified | 73.1% | 67.4% | 61.8% | 57.1% | 39.0% | 36.8% |
| median top concentration (uM) | 4 | 4 | 8 | 10 | 33 | 10 |

For identical compounds the unidentified share spans 37% to 73%. The screens with the highest top
concentrations (CTRPv2) identify the most, consistent with E9. PRISM identifies many curves at
10 uM with a 5-day pooled assay and noisier viability. For the 65 compounds in >= 4 screens:
GDSC2 71.9%, GDSC1 69.6%, gCSI 57.6%, CCLE 52.4%, CTRPv2 39.9%, PRISM 39.2%.

# E15. Growth-rate metrics reduce the problem but do not remove it

gCSI GR metrics (Hafner et al.), 16,688 curves: GR50 is infinite or above the highest tested
concentration for 42.4% (35.5% infinite or undefined), and GRmax > 0.5 (the growth rate is never
halved) for 41.1%. The IC50-based analysis leaves 55.5% of gCSI curves unidentified. GR metrics
correct the division-rate confound (E6) and identify more curves, but a large share of GR50
values would still be extrapolations.

# E16. The conventions on PRISM's own curves: capping inflates the t-test, dropping costs power  (`tools/e16_prism_conventions.py`)

This closes the second half of the docs/09 section 7 gap (E4 closed the CCLE half). PRISM does not
cap: through PharmacoDB, 75.9% of its unidentified curves have no IC50 at all. 726,814 curves;
586,010 drug x line values (1,437 drugs, 432 lines with Cell Model Passports mutations), 39.9%
capped under CCLE's rule. Same null as E4, 3 permutations, 636,048 null tests. Undefined tests
(fewer than 5 defined lines in a group) score p = 1.

| false-positive rate at p < 0.05 | Welch t | Mann-Whitney | tests undefined |
|---|---|---|---|
| CAP (CCLE's rule on PRISM curves) | 12.48% (2.50x) | 4.93% (0.99x) | 0.0% |
| DROP (PharmacoGx IC50, missing left missing) | 5.31% (1.06x) | 3.96% (0.79x) | 19.6% |
| BOUNDED (AAC) | 9.68% (1.94x) | 4.89% (0.98x) | 0.0% |

- Prediction E16a: met (t-test > 1.3 times, Mann-Whitney <= 1.1 times). The capped t-test rises
  with the capped fraction: 6.3% (<= 25% capped, 682 drugs) to 27.7% (> 90% capped, 248 drugs).
- Prediction E16b: met, as expected by construction. Mann-Whitney is conservative (0.79 times)
  because 19.6% of tests lose too many lines to run and score as not significant. In the most
  capped drugs DROP's t-test falls to 1.4%: those drugs have almost nothing left to test.
- Prediction E16c: met. Real associations at q < 0.05 by Mann-Whitney: DROP 103, BOUNDED 158,
  CAP 290 (BH over the same 212,016 tests). DROP recovers 54.4% of the BOUNDED hits, and the loss
  is directional: 33.3% of associations where mutants are more resistant, against 63.6% where
  they are more sensitive. Dropping removes the resistant lines, so resistance markers are the
  ones it loses.
- Not predicted: AAC also inflates the Welch t-test on PRISM (1.94 times; 24.6% in > 90%-capped
  drugs), as it did on CCLE (1.51 times) and GDSC2 (1.75 times) in E4. A floored bounded measure
  does not rescue a parametric test. With Mann-Whitney, every arm stays at or below nominal.
- CAP's 11,651 real Welch-t "associations" are mostly the inflation above; its 290 Mann-Whitney
  hits are not ranked against the others here (rule 2).

The CCLE/PRISM gap is now measured on both screens: capping breaks the t-test on each screen's
own curves (3.7 times on CCLE, 2.5 times on PRISM), and the rank test corrects it in both. PRISM's
own convention, dropping, is safe on false positives but misses 46% of the associations AAC finds,
and disproportionately the resistance ones.

# Correction (2026-11-19): the ML analyses were scored on the non-primary identification states

This was found during the pre-submission audit. `classified.parquet` (classify.py) carries the
linear-sigma states, 81.9% of GDSC2 curves unidentified. docs/03 section 3.3 designated the
Hill-sigma states primary (77.6%), and the released table, E4-E6, E10, E11, E13 and P5 use them.
But p3.py, p3b.py, models_strong.py, e7_metric_decomposition.py and e8_multitask_net.py read
classified.parquet, so P3, docs/12, E7 and E8 were scored against the linear-sigma identified set,
and Fig. 5d put those models beside general sensitivity scored on the primary set. The linear-sigma
identified set is almost exactly a subset of the primary one (43,518 shared; the primary adds
10,254 curves; 19 the other way).

Fix. `tools/primary_workspace.py` builds `data/work_primary/classified.parquet` with the primary
states and intervals (identical to the released table), and all five scripts were rerun unchanged
from there. The primary outputs replaced the originals in data/work/; the linear-sigma outputs are
kept as `*_linear.*`.

| quantity | linear sigma (old) | primary (now) |
|---|---|---|
| P3a censorship AUROC, mutations + tissue / + expression | 0.720 / 0.756 | 0.706 / 0.740 (still below the 0.80 bar, so P3a remains not met) |
| P3b ridge, all pairs vs identified (+ expression) | 0.539 vs 0.382 | 0.527 vs 0.429 |
| transcriptomics' gain, all pairs / identified | +0.122 / +0.038 (69% detection) | +0.110 / +0.058 (about half detection) |
| docs/12 held-out cells, ridge / GBM / MLP | 0.345 / 0.338 / 0.272 (133 drugs) | 0.349 / 0.341 / 0.294 (154 drugs), GBM vs ridge p = 0.55 |
| E7 target: between / flag / tail / potency | 71.3 / 10.7 / 15.6 / 2.4% | 71.3 / 11.8 / 13.7 / 3.2% |
| E7 GBM random pairs: pooled r; between / flag / tail / potency | 0.927; 82.9 / 8.7 / 7.8 / 0.5% | 0.927; 82.9 / 9.4 / 6.8 / 0.9% |
| E7 GBM held-out cells: potency share | -0.1% | 0.2% |
| E8 held-out cells (160 drugs): ridge / NET-STD / NET-MT potency head | 0.334 / 0.309 / 0.239 | 0.347 / 0.317 / 0.283 |
| E8 held-out drugs, NET-STD | 0.413 | 0.395 |

Every conclusion stands: P3a is still not met, ridge is still best, the network is still below
ridge, the potency share is still under 1%. One number weakens materially: "69% of
transcriptomics' gain is censorship prediction" becomes about half (the 69% was also fragile on
the old states: a paired per-drug summary gave 43%). docs/04's 69% is superseded.

# E18. Confidence intervals for the main rates  (`tools/e18_uncertainty.py`)

Percentile bootstrap resampling drugs (compounds), 2,000 draws, each statistic recomputed exactly as
the verifiers compute it. Output `e18_uncertainty.csv`.

| statistic | estimate | 95% CI |
|---|---|---|
| unidentified, all nine screens (stratified by screen) | 54.0% | 52.6% to 55.5% |
| GDSC2 (raw-well refit) | 77.6% | 74.6% to 80.8% |
| CCLE | 56.6% | 43.7% to 68.7% (24 drugs; E1b's 60% bar lies inside) |
| PRISM | 42.2% | 40.5% to 44.1% |
| CCLE capped, Welch t false positives | 18.4% | 13.6% to 23.8% |
| GDSC2 capped (CCLE rule), Welch t | 20.0% | 17.3% to 22.6% |
| PRISM capped, Welch t | 12.5% | 11.7% to 13.3% |
| PRISM dropped, Welch t / Mann-Whitney | 5.3% / 4.0% | 5.1% to 5.6% / 3.9% to 4.1% |
| DROP recovers AAC hits: sensitivity / resistance markers | 63.6% / 33.3% | 56.9% to 70.7% / 20.8% to 45.8% |
| IC50 above Cmax: unidentified / identified | 84.0% / 25.1% | 76.1% to 90.7% / 13.7% to 39.6% |
| published IC50 vs GS, unidentified (median rho) | 0.569 | 0.554 to 0.601 |
| observed Emax vs GS, unidentified | 0.220 | 0.202 to 0.252 |
| VIAB@REF minus GDSC IC50 as training target (median potency diff) | +0.011 | +0.004 to +0.017 |
| E7 GBM random pairs, potency share of explained variance (linear-sigma run) | 0.47% | 0.25% to 0.73% |

(The E7 row was computed before the correction above; on the primary states the point estimate is
0.9%.)

# E19. The 77.6% does not hinge on the 95% threshold  (`tools/e19_threshold.py`)

hillfit.py's grid rerun exactly with the Hill sigma (reproduces the released states at 3.84:
agreement 0.99999), classified at four likelihood-ratio thresholds:

| threshold (chi-square 1 df) | unidentified | lower bound only |
|---|---|---|
| 90% (2.71) | 76.7% | 0 |
| 95% (3.84), primary | 77.6% | 0 |
| 97.5% (5.02) | 78.4% | 0 |
| 99% (6.63) | 79.2% | 0 |

- The share moves by 2.5 points across the range, and no threshold produces a lower-bound-only
  curve, as the structural argument requires.
- The median interval width (0.191 log10) is the profile grid's step, identical at every
  threshold: 25.8% of identified intervals fall inside a single grid bin, 67.7% span at most one
  step and 88.8% at most two. "Median width 0.19 log10 (1.55-fold)" is therefore an upper bound
  set by the grid resolution, not a measured property of the curves. The manuscript says so.

# E17. Published architectures under the paper's evaluation  (`tools/e17_prep.py`, `e17_modal.py`, `e17_evaluate.py`)

Pre-registered in docs/13 (2026-11-19 12:10 ET, sha256 of docs/13 at that moment 2b316724...) before
any input was built or model trained. GraphDRP (GINConvNet), tCNNS and DeepCDR ported layer for
layer from the official repositories; published optimiser, learning rate, batch size, target
transform and stopping rule. E7's folds (checked: E7's ADD predictions reproduce to 1.8e-15).
195,279 pairs (937 lines, 241 drugs with structures). 45 runs on Modal L4/A10G GPUs (about
9.5 GPU-hours). Scored on the primary states.

Training failures. 4 of 15 tCNNS runs (random folds 1-2, held-out cells fold 1, held-out drugs
fold 1) collapsed at initialisation. Their best validation MSE was 0.18 to 0.20 at epoch 0 against
0.0006 to 0.007 for every other run, i.e. a constant output from a saturated sigmoid under the
original truncated-normal initialisation. They were restarted once with seed + 1000 on the desktop
GPU (same code, `e17_modal.py local`); all four trained normally (0.0007 to 0.0073). The collapsed
runs are kept in `data/work/e17_preds_collapsed/`. No other run was repeated.

| split | predictor | pooled r | between drug | flag | tail | potency share | detection AUROC | potency rho |
|---|---|---|---|---|---|---|---|---|
| random | drug mean | 0.846 | 100% | 0 | 0 | 0 | 0.47 | -0.04 |
| random | drug + line means | 0.904 | 87.6% | 7.0% | 4.9% | 0.6% | 0.81 | 0.31 |
| random | gradient boosting (E7) | 0.929 | 83.0% | 9.6% | 6.6% | 0.9% | 0.85 | 0.42 |
| random | GraphDRP | 0.937 | 80.5% | 11.2% | 7.4% | 1.0% | 0.88 | 0.49 |
| random | tCNNS | 0.926 | 82.4% | 10.0% | 6.7% | 0.8% | 0.85 | 0.43 |
| random | DeepCDR | 0.928 | 82.5% | 10.8% | 6.2% | 0.5% | 0.85 | 0.42 |
| random | training-only GS | - | - | - | - | - | 0.81 | 0.30 |
| held-out lines | gradient boosting | 0.889 | 90.6% | 6.7% | 2.6% | 0.1% | 0.75 | 0.27 |
| held-out lines | GraphDRP | 0.844 | 98.9% | 1.9% | -0.5% | -0.3% | 0.61 | 0.09 |
| held-out lines | tCNNS | 0.840 | 99.7% | 3.5% | -2.0% | -1.1% | 0.62 | 0.12 |
| held-out lines | DeepCDR | 0.867 | 94.7% | 6.7% | -0.3% | -1.1% | 0.70 | 0.21 |
| held-out drugs | gradient boosting | 0.374 | 14.7% | 45.3% | 34.8% | 5.3% | 0.83 | 0.39 |
| held-out drugs | GraphDRP | 0.299 | (unstable: wrong drug means) | | | | 0.79 | 0.32 |
| held-out drugs | tCNNS | 0.423 | 60.2% | 22.1% | 15.9% | 1.8% | 0.76 | 0.23 |
| held-out drugs | DeepCDR | 0.469 | 45.0% | 42.2% | 14.5% | -1.7% | 0.80 | 0.34 |
| held-out drugs | training-only GS | - | - | - | - | - | 0.80 | 0.30 |

Held-out cell lines, the E8 drug criterion (>= 250 curves, >= 60 identified; 136 drugs), paired
against per-drug ridge on the same folds: GraphDRP 0.111, tCNNS 0.133, DeepCDR 0.245 against ridge
0.345 (differences -0.250, -0.225, -0.099; all P < 1e-17). Feature-predicted GS 0.268. On the 132
drugs every model was scored on (Fig. 5d): GraphDRP 0.112, tCNNS 0.131, DeepCDR 0.253, ridge 0.354.

Held-out drugs: best = DeepCDR, 0.337 against the training-only GS score 0.299 (median
paired difference 0.000, Wilcoxon P = 0.41, 175 drugs). Under the linear states the best is GraphDRP
(0.337 vs 0.287, P = 0.24).

Outcomes. E17a: met for all three (pooled r 0.926 to 0.937, potency share 0.5% to 1.0%). E17b: met
(every published model below ridge by 0.10 to 0.25). E17c: met (difference 0.000).

- What the published models add. Under random pairs GraphDRP, tCNNS and DeepCDR rank potency at
  0.494, 0.428 and 0.422, against 0.301 for the training-only general-sensitivity score
  (P = 2e-20, 6e-14, 1e-13). When the test line has been seen with other drugs, the models learn
  something about it beyond general sensitivity. On new lines or new drugs that advantage is gone,
  which is what a random split hides.
- On new cell lines GraphDRP's pooled r (0.844) equals the drug mean's (0.846 on these rows): its
  cell branch, fed 735 binary genomic features, contributes nothing measurable. DeepCDR, which also
  sees expression, keeps some (0.25 potency) but stays below ridge on 205 features.
- Under the linear-sigma states (`e17_evaluate.py linear`) the outcomes are the same.

# E20. The 77.6% does not depend on the free lower plateau  (`tools/e20_fixed_plateau.py`, `e20b_posthoc.py`)

Pre-registered in docs/13 (2026-11-20, commit 585ae66, sha256 of docs/13 e453d5cf...). Every GDSC2
curve refit in one pass with the free plateau (reproduces the released states: agreement 0.99999
of 240,324) and with E_inf fixed at 0, GDSC's own full-kill assumption (IC50 = EC50; profile
evaluated directly at the 80 IC50 bin centres, since the 70-value EC50 grid leaves some bins empty).

| | share of released curves |
|---|---|
| identified, free plateau (primary) | 22.4% |
| full kill: 95% interval inside the tested range | 21.7% |
| full kill: interval straddles the top dose | 8.9% |
| full kill: interval entirely above the top dose | 69.4% |
| full kill: no upper limit anywhere on the grid (to 4 decades past the screen's top dose) | 36.1% |

Among the 186,552 curves unidentified under the primary model:
- 98.5% cannot exclude an IC50 above their own top dose even under full kill (1.5% become
  bounded in range). Granting GDSC's assumption turns them into lower bounds, not values.
- Only 14.2% reject full kill (D > 3.84; 19.9% at the boundary-corrected 2.71): most are
  unidentified because the dose range ended, not because a plateau was measured.
- Of the identified curves, 92.1% are also bounded in range under full kill, and 38.6% reject full
  kill (they plateau between 0 and 0.5).

Cross-tab (primary state x full-kill group): POINT 49,510 in range / 3,826 straddling / 436 above;
UNINFORMATIVE 2,740 / 17,588 / 166,224.

Predictions. E20a, in range 21.7% vs 22.4%, within 5 points: met. E20b, 98.5% >= 90%: met. E20c,
median shift of the upper end when the slope floor goes from 0.3 to 1.0: 0.0 log10, not met
(bar > 1). E20d, 14.2% < 50%: met.

Why E20c failed (post hoc, `e20b_posthoc.py`, not pre-registered). Of the 183,812 censored
unidentified curves, 46.3% have no upper limit on the grid under either slope floor, so their upper
end cannot move. For the 49.2% bounded under both floors the mechanism E20c described does hold:
the upper end sits a median 1.81 log10 above the top dose with h >= 0.3 and 0.58 with h >= 1.0, a
median shift of 1.34 log10 (55.8% shift by more than one decade). Either the data give no upper
limit at all, or the one they give is set by the assumed slope.

# E21. On real replicate plates the intervals are about 1.5 times too narrow  (`tools/e21_replicate_calibration.py`, `e21b_sigma_inflation.py`)

Pre-registered in docs/13 (same commit). 53,262 released pairs screened on two or more plates
with >= 5 wells each; the first two plates fitted separately with the primary procedure; both
plates of every pair also simulated from the pair's primary fit with the primary noise model.

| | real plates | simulated from the model |
|---|---|---|
| identification state agrees between plates | 90.4% (kappa 0.715) | 94.1% (kappa 0.821) |
| identified share, plate A / plate B | 21.3% / 21.9% | 21.2% / 20.8% |
| pairs identified on both (fine grid) | 8,740 | 9,354 |
| robust SD of z (both identified) | 1.370 | 0.924 |
| SD of z | 2.397 | 1.018 |
| abs(z) < 1.96 | 75.5% | 95.2% |
| padded intervals overlap | 87.0% | 99.5% |
| median abs difference between plates, log10 | 0.143 | 0.096 |

Predictions. E21a, state agreement gap -3.7 points, within 5: met. E21b, ratio of robust z SDs
1.48, bar <= 1.3: not met. Identification calls are about as reproducible as the noise model
implies, but identified IC50s differ between plates by more than their intervals allow. The noise
model is per well and has no plate effect, so for plate-to-plate variation the intervals are about
1.5 times too narrow (heavier tails still: SD of z 2.4).

Direction (pre-registered to be reported). Scaling the noise model by 1.48 and reclassifying
(hillfit.py with `sigma_hill_x.npy`): unidentified share 80.0% (from 77.6%); 89.3% of identified
curves stay identified and no unidentified curve becomes identified; identified intervals then
have median width 0.38 log10 and 96.7% are narrower than tenfold (98.5% at the primary sigma). The
reported unidentified share is conservative with respect to this miscalibration.

A correction found during this analysis. The manuscript's "98.4% are narrower than ten-fold" was
computed on all 54,387 POINT curves in hillfit_hs (615 of them from the 1,866 curves left out of
the released table). On the released 53,772 it is 98.5%. Fixed in the manuscript; now checked by
verify_manuscript.py.

# E22. The decomposition holds on GDSC1 and CTRPv2  (`tools/e22_decomposition_screens.py`)

Pre-registered in docs/13 (same commit). E7's predictors, features and settings unchanged.
GDSC1 rebuilt from its raw wells with the GDSC2 pipeline (data/work_gdsc1/; 335,085 curves; GDSC1's
own Hill sigma; unidentified 66.0%, against 66.4% for GDSC1 in the nine-screen PharmacoDB analysis;
median chi-square per df 0.72 with that sigma, so the GDSC1 test is somewhat permissive), target
GDSC1's published LN_IC50. CTRPv2: nine-screen states, PharmacoDB AAC; 887 lines, 831 mapped
uniquely to Cell Model Passports (2 ambiguous dropped).

| screen | pairs | drugs | lines | identified | target variance: between drugs / flag / identified / unidentified |
|---|---|---|---|---|---|
| GDSC1 (log IC50) | 323,409 | 402 | 937 | 34.1% | 72.5% / 12.9% / 5.6% / 9.0% |
| CTRPv2 (AAC) | 232,081 | 544 | 565 | 47.2% | 62.0% / 12.5% / 19.8% / 5.7% |

| screen | split | predictor | pooled r | between drug | flag | potency | tail | detection AUROC | potency rho |
|---|---|---|---|---|---|---|---|---|---|
| GDSC1 | random | drug mean | 0.851 | 100% | 0 | 0 | 0 | 0.47 | -0.04 |
| GDSC1 | random | drug + line | 0.885 | 92.5% | 5.6% | 0.7% | 1.2% | 0.74 | 0.26 |
| GDSC1 | random | GBM | 0.907 | 88.1% | 8.4% | 1.3% | 2.3% | 0.79 | 0.35 |
| GDSC1 | held-out cells | GBM | 0.875 | 94.7% | 4.3% | 0.5% | 0.5% | 0.66 | 0.21 |
| CTRPv2 | random | drug mean | 0.787 | 100% | 0 | 0 | 0 | 0.48 | -0.05 |
| CTRPv2 | random | drug + line | 0.835 | 89.0% | 6.7% | 6.2% | -1.9% | 0.78 | 0.47 |
| CTRPv2 | random | GBM | 0.879 | 80.3% | 10.5% | 8.9% | 0.3% | 0.78 | 0.50 |
| CTRPv2 | held-out cells | GBM | 0.830 | 90.0% | 6.4% | 4.8% | -1.2% | 0.66 | 0.31 |

Predictions. E22a, GDSC1 drug-only r 0.851 >= 0.75 and GBM potency 1.3% < 10%: met. E22b, CTRPv2
between-drug 80.3% >= 50% and potency 8.9% < 10%: met (close to the bar). E22c, held-out cells GBM
potency rho 0.214 (GDSC1) and 0.315 (CTRPv2) < 0.45: met.

Reading: the pooled number is drug identity on all three screens. With a bounded target (CTRPv2
AAC) the identified curves carry six times GDSC2's within-drug share of the target's variance
(19.8% against 3.2%) and models learn some of it (8.9% of GBM's explained variance), which fits
E10 (bounded targets train as well as the IC50).

# E23. A censored within-drug concordance index  (`tools/e23_censored_concordance.py`, package `ic50id`)

Pre-registered in docs/13 (definition fixed before computing; not blind, since the predictions had
been scored by AUROC and rho). Median over drugs with >= 10 identified and >= 10 unidentified
curves.

| source | split | predictor | C | C identified-identified | C identified-unidentified | share of pairs id-unid |
|---|---|---|---|---|---|---|
| GDSC2 | random | drug + line | 0.794 | 0.647 | 0.809 | 0.915 |
| GDSC2 | random | GBM | 0.830 | 0.688 | 0.853 | 0.915 |
| GDSC2 | random | GraphDRP / tCNNS / DeepCDR | 0.859 / 0.840 / 0.834 | 0.734 / 0.698 / 0.693 | | 0.915 |
| GDSC2 | random | GS (training only) | 0.789 | 0.640 | 0.809 | 0.915 |
| GDSC2 | held-out cells | drug mean = drug + line | 0.471 | | | |
| GDSC2 | held-out cells | GBM | 0.737 | 0.628 | 0.747 | 0.915 |
| GDSC2 | held-out cells | ridge (135 drugs) | 0.745 | 0.660 | 0.759 | 0.875 |
| GDSC2 | held-out cells | GraphDRP / tCNNS / DeepCDR | 0.602 / 0.605 / 0.690 | | | |
| GDSC2 | held-out drugs | GBM / DeepCDR / GS | 0.817 / 0.784 / 0.785 | | | |
| GDSC1 | random / held-out cells | GBM | 0.758 / 0.653 | | | 0.864 |
| CTRPv2 | random / held-out cells | GBM | 0.773 / 0.670 | | | 0.738 |
| GDSC2 plate replicates | | plate A mean viability predicting plate B | 0.844 (141 drugs) | 0.786 | 0.857 | 0.846 |

Checks. E23a: a predictor constant within a drug scores exactly 0.5 in all 183 drugs (holds by
construction). E7's out-of-fold drug mean is not constant (its training mean varies by fold, and a
held-out resistant line lowers its own drug's training mean), so it scores a median 0.474 (0.29 to
0.57). E23b, on the 135 drugs with ridge: GraphDRP 0.602, tCNNS 0.604, DeepCDR 0.689 against ridge
0.745 (Wilcoxon P <= 1.7e-23): met. E23c, Kendall tau-b between random-pair pooled r and
held-out-cell C over six predictors: 0.552, not met (bar < 0.5). The drug-only baselines are last
under both; among the four models the order changes (GraphDRP first by pooled r, last by C).

The plate-replicate row is a reference, not a ceiling: plate-level states are noisier than the
pair-level states models are scored on, and random-pair models already exceed it (they know the
line's behaviour on other drugs).

Prior art (literature check, 2026-11-20). Per-drug concordance indices: NCI-DREAM's wpc-index
(Costello et al. 2014, per drug, weighted over 28 drugs; never-reached GI50s capped at the top
dose); Kurilov et al. 2020 (per-drug models, survcomp C; IC50 truncated at the 85th percentile);
DeepDTA (Ozturk et al. 2018; Gonen-Heller C skipping tied pairs, which on Davis's thresholded Kd
acts like censoring but is pooled and not framed as such); Safikhani et al. 2016 (Somers' Dxy
between screens, rerun on lines sensitive in one study). None scores models within drug with
censoring states taken from the curves. The score is claimed as a combination of existing
elements, not as an invention.

Package. `ic50id/` (NumPy only): `identify()` reproduces the released GDSC2 states on 99.999%
of 240,324 curves (tests/test_reproduce.py and verify_manuscript.py); `censored_concordance()` is
the E23 score.

# Close-out audit, 2026-11-28: three outcome-table entries re-scored against docs/13's wording

I read Supplementary Table 1 line by line against the predictions as registered in docs/13. Three
entries had been scored on part of what was registered. They are corrected in the manuscript, and
`verify_manuscript.py` now checks the new numbers (322/322).

- E1a was registered as "in every screen with a majority of targeted agents (CCLE, CTRPv2,
  gCSI, PRISM, GDSC1), more than half". PRISM is 42.2%, so the universal claim failed. Was "Held
  except PRISM"; now "Failed for PRISM (42%); held in the other four".
- E5 was registered with a second clause: the canonical pairs (BRAF with BRAF/MEK inhibitors,
  EGFR with EGFR inhibitors, ERBB2 with lapatinib) are among the q < 0.05 hits. The E5 outcome
  above softened that to "directions correct". Recomputed from `e5_genotype_censoring.csv`: all 22
  pairs point the expected way, but only 3 reach q < 0.05 (TP53/Nutlin-3a, PIK3CA/alpelisib,
  BRAF/dabrafenib); no EGFR pair and not ERBB2/lapatinib (OR 1.08, q 0.99). Was "Held"; now
  "Partly held".
- E10 was registered with a transport clause (bounded-target predictions transport across
  screens at least as well as LN_IC50 predictions). `e10_targets.py` never ran that half. Was
  "Held"; now "First half held (49% to 56%); transport of predictions not tested". (E3, which
  failed, is about the measures transporting, not model predictions.)

Also added in the same pass: a sentence explaining why GDSC2 is 73.9% in Table 1 and 77.6% in the
raw-well rebuild (PharmacoDB's 210,361 curves, its own normalization, model-free 69.3% vs 72.3%);
a caption note that the out-of-fold drug mean scores just below 0.5 in Supplementary Fig. 1d (see
E23 checks above); and the citation to Gutierrez et al. 2024 (predicting viability at every dose).
