---
title: "P5 and the biomarker analysis. The thesis is corrected: the error is semantic, not ordinal. Three of my claims withdrawn."
status: result, 2026-09-16. P5 was pre-registered in docs/01 section 4. Code: tools/{biomarker,biomarker2,measure_disagree,p5}.py
date: 2026-09-16
---

# 0. Revised thesis

The project opened with the claim that "71.8% of the benchmark is censored, so the field is training
on garbage." That claim is too strong and I withdraw it. The claim that remains is more specific and
better supported.

The extrapolated IC50 is ordinally informative but semantically invalid. It ranks (drug, cell-line)
pairs about as well as bounded, well-defined measures (Spearman 0.87 to 0.89, zero sign flips), so
it is usable as a ranking. It is not a concentration, and for the 77.6% of curves that establish no
IC50 it is typically 11 times above anything a patient achieves. Every analysis that treats it as a
concentration is reading an artefact.

Three separate attempts to show something stronger failed, and each is recorded below.

# 1. Biomarker test under four response measures

GDSC is used mainly for pharmacogenomic discovery, so this test asks whether the correction changes
what such an analysis finds. The tests cover 161 drugs and 219 driver genes (33,727 tests) and were
computed under four response measures. The reference set is a list of canonical associations. It
includes TP53 and Nutlin-3a, where the true direction is inverted (wild-type TP53 is the sensitive
genotype), so a method that recovers this case is not only matching gene names.

| Measure | Mean signed -log10(p) on canonical set | Canonical hits at p < 0.01, correct direction | Significant at q < 0.05 |
|---|---|---|---|
| LN_IC50 (extrapolated) | 13.89 | 12 / 13 | 838 |
| AUC (bounded, in-range) | 11.92 | 12 / 13 | 1,309 |
| Emax observed (model-free) | 12.52 | 10 / 13 | 917 |
| Binary responder (my collapse) | 4.17 | 7 / 13 | 5,464 |

Withdrawn claim 1: "Censoring-aware correction improves biomarker discovery." It does not. My
binary collapse is the worst of the four measures by a wide margin. It loses the PIK3CA and
Pictilisib association entirely (p goes from 2.6 x 10^-6 to 0.56). PI3K inhibitors are cytostatic:
they bend the curve without reaching 50% kill, so collapsing to responder or non-responder discards
the partial-response signal that these drugs produce. All four canonical PIK3CA associations weaken
under the collapse.

# 2. Agreement between response measures

The overlap between the top 500 associations under LN_IC50 and under AUC was only 176/500 (35%),
which suggested that the choice of measure determines the conclusions. I then compared effect sizes
instead of threshold crossings.

| Spearman of signed effect size (n = 33,727) | LN_IC50 | AUC | Emax |
|---|---|---|---|
| LN_IC50 | 1.000 | 0.867 | 0.890 |
| AUC | 0.867 | 1.000 | 0.866 |

Sign flips were 0 of 973 (LN_IC50 against AUC) and 0 of 1,292 (LN_IC50 against Emax). Only the
binary measure diverges (rho 0.34 to 0.37, 2.4% sign flips).

Withdrawn claim 2: "The choice of response measure determines which associations you find." This is
false. The low top-500 overlap was an artefact of power and thresholds. The continuous measures rank
the same effects and differ only in sensitivity. The differences in threshold crossing concentrate
in drugs with few identified curves (identified fraction 0.10 and 0.07 for the discordant hits
against 0.21 overall, Mann-Whitney p = 0.025). Had I stopped at the overlap table, I would have
reported a wrong conclusion.

Withdrawn claim 3 is in `docs/06` section 2. I attributed the cure model's failure to
unidentifiability, when the causes were non-convergence and over-parameterisation.

# 3. P5: comparison with clinical exposure

The test uses approved oncology drugs with published clinical PK (40 drugs, 40,076 curves). I
compared the GDSC IC50 with the total plasma Cmax at standard dosing. Using total instead of free
concentration is the conservative choice, because free concentrations are lower. The prediction is
met.

| Curves | IC50 above clinical Cmax |
|---|---|
| curves where an IC50 was identified | 24.2% |
| curves where it was not | 85.1% |
| all | 75.4% |

The difference holds under a 3-fold sweep of the Cmax values (Cmax times 3: 11.2% against 73.0%;
Cmax divided by 3: 36.7% against 91.4%).

For 18 of the 40 approved drugs, fewer than 5% of cell lines yield an IC50. Their median reported
IC50 is 38.1 uM against a median clinical Cmax of 2.0 uM, that is, 11 times above an achievable
concentration. These drugs work in patients: Gefitinib (0.7% identified), Ribociclib (0.3%),
Temozolomide (1.2%), Osimertinib (3.1%), Erlotinib (2.5%), Olaparib (3.4%), Crizotinib (3.4%),
Dabrafenib (3.9%) and Cyclophosphamide (0%).

## 3.1 Six drugs screened below Cmax with almost no identified curves

Screening below Cmax is a defect only if the screen also fails to show a response. A very potent
drug is fully characterised far below Cmax (Bortezomib is 83% identified at 0.20 times Cmax,
Epirubicin 68% at 0.14 times). Both conditions hold for the following drugs.

| Drug | Max tested | Max tested as a multiple of Cmax | Identified | GDSC's reported median IC50 |
|---|---|---|---|---|
| Cyclophosphamide | 10 uM | 0.07 | 0.0% | 190.5 uM |
| Vismodegib | 10 uM | 0.40 | 0.2% | 142.3 uM |
| Temozolomide | 30 uM | 0.50 | 1.2% | 596.0 uM |
| Rapamycin | 0.02 uM | 0.40 | 1.4% | 0.1 uM |
| Erlotinib | 2 uM | 0.50 | 2.5% | 17.6 uM |
| Olaparib | 10 uM | 0.67 | 3.4% | 77.5 uM |

For these six drugs the experiment cannot show whether the drug works at clinically achievable
exposure, and the benchmark reports a precise number for each of them regardless.

## 3.2 Caveat

Plasma Cmax is a crude reference. A 72-hour continuous in-vitro exposure differs from intermittent
clinical dosing, tumour concentrations differ from plasma concentrations, and the parent-drug
comparison does not capture active metabolites (irinotecan to SN-38, cyclophosphamide, tamoxifen to
endoxifen). The comparison bounds what the screen could have observed. It is not a claim about
clinical efficacy.

# 4. Recommendations

1. Do not read the GDSC IC50 as a concentration for any curve that does not establish one (77.6% of
   the benchmark). For those curves it should not be compared with clinical exposure, used to
   compute a therapeutic index, or used to call a line "resistant".
2. Keep using it, or AUC, as a ranking. It agrees with bounded measures at rho = 0.87 to 0.89 with
   zero sign flips. Prefer AUC or observed Emax, which carry the same ordering with valid semantics.
   > Corrected by `docs/07` section 3, which should be read before acting on this recommendation.
   > "Prefer AUC" holds only within a single screen with a fixed concentration design. AUC is
   > integrated over each screen's own window, so it does not transport. It replicates at 0.737 when
   > two screens share a window and at 0.595 when they do not, and only 36.2% of shared pairs share
   > one. Across screens, an established IC50 transports and AUC does not. `docs/11` proposes a
   > better alternative, viability at a fixed reference concentration (VIAB@C), which is
   > window-independent by construction.
3. Do not collapse the response to a binary responder label. The collapse destroys the signal of
   cytostatic drugs (all four PIK3CA associations weaken, and Pictilisib is lost).
4. Report model performance separately by identification status. The aggregate metric is inflated
   by up to +0.157 Spearman (`docs/04` section 7), and the inflation grows as features improve.

# 5. Status

P1 met, P2 met, P3 mixed, P5 met. P4 is running as a fair four-arm comparison (`docs/06`). I have
withdrawn three of my claims on the evidence above. The remaining thesis is narrower, better
supported and more useful than the one the project started with.

---

# 6. External check of the Cmax table against FDA labels

Section 3.2 identified the hand-entered Cmax table as the weakest part of the project. I made two
attempts to replace it with values extracted programmatically from FDA labels through openFDA
(`tools/cmax_fda.py`). The first supports the hand table. The second looked like an improvement and
turned out to be contaminated.

## 6.1 Narrow extraction

The narrow extraction searches only the structured name fields (`openfda.generic_name`,
`openfda.brand_name`), takes Cmax with its units from the Clinical Pharmacology section by regular
expression, and converts to micromolar with the ChEMBL molecular weight.

| Quantity | Value |
|---|---|
| drugs with at least 1 Cmax match | 13 / 73 |
| overlapping with the hand table | 10 |
| median ratio FDA / hand | 0.78 |
| within 3-fold | 90% |
| within 10-fold | 100% |

The hand-entered values are independently supported. The extraction has low coverage and high
precision.

## 6.2 Broad extraction (discarded)

Adding looser fallbacks (`openfda.substance_name`, then an unrestricted full-text search for
`"{name}"`) raised coverage to 29/73 and the overlap to 20 drugs. Agreement got worse: 70% within
3-fold (from 90%) and Spearman 0.483, with some very large disagreements (Lenalidomide 573-fold,
Talazoparib 66-fold, Rapamycin 57-fold).

Reading the matched text showed the cause.

| Queried drug | Text matched by the regex |
|---|---|
| Lenalidomide | a pomalidomide label: "pomalidomide steady-state ... Cmax of 53.1 ng/mL" |
| Sirolimus | a fluconazole drug-interaction paragraph: "Cmax was 1.54 mcg/mL" |
| Talazoparib | "Cmax values of 0.5 mcg/mL, 1.1 mcg/mL"; talazoparib's true Cmax is about 16 nM |

An unrestricted full-text search returns labels of other drugs that mention the name in their
interaction sections, and the regex then extracts the other drug's pharmacokinetics.

I discarded the broad extraction. It doubled coverage and looked like a strict improvement, but it
was contaminated. Only the narrow, field-restricted extraction in section 6.1 is used, and only as
external validation.

## 6.3 Remaining limitation of the Cmax table

The hand table stays in use, now with independent support on 10 drugs (90% within 3-fold). Its
limitation is unchanged: 40 drugs, approximate literature totals and no per-drug citation. Every
conclusion in `docs/05` and `docs/11` that depends on Cmax holds under a 3-fold sweep in both
directions, which exceeds the disagreement observed here.

A properly sourced Cmax table would need manual curation against the primary PK literature, drug by
drug. That is substantial work and it has not been done. It is the clearest remaining weakness in
the project.
