---
title: "P5 + the biomarker analysis — the thesis is corrected: the error is SEMANTIC, not ordinal. Three of my own claims withdrawn."
status: RESULT, 2026-09-16. P5 pre-registered in docs/01 §4. Code: tools/{biomarker,biomarker2,measure_disagree,p5}.py
date: 2026-09-16
---

# 0. Where the thesis ended up, after it was tested against itself

The project opened with *"71.8% of the benchmark is censored, so the field is training on
garbage."* That is **too strong and is withdrawn.** What survives is sharper and better supported:

> **The extrapolated IC50 is ordinally informative but semantically invalid.** It ranks
> (drug, cell-line) pairs about as well as bounded, well-defined measures — Spearman 0.87–0.89,
> **zero sign flips** — so it is usable as a *ranking*. It is **not a concentration**, and for the
> 77.6% of curves that establish no IC50 it is typically **11× above anything a patient achieves**.
> Every analysis that treats it as a concentration is reading an artefact.

Three separate attempts to show something stronger failed, and each is recorded below.

# 1. The biomarker test — does the correction change what the field discovers?

GDSC's real use is pharmacogenomic discovery. 161 drugs × 219 driver genes = **33,727 tests**,
computed under four response measures. Ground truth: canonical associations, including
**TP53/Nutlin-3a where the true direction is INVERTED** (wild-type TP53 is the sensitive genotype)
— a method that recovers the inverted case is not merely matching gene names.

| measure | mean signed −log₁₀p on canonical set | canonical hits p<0.01, correct direction | significant q<0.05 |
|---|---|---|---|
| **LN_IC50** (extrapolated) | **13.89** | **12 / 13** | 838 |
| AUC (bounded, in-range) | 11.92 | 12 / 13 | 1,309 |
| Emax observed (model-free) | 12.52 | 10 / 13 | 917 |
| BINARY responder (my collapse) | **4.17** | 7 / 13 | 5,464 |

**WITHDRAWN CLAIM 1.** *"Censoring-aware correction improves biomarker discovery."* It does not.
My binary collapse is by far the worst arm. It loses PIK3CA/Pictilisib entirely
(p = 2.6 × 10⁻⁶ → 0.56) because **PI3K inhibitors are cytostatic** — they bend the curve without
reaching 50% kill — so collapsing to responder/non-responder discards exactly the partial-response
signal those drugs produce. **All four canonical PIK3CA associations weaken under the collapse.**

# 2. The disagreement I thought I had found, and did not

Top-500 association overlap between LN_IC50 and AUC was only **176/500 (35%)**, which looked like
"the measure you pick determines your conclusions." Testing effect sizes rather than
threshold-crossings:

| Spearman of signed effect size (n = 33,727) | LN_IC50 | AUC | Emax |
|---|---|---|---|
| LN_IC50 | 1.000 | **0.867** | **0.890** |
| AUC | 0.867 | 1.000 | 0.866 |

**Sign flips: 0 of 973 (LN_IC50 vs AUC), 0 of 1,292 (vs Emax).** Only the binary arm genuinely
diverges (ρ 0.34–0.37, 2.4% flips).

**WITHDRAWN CLAIM 2.** *"The choice of response measure determines which associations you find."*
**False.** The low top-500 overlap was a power/threshold artefact. The continuous measures rank the
same effects; they differ only in sensitivity, and the threshold-crossing differences concentrate
in drugs with few identified curves (identified-fraction 0.10 and 0.07 for the discordant hits vs
0.21 overall, Mann-Whitney p = 0.025). Had I stopped at the overlap table I would have published a
wrong headline.

**WITHDRAWN CLAIM 3** is in `docs/06` §2 — the cure model's failure was blamed on
unidentifiability when it was non-convergence plus over-parameterisation.

# 3. P5 — the semantic test, and it passes

Approved oncology drugs with published clinical PK (40 drugs, 40,076 curves). GDSC IC50 compared
to **total** plasma Cmax at standard dosing — total rather than free is the **conservative**
choice, since free concentrations are lower.

| | IC50 above clinical Cmax |
|---|---|
| curves where an IC50 **was** identified | **24.2%** |
| curves where it was **not** | **85.1%** |
| all | 75.4% |

Robust to a 3-fold sweep on the Cmax values (Cmax×3: 11.2% vs 73.0%; Cmax÷3: 36.7% vs 91.4%).

**18 of 40 approved drugs have fewer than 5% of their cell lines yielding an IC50** — median
reported IC50 **38.1 µM** against a median clinical Cmax of **2.0 µM**, i.e. **11× unachievable**.
These are drugs that work in patients: Gefitinib (0.7% identified), Ribociclib (0.3%),
Temozolomide (1.2%), Osimertinib (3.1%), Erlotinib (2.5%), Olaparib (3.4%), Crizotinib (3.4%),
Dabrafenib (3.9%), **Cyclophosphamide (0%)**.

## 3.1 Six drugs the screen cannot speak about at all

Being screened below Cmax is only a defect if the screen *also* fails to show a response — a very
potent drug is fully characterised far below Cmax (Bortezomib 83% identified at 0.20× Cmax;
Epirubicin 68% at 0.14×). The drugs where **both** conditions hold:

| drug | max tested | vs Cmax | % identified | GDSC's reported median IC50 |
|---|---|---|---|---|
| Cyclophosphamide | 10 µM | **0.07×** | 0.0% | 190.5 µM |
| Vismodegib | 10 µM | 0.40× | 0.2% | 142.3 µM |
| Temozolomide | 30 µM | 0.50× | 1.2% | 596.0 µM |
| Rapamycin | 0.02 µM | 0.40× | 1.4% | 0.1 µM |
| Erlotinib | 2 µM | 0.50× | 2.5% | 17.6 µM |
| Olaparib | 10 µM | 0.67× | 3.4% | 77.5 µM |

For these six the experiment **cannot** answer whether the drug works at clinically achievable
exposure — and the benchmark supplies a precise number regardless.

## 3.2 Caveat, stated plainly

Plasma Cmax is a crude reference. A 72-hour continuous in-vitro exposure is not intermittent
clinical dosing; tumour concentrations differ from plasma; and active metabolites
(irinotecan→SN-38, cyclophosphamide, tamoxifen→endoxifen) are not captured by the parent-drug
comparison. **This bounds what the screen could have observed. It is not a claim about clinical
efficacy.**

# 4. What the project now recommends

1. **Do not read GDSC IC50 as a concentration** for any curve that does not establish one — 77.6%
   of the benchmark. Never compare it to clinical exposure, never compute a therapeutic index from
   it, never call a line "resistant" on its basis.
2. **Do keep using it, or AUC, as a ranking.** ρ = 0.87–0.89 with bounded measures and zero sign
   flips. Prefer AUC or observed Emax, which carry the same ordering with valid semantics.
   > **CORRECTED by `docs/07` §3 — read this before acting on it.** "Prefer AUC" holds **only
   > within a single screen with a fixed concentration design.** AUC is integrated over each
   > screen's own window, so it does **not** transport: it replicates at 0.737 when two screens
   > share a window and 0.595 when they do not, and only 36.2% of shared pairs share one. Across
   > screens, an established IC50 transports and AUC does not. `docs/11` proposes the better
   > alternative: **viability at a fixed reference concentration (VIAB@C)**, which is
   > window-independent by construction.
3. **Do not collapse to binary responsiveness.** It destroys cytostatic-drug signal (all four
   PIK3CA associations weaken; Pictilisib is lost outright).
4. **Do report model performance split by identification status.** The aggregate metric is inflated
   by up to +0.157 Spearman (`docs/04` §7), and the inflation *grows* as features improve.

# 5. Status

P1 **PASS** · P2 **PASS** · P3 **MIXED** · P5 **PASS** · P4 running in its fair four-arm form
(`docs/06`). Three claims of mine withdrawn on my own evidence; the surviving thesis is narrower,
better supported, and more useful than the one the project started with.

---

# 6. The Cmax table, externally validated — and an automated "improvement" that was contamination

§3.2 flagged the hand-entered Cmax table as the project's weakest link. Two attempts to replace it
with values extracted programmatically from FDA labels via openFDA (`tools/cmax_fda.py`).

## 6.1 Narrow extraction — validates the hand table

Searching only the structured name fields (`openfda.generic_name`, `openfda.brand_name`), regexing
Cmax with units out of the Clinical Pharmacology section, and converting to micromolar with the
ChEMBL molecular weight:

| | |
|---|---|
| drugs with ≥1 Cmax match | 13 / 73 |
| overlapping with the hand table | 10 |
| median ratio FDA / hand | **0.78×** |
| **within 3×** | **90%** |
| within 10× | **100%** |

**The hand-entered values are independently supported.** Low coverage, high precision.

## 6.2 Broad extraction — doubled coverage, and was wrong

Adding looser fallbacks (`openfda.substance_name`, then an unrestricted full-text `"{name}"`)
raised coverage to 29/73 and the overlap to 20 drugs. Agreement **got worse**: 70% within 3× (from
90%), Spearman 0.483, with absurd disagreements — Lenalidomide 573×, Talazoparib 66×, Rapamycin 57×.

**Reading the matched text showed why, and it is not a subtle failure:**

| queried drug | what the regex actually matched |
|---|---|
| **LENALIDOMIDE** | a **pomalidomide** label — *"pomalidomide steady-state … Cmax of 53.1 ng/mL"* |
| **SIROLIMUS** | a **fluconazole** drug-interaction paragraph — *"Cmax was 1.54 mcg/mL"* |
| **TALAZOPARIB** | *"Cmax values of 0.5 mcg/mL, 1.1 mcg/mL"* — talazoparib's true Cmax is ~16 nM |

An unrestricted full-text search returns labels of **other drugs that merely mention the name** in
their interaction sections, and the regex then extracts that other drug's pharmacokinetics.

> **The broad extraction is discarded.** It looked like a strict improvement — coverage doubled —
> and was contaminated. Only the narrow, field-restricted extraction in §6.1 is used, purely as
> external validation.

## 6.3 Where that leaves the weakest link

The hand table **stands**, now with independent support on 10 drugs at 90%-within-3× precision, and
its limitation is unchanged and still stated: 40 drugs, approximate literature totals, no per-drug
citation. Every Cmax-dependent conclusion in `docs/05` and `docs/11` is robust to a 3× sweep in both
directions, which exceeds the disagreement observed here.

**A properly-sourced Cmax table would need manual curation against primary PK literature, drug by
drug. That is real work and it is not done.** It is the clearest remaining soft spot in the project.
