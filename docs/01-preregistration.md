---
title: "PRE-REGISTRATION. 71.8% of the GDSC drug-response benchmark is right-censored, and the field trains on it as if observed."
status: PRE-REGISTERED 2026-09-15. Predictions fixed BEFORE any model is trained.
date: 2026-09-15
---

# 0. The one-line claim

> Cancer drug-response ML is trained on a target variable that, for **71.8% of the benchmark, was
> never measured** — it is read off the extrapolated tail of a curve fitted beyond the highest
> concentration ever tested. The artifact this project will build is a **censoring-aware,
> clinically-anchored drug-response model** and the corrected benchmark that goes with it.

# 1. The measurement that opened it (already run, 2026-09-15)

`GDSC2_fitted_dose_response_27Oct23.xlsx` — 242,036 curves, 286 drugs, 969 cell lines. GDSC ships
`MIN_CONC` / `MAX_CONC`, the concentrations actually screened, alongside `LN_IC50`.

| | |
|---|---|
| curves with **IC50 above the max tested concentration** | **173,805 / 242,036 = 71.8%** |
| IC50 > 10x MAX_CONC | 34.3% (82,962) |
| IC50 > 100x MAX_CONC | 1.6% (3,839) |

**Independent corroboration — AUC, a quantity computed from the observed wells:**

| subset | n | mean AUC | frac AUC > 0.9 |
|---|---|---|---|
| IC50 ≤ MAX_CONC | 68,231 | 0.704 | **1.7%** |
| IC50 > MAX_CONC | 173,805 | **0.953** | **89.6%** |

An AUC of 0.95 means the drug **barely killed anything across the entire tested range**. The IC50 in
those rows is a number produced by the fit, not by the experiment. Two quantities that share no
computation agree.

**Face-validity check.** Whole drugs are 100% censored, and they are the right ones:
**Cyclophosphamide (957/957, median 19x above max)** — a prodrug requiring hepatic activation, which
*should not* kill cells in a dish; **Veliparib (949/949)**, SGC0946, PFI3, Picolinici-acid. The
best-behaved drugs are broad cytotoxics: Staurosporine (0.7% censored), MG-132 (0.7%),
Sepantronium (0.3%).

**A second, separate problem found in the same file.** Per-drug median `MAX_CONC` ranges from
**0.01 µM to 2000 µM** — a 200,000-fold spread. AUC, the target most modern models prefer
*precisely because* it avoids extrapolation, is integrated over a **drug-specific** window. Cross-drug
AUC comparison is therefore not on a common scale either. **Both standard targets are compromised,
in different ways.**

# 2. Why this is a project and not a complaint

The *observation* is not new and I am not claiming it is. **npj Precision Oncology 2024**,
*"Overcoming limitations in current measures of drug response may enable AI-driven precision
oncology"*, states it: *"The GDSC extrapolated data from incomplete curves outside of the range of
tested concentrations that produced high and inaccurate IC50 values"*, and notes CCLE instead
**caps** incomplete curves at 8 µM — so the two flagship benchmarks handle the same problem
incompatibly. The same paper notes *"the vast majority of ML models for drug response prediction
are trained to predict IC50 or AUC."*

**What does not exist, as far as an adversarial search found: a model that treats these values as
what they statistically are — right-censored observations.** Survival analysis solved censoring
decades ago; this subfield discards it. **Being second to the
observation is fine; the artifact is the project.** Never claim otherwise in any write-up: the
2024 npj paper is cited as the motivating source, not competed with.

# 3. Data supply — verified to the byte, 2026-09-15

| resource | route | status |
|---|---|---|
| GDSC2 fitted dose-response | `cog.sanger.ac.uk/.../GDSC2_fitted_dose_response_27Oct23.xlsx` | **200, 21.3 MB, downloaded, schema read** |
| GDSC2 **raw per-well viability** | `.../GDSC2_public_raw_data_27Oct23.csv.zip` | **200, 122.7 MB** — lets me refit curves rather than trust the summary |
| Cell Model Passports model list | `cog.sanger.ac.uk/cmp/download/model_list_latest.csv.gz` | **200, 145 KB** |
| Cell Model Passports RNA-seq | `.../rnaseq_latest.csv.gz` | **200, 1.17 GB** |
| Cell Model Passports mutations | `.../mutations_all_latest.csv.gz` | **200, 309 MB** |
| ChEMBL REST / openFDA labels (PK anchor) | live API | **200** |

**The join is clean:** GDSC2 ships `SANGER_MODEL_ID`, which is Cell Model Passports' primary key.
No login, no DUA, no institutional email anywhere in the stack.

**Access note:** DepMap's own portal API is behind a Cloudflare Turnstile challenge and is **not**
usable headlessly. Cell Model Passports is the primary features route; the public figshare mirror
of DepMap 24Q4 (`10.25452/figshare.plus.27993248`) is the fallback. Recorded so nobody re-discovers
this.

# 4. PRE-REGISTERED PREDICTIONS — each can kill the project

## P1 — the censoring is real, not an artifact of reading the summary file
Refit dose-response curves from the **raw per-well viability data**. Predict: the censored fraction
recomputed from raw wells matches the summary-file flag within **±5 percentage points**, and
censored curves show **< 50% viability reduction at MAX_CONC** in the raw wells.
**KILL:** if refitting shows most flagged curves do reach 50% inhibition inside the tested range,
the premise is wrong and the project dies here.

## P2 — the censoring is non-random with respect to biology *(the load-bearing test)*
If censoring were a per-drug constant it would be absorbed by a per-drug intercept and would not
distort any sensibly-specified model. Predict: within drugs that are partially censored, censoring
rate varies by **cancer type (`TCGA_DESC`)** beyond chance, and by driver-mutation status.
**KILL:** if censoring within drug is independent of cancer type and genotype, the project collapses to a
per-drug normalisation issue — a footnote, not a project. **I expect this to be the most likely
cause of death and I am writing it down before looking.**

## P3 — standard models partly predict censorship rather than biology
Train a conventional model on `LN_IC50` with omics features. Separately train a classifier to
predict **only** "is this pair censored?" from the same features. Predict: the censorship classifier
achieves AUROC ≥ 0.80, and conventional-model performance is markedly worse when restricted to
uncensored pairs.
**KILL:** censorship classifier near chance (≤ 0.6), or performance equal on both subsets.

## P4 — censoring-aware modelling changes the answers
Identical features, identical splits, standard regression vs **censored (Tobit) likelihood**.
Predict: Spearman correlation between the two models' per-drug sensitivity rankings is **< 0.95**,
i.e. materially different calls.
**KILL:** rankings essentially identical (Spearman ≥ 0.98) → the correction does not matter.

## P5 — the corrected model agrees better with clinical reality
Anchor: established drug–cancer-type activity (approved indications via openFDA/ChEMBL). Predict:
the censoring-aware, Cmax-anchored score recovers clinically active pairs better than the
IC50-trained baseline.
**KILL:** no improvement. (Reported either way — a null here is publishable and honest.)

# 5. Controls, fixed in advance

- **Positive control.** The pipeline must recover canonical pharmacogenomic associations:
  **BRAF-mutant melanoma → vemurafenib/dabrafenib sensitivity**, and **EGFR-mutant lung →
  erlotinib/gefitinib**. If it cannot see effects everyone agrees exist, nothing else it says counts.
- **Null control — the tool needs a setting where it must return zero.** On a **simulated dataset with
  no censoring**, the censored-likelihood model must reproduce ordinary regression to within Monte
  Carlo error. If it does not, the implementation is wrong, not the field.
- **Cluster by the unit of sampling.** Uncertainty by cell-line-clustered *and*
  drug-clustered bootstrap. Never treat 242,036 curves as independent.
- **Raw before derived.** Every headline number checked against the per-well viability.
- **A null must say where the effect would have been.** Any "no difference" result reports
  the detectable effect size at the achieved n.
- **Splits.** Held-out **cell lines** and held-out **drugs** reported separately; random-split
  numbers are reported only alongside these, never alone.

# 6. Threats I can already name

1. **P2 failing** (§4) — the single most likely death.
2. **AUC as the field's escape hatch.** Many modern models already use AUC. §1 shows AUC has its own
   scale problem (200,000-fold range in screening windows), but I must test AUC-trained baselines
   too, not strawman IC50.
3. **Cmax anchoring is only as good as the PK compilation.** Free Cmax for ~286 drugs from labels and
   literature is manual, error-prone, and many GDSC compounds are **tool compounds with no clinical
   PK at all** — those are simply excluded, and the excluded fraction is reported up front.
4. **Censoring is informative, not random** — it depends on the very thing being predicted
   (potency). Tobit assumes a known censoring threshold, which here is `MAX_CONC` and *is* known
   per curve. That is the favourable case, but it must be stated.

# 7. Deliverable

A released model + corrected benchmark: censoring-aware, clinically-anchored drug-response
prediction, with the re-ranked GDSC landscape and the list of (drug, cancer-type) pairs whose
apparent sensitivity does not survive the correction. **Feasible on a local GPU; the entire data
stack is 1.6 GB.**
