---
title: "P3 RESULT — MIXED. The pre-registered AUROC bar was missed (0.720 vs 0.80); three unplanned analyses support the claim more strongly than the planned one."
status: RESULT, 2026-09-16. Pre-registered in docs/01 §4. Code: tools/{features,p3}.py
date: 2026-09-16
---

# 0. Decision

> **P3 is MIXED and is reported as such.** The pre-registered primary — *"the censorship
> classifier achieves AUROC ≥ 0.80"* — **was not met: median AUROC 0.720.** The pre-registered
> **kill** condition (AUROC ≤ 0.6) was not triggered, so the project survives, but the stated bar was
> missed and that is recorded plainly rather than reframed after the fact.
>
> The pre-registered secondary — *"conventional model performance is markedly worse restricted to
> uncensored pairs"* — **passed decisively.**

# 1. Setup

Features: Cell Model Passports — 969 cell lines × **422 features** (62 tissue/cancer-type one-hots,
357 driver-gene flags, MSI, mutational burden, ploidy). **No expression yet** — see §4.
All cross-validation is 5-fold over **held-out cell lines**. 162 drugs qualified
(≥250 curves, both classes ≥30).

# 2. The pre-registered tests

| test | pre-registered bar | result | verdict |
|---|---|---|---|
| censorship classifier AUROC | **≥ 0.80** | **median 0.720**, IQR [0.675, 0.777]; only 29/162 drugs (17.9%) reach 0.80 | **BELOW BAR** |
| conventional regression worse on identified pairs | "markedly" | Spearman **0.417 → 0.344**; Wilcoxon **p = 1.69 × 10⁻¹²** over 159 drugs | **PASS** |

Conventional LN_IC50 regression looks about **21% better than it is** — a fifth of its apparent
rank skill evaporates once you restrict to the pairs where an IC50 actually exists.

# 3. Three unplanned analyses, each stronger than the planned one

**3.1 A single bit explains a third of the target.** Regressing LN_IC50 on the binary
"uninformative" flag *alone*, with no biology at all:

| | |
|---|---|
| median R² across 249 drugs | **0.334** |
| mean R² | 0.315 |
| p90 | 0.582 |
| drugs where the flag alone explains > 50% of LN_IC50 variance | **58 / 249 (23%)** |

**3.2 Apparent skill tracks censorship predictability.** Across the 162 drugs,
**Spearman(censorship-AUROC, regression Spearman) = +0.676.** The drugs on which drug-response
models look most impressive are precisely the drugs whose *censorship status* is easiest to
predict. That is the claim of P3, measured directly rather than through the AUROC proxy.

**3.3 The effect is paired and consistent**, not driven by a few drugs — the 0.417 → 0.344 drop is
significant at p = 1.7 × 10⁻¹² by paired Wilcoxon across 159 drugs.

# 4. Why the AUROC bar may have been set against a handicapped model

The 0.80 bar was pre-registered without specifying a feature set; it was then tested with
**mutation and tissue features only**. Transcriptomics is the dominant feature type in this
literature and is absent here. Expression features are being added (`expr.py`) and P3 will be
**re-run and reported both ways** — the mutation-only number stands as recorded regardless of what
expression does to it.

**This is stated before seeing the expression result**, so that a later improvement cannot be
presented as if it had been the original finding.

# 5. What this does and does not license

**Licensed:** conventional drug-response models derive a material part of their apparent
performance from predicting whether a curve is informative, not from predicting potency. Three
independent measurements agree (§2 secondary, §3.1, §3.2).

**Not licensed:** the strong form — "censorship is highly predictable from cell-line biology."
At median AUROC 0.720 it is predictable, but only moderately, with the features tested so far.

# 6. Status

P1 **PASS** (`docs/03`) · P2 **PASS** (`docs/02`) · **P3 MIXED** · P4 (amended to a hurdle model,
`docs/03` §4) and P5 outstanding.

---

# 7. P3 re-run WITH expression (`p3b.py`) — bar still missed, claim substantially strengthened

Added 100 expression PCs (top-2,000 variable genes from 41,143, 944 cell lines) to the 422
mutation/tissue features. 161 drugs comparable.

| metric | mut + tissue | **+ expression** |
|---|---|---|
| censorship AUROC (median) | 0.721 | **0.756** |
| drugs reaching AUROC ≥ 0.80 | 18.0% | 26.1% |
| regression Spearman, all pairs | 0.418 | **0.539** |
| regression Spearman, identified pairs only | 0.344 | **0.382** |
| **inflation (all − identified)** | +0.073 | **+0.157** |

**The pre-registered 0.80 AUROC bar is still missed (0.756).** The improvement over mutation-only
is real (paired Wilcoxon p = 7.7 × 10⁻¹⁴) but does not reach the stated threshold. **P3's primary
is recorded as a miss under both feature sets.**

## 7.1 The unplanned result that matters more

Adding transcriptomics raised apparent rank performance by **+0.121** (0.418 → 0.539). Only
**+0.038** of that is real potency skill (0.344 → 0.382).

> **69% of the benefit of adding expression data is better prediction of *censorship*, not better
> prediction of *potency*.** The inflation more than doubled (+0.073 → +0.157) when the model got
> better.

This inverts the natural assumption. A stronger feature set does not dilute the artifact — it
**exploits it harder**, because the flat/responsive distinction is the easiest signal in the target
and a better model finds it first. Any future "improvement" on this benchmark measured against
LN_IC50 is therefore suspect by default.

Spearman(censorship AUROC, apparent regression skill) remains strongly positive: **+0.586**
(was +0.676).
