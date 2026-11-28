---
title: "P2 RESULT — censoring in GDSC is not a per-drug constant. It tracks cancer type, and it tracks the RIGHT cancer types. The load-bearing test passes."
status: RESULT, 2026-09-15. Pre-registered in docs/01 Section 4 BEFORE the test was run. Code: tools/p2fast.py
date: 2026-09-15
---

# 0. The decision

> **P2 PASSES.** The test `docs/01` named as *"the most likely cause of death, written down before
> looking"* did not kill the project. Censoring depends on cancer type within drug in **181 of 188
> partially-censored drugs (96.3%, BH q < 0.05)**, with a between-type spread **2.18x** the
> permutation null.
>
> **The project has therefore survived a pre-registered check that could have killed it, on a
> verified data supply.**

# 1. What was tested and why it was the hinge

If censoring were a **per-drug constant** — drug X is simply not potent, so it is censored
everywhere — then a per-drug intercept absorbs it entirely and the project collapses to a normalisation
footnote. The project lives or dies on whether censoring varies **within** a drug, **across
biology**.

Test: for each drug censored between 5% and 95%, permute cancer-type labels (preserving group
sizes) 5,000 times and compare the observed weighted SD of per-type censoring rates to the null.
Cancer types with < 10 curves dropped; drugs needing >= 4 types and >= 100 curves.
`UNCLASSIFIED` excluded. BH correction across the 188 drugs tested.

# 2. Result

| | |
|---|---|
| drugs partially censored (5–95%) | **188 / 286** |
| curves in scope | **129,843** |
| **significant at q < 0.05** | **181 / 188 = 96.3%** |
| median spread (max − min censoring rate across cancer types, within drug) | **0.658** |
| median observed between-type SD vs permuted null | **0.1737 vs 0.0795 → 2.18x** |

A median spread of 0.658 means that for a typical drug, the most-censored cancer type is ~66
percentage points more censored than the least.

# 3. The unplanned face-validity check, and it is the strongest part

The extremes behave exactly as they must, which is the first thing to look at (check the result against something you already know):

**Drugs that SHOULD be flat, are flat.** The least significant results are **Dinaciclib**
(overall censoring 0.069), **CDK9_5038** (0.086) and **CDK9_5576** (0.073) — broadly potent
compounds censored almost nowhere — and **Bleomycin** (0.926), censored almost everywhere. With no
room to vary at either ceiling or floor, they show no structure. A test that flagged these would
have been broken.

**Drugs that vary, vary along known biology.** Nobody designed this check; it fell out:

| drug | least censored | most censored | the point |
|---|---|---|---|
| **ABT737** (BCL-2/BCL-XL inhibitor) | **LAML 0.00** | PAAD 0.862 | AML is *the* BCL-2-dependent disease — the indication venetoclax was approved for. Pancreatic is notoriously resistant. |
| **AZ960** (JAK2 inhibitor) | **LCML 0.00** | PAAD 0.80 | Chronic myeloid leukaemia is the JAK/STAT-driven disease. |
| **AZD4547** (FGFR inhibitor) | LAML 0.76 | SKCM 1.00 | censored nearly everywhere — FGFR inhibitors need an FGFR alteration |
| **5-Fluorouracil** | DLBC 0.294 | **LIHC 1.00** | lymphoma lines broadly chemosensitive; 5-FU monotherapy does nothing in liver |

> **Censoring is not noise. It is the biological signal — and the standard pipeline either
> extrapolates it into a fabricated IC50 (GDSC) or flattens it to a constant cap (CCLE).**
> The cell lines where a targeted drug actually works are precisely the uncensored ones, and the
> current target variable encodes that information worst exactly where it matters most.

# 4. What this does and does not establish

**Established:** the censoring is (a) large — 71.8% of curves (`docs/01` §1), (b) corroborated by an
independent quantity — censored curves have mean AUC 0.953 with 89.6% above 0.9, and (c) **not
absorbable by a per-drug term**, which is what P2 tested and what the project needed.

**Not yet established** — and none of these are assumed:
- **P1** — refit from the 122.7 MB raw per-well viability rather than the summary file. Not run.
- **P3** — do standard models partly predict censorship rather than biology? Not run.
- **P4** — does censored-likelihood (Tobit) modelling change sensitivity rankings? Not run.
- **P5** — does the corrected model agree better with approved clinical indications? Not run.

So the premise is **validated**, but the project is not finished. The distinction matters and should not
be blurred in any write-up.

## 4.1 Honest caveats

1. **Small-n cancer types.** A type with 10 curves can hit a rate of 0 or 1 by chance. The
   permutation test preserves group sizes, so the **p-values are valid**; the raw *spread* statistic
   is optimistic, which is why the 2.18x SD-vs-null ratio is the effect size to quote, not 0.658.
2. **Cancer type is a proxy for genotype.** P2 shows censoring tracks lineage. Whether it tracks
   driver mutations within lineage is a separate test and is not claimed here.
3. **Cross-check pending.** An independent slower implementation (`p2.py`, pandas groupby,
   2,000 permutations) is running; the two should agree. Disagreement would mean an implementation
   bug, not a finding.
4. **The observation is not novel and is not claimed as such** — npj Precision Oncology 2024 names
   the extrapolation problem (`docs/01` §2). **The artifact is the contribution.**

# 5. Next, in order

1. **P1** — refit curves from raw wells; confirm the censored fraction within ±5 points.
2. **Null control** — censored-likelihood model must reproduce ordinary regression on
   simulated data with no censoring, before it is trusted on real data.
3. **P3 → P4 → P5**, with held-out-cell-line and held-out-drug splits reported separately.
4. Positive control throughout: BRAF-mutant melanoma → vemurafenib; EGFR-mutant lung → erlotinib.

---

# 6. Cross-check CLOSED (§4.1 item 3) — two independent implementations agree

`p2.py` (pandas groupby, 2,000 permutations, separate RNG stream) vs `p2fast.py` (numpy bincount,
5,000 permutations). Written independently; run independently.

| | p2fast (authoritative) | p2 (cross-check) |
|---|---|---|
| partially-censored drugs | 188 | 188 |
| curves in scope | 129,843 | 129,843 |
| significant q < 0.05 | **181 / 188 (96.3%)** | 182 / 188 (96.8%) |
| median spread | 0.658 | 0.658 |
| **median obs SD vs null** | **0.1737 vs 0.0795 → 2.18x** | **0.1737 vs 0.0795 → 2.19x** |

**The effect size is identical to four decimal places.** The 181-vs-182 difference is Monte Carlo
noise at the q = 0.05 boundary between runs with different permutation counts and RNG streams; both
runs sit on their permutation floor (1/5001 and 1/2001 respectively) for the top hits. The same
drugs head both lists (5-FU, 5-azacytidine, ABT737, AZ960, AZ6102, 630600, 667880, 741909, 776928)
and the same five are least significant (Dinaciclib, CDK9_5038, CDK9_5576, Bleomycin, Dactinomycin).

**Two cosmetic differences, both explained, neither a discrepancy:**
1. `lo_type` / `hi_type` disagree for a few drugs (AT13148 DLBC vs MM at lo = 0.588; 50869 hi BLCA
   vs SKCM at hi = 1.00). These are **ties** — several cancer types share the identical extreme rate,
   and `argmin`/`idxmin` break ties by ordering. It is a reporting artifact of naming one
   representative, and is a reason to quote the **SD ratio** rather than a named extreme type.
2. `p2.py` emitted `UserWarning: you are shuffling a 'StringArray' object ... shuffle is not
   guaranteed to behave correctly`. **`p2fast.py` is therefore the authoritative implementation** —
   it shuffles a plain float64 numpy array. The agreement to four decimals indicates the string
   shuffle did in fact behave, but the cross-check is treated as corroborating, not co-equal.
