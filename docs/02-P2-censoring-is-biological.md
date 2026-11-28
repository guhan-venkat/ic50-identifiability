---
title: "P2 result: censoring in GDSC is not a per-drug constant. It varies with cancer type, in the cancer types that known biology predicts. The pre-registered test is met."
status: Result, 2026-09-15. Pre-registered in docs/01 section 4 before the test was run. Code: tools/p2fast.py
date: 2026-09-15
---

# 0. Decision

P2 is met. `docs/01` named this test, before the data were examined, as the one most likely to end
the project, and it did not. Censoring depends on cancer type within drug in 181 of 188 partially
censored drugs (96.3%, BH q < 0.05), and the between-type spread is 2.18 times the permutation
null.

The project has therefore passed a pre-registered check that could have ended it, on data sources
that had been verified.

# 1. Test and rationale

If censoring were a per-drug constant (drug X is not potent, so it is censored everywhere), a
per-drug intercept would absorb it entirely and the project would reduce to a footnote on
normalisation. The project therefore depends on whether censoring varies within a drug, across
biology.

For each drug censored between 5% and 95%, I permuted the cancer-type labels 5,000 times, preserving
group sizes, and compared the observed weighted SD of per-type censoring rates with the null.
Cancer types with fewer than 10 curves were dropped, and a drug needed at least 4 types and at
least 100 curves. `UNCLASSIFIED` was excluded. BH correction was applied across the 188 drugs
tested.

# 2. Result

| | |
|---|---|
| drugs partially censored (5% to 95%) | 188 / 286 |
| curves in scope | 129,843 |
| significant at q < 0.05 | 181 / 188 = 96.3% |
| median spread (max minus min censoring rate across cancer types, within drug) | 0.658 |
| median observed between-type SD vs permuted null | 0.1737 vs 0.0795, a ratio of 2.18 |

A median spread of 0.658 means that for a typical drug the most censored cancer type is about 66
percentage points more censored than the least censored.

# 3. Unplanned face-validity check

This check was not planned, and it is the strongest part of the result. The extremes are the first
place to compare a result with what is already known, and they behave as they should.

Drugs that should show no variation show none. The least significant results are Dinaciclib
(overall censoring 0.069), CDK9_5038 (0.086) and CDK9_5576 (0.073), which are broadly potent
compounds censored almost nowhere, and Bleomycin (0.926), which is censored almost everywhere.
With no room to vary at the floor or the ceiling, they show no structure. A test that flagged
these drugs would have been faulty.

Drugs whose censoring varies do so along known biology. The comparison below was not designed in
advance.

| drug | least censored | most censored | interpretation |
|---|---|---|---|
| ABT737 (BCL-2/BCL-XL inhibitor) | LAML 0.00 | PAAD 0.862 | AML is the BCL-2-dependent disease, the indication venetoclax was approved for. Pancreatic cancer is known for its resistance. |
| AZ960 (JAK2 inhibitor) | LCML 0.00 | PAAD 0.80 | Chronic myeloid leukaemia is the JAK/STAT-driven disease. |
| AZD4547 (FGFR inhibitor) | LAML 0.76 | SKCM 1.00 | Censored nearly everywhere; FGFR inhibitors need an FGFR alteration. |
| 5-Fluorouracil | DLBC 0.294 | LIHC 1.00 | Lymphoma lines are broadly chemosensitive; 5-FU monotherapy has no effect in liver. |

Censoring in these data is biological signal, not noise. The standard pipeline either extrapolates
it into an IC50 produced by the fit (GDSC) or replaces it with a constant cap (CCLE). The cell
lines in which a targeted drug works are the uncensored ones, and the current target variable
encodes that information least well where it matters most.

# 4. What is and is not yet established

Established: the censoring is (a) large, at 71.8% of curves (`docs/01` section 1); (b) corroborated
by an independent quantity, since censored curves have a mean AUC of 0.953 and 89.6% of them are
above 0.9; and (c) not absorbable by a per-drug term, which is what P2 tested and what the project
required.

Not yet established, and none of these is assumed:
- P1: refit from the 122.7 MB raw per-well viability file instead of the summary file. Not run.
- P3: whether standard models partly predict censorship rather than biology. Not run.
- P4: whether censored-likelihood (Tobit) modelling changes sensitivity rankings. Not run.
- P5: whether the corrected model agrees better with approved clinical indications. Not run.

The premise is therefore validated, but the project is not finished. Any write-up should keep
these two statements separate.

## 4.1 Caveats

1. Small cancer types. A type with 10 curves can reach a rate of 0 or 1 by chance. The permutation
   test preserves group sizes, so the p-values are valid, but the raw spread statistic is
   optimistic. The effect size to quote is therefore the ratio of observed SD to null SD (2.18),
   and not the spread of 0.658.
2. Cancer type is a proxy for genotype. P2 shows that censoring varies with lineage. Whether it
   varies with driver mutations within a lineage is a separate test and is not claimed here.
3. Cross-check pending. An independent, slower implementation (`p2.py`, pandas groupby, 2,000
   permutations) is running, and the two should agree. A disagreement would indicate an
   implementation bug and would not be a finding.
4. The observation is not novel and is not claimed as such: npj Precision Oncology 2024 names the
   extrapolation problem (`docs/01` section 2). The contribution is the artifact.

# 5. Next steps, in order

1. P1: refit curves from raw wells and confirm the censored fraction within +/-5 points.
2. Null control: the censored-likelihood model must reproduce ordinary regression on simulated
   data with no censoring before it is trusted on real data.
3. P3, then P4, then P5, with held-out-cell-line and held-out-drug splits reported separately.
4. Positive control throughout: BRAF-mutant melanoma with vemurafenib, and EGFR-mutant lung with
   erlotinib.

---

# 6. Cross-check completed (section 4.1, item 3): two independent implementations agree

`p2.py` (pandas groupby, 2,000 permutations, separate RNG stream) was compared with `p2fast.py`
(numpy bincount, 5,000 permutations). The two were written independently and run independently.

| | p2fast (authoritative) | p2 (cross-check) |
|---|---|---|
| partially-censored drugs | 188 | 188 |
| curves in scope | 129,843 | 129,843 |
| significant q < 0.05 | 181 / 188 (96.3%) | 182 / 188 (96.8%) |
| median spread | 0.658 | 0.658 |
| median obs SD vs null | 0.1737 vs 0.0795, ratio 2.18 | 0.1737 vs 0.0795, ratio 2.19 |

The effect size is identical to four decimal places. The difference between 181 and 182 is Monte
Carlo noise at the q = 0.05 boundary, between runs with different permutation counts and RNG
streams. Both runs are at their permutation floor (1/5001 and 1/2001 respectively) for the top
hits. The same drugs head both lists (5-FU, 5-azacytidine, ABT737, AZ960, AZ6102, 630600, 667880,
741909, 776928), and the same five are least significant (Dinaciclib, CDK9_5038, CDK9_5576,
Bleomycin, Dactinomycin).

Two cosmetic differences remain. Both are explained, and neither is a discrepancy.
1. `lo_type` / `hi_type` disagree for a few drugs (AT13148 DLBC vs MM at lo = 0.588; 50869 hi BLCA
   vs SKCM at hi = 1.00). These are ties: several cancer types share the same extreme rate, and
   `argmin`/`idxmin` break ties by ordering. This is a reporting artifact of naming one
   representative type, and it is a reason to quote the SD ratio instead of a named extreme type.
2. `p2.py` emitted `UserWarning: you are shuffling a 'StringArray' object ... shuffle is not
   guaranteed to behave correctly`. `p2fast.py` shuffles a plain float64 numpy array and is
   therefore the authoritative implementation. The agreement to four decimals indicates that the
   string shuffle did behave correctly, but I treat the cross-check as corroboration and not as an
   equal second result.
