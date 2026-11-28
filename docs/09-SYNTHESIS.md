---
title: "Synthesis: what a cancer drug-response benchmark of 240,324 curves measures, and what it does not"
status: summary, updated 2026-09-17. Indexes docs/01-12. Project complete. All 31 main numbers that can be recomputed were re-verified against the data (tools/verify_claims.py).
date: 2026-09-16
---

# 1. Summary

GDSC2 is among the most-used benchmarks in computational cancer pharmacology. It reports a
half-maximal inhibitory concentration (IC50) for each of 240,324 (cell line, drug) pairs. For 77.6%
of them the experiment never observed half-maximal inhibition, and the reported IC50 is read off the
extrapolated tail of a fitted curve, typically 11 times above any concentration a patient achieves.
These values are still informative as ranks. They order pairs about as well as bounded, well-defined
measures (Spearman 0.87 to 0.89, with no sign flips in 2,265 co-significant biomarker tests), but
they are not concentrations. Where an IC50 is established the measurement is good (replicates agree
to 1.53-fold, within-drug Spearman 0.783). Models reach only 36% of the resulting ceiling, so for
that subset the limit is modelling and not noise. The deliverables are a re-scored benchmark that
separates what was measured from what was inferred, an evaluation protocol that keeps one from being
reported as the other, and a fix to the screening design.

# 2. Evidence chain

| # | Claim | Evidence | Doc |
|---|---|---|---|
| 1 | 77.6% of curves establish no IC50 | Profile-likelihood interval per curve; validated at r = 0.977 against GDSC's own IC50 where the data are informative | `03` |
| 2 | This is not an artefact of GDSC's curve fitting | All 242,190 curves rebuilt from 15,069,449 raw wells; a model-free criterion agrees to 0.0 percentage points (72.3% against 72.3%) | `03` |
| 3 | In censored curves the drug does not kill the cells | Median viability 0.888 at the highest dose tested; median minimum viability 0.825 | `03` |
| 4 | There is no usable intermediate state | LOWER = 0: a 7-point design either identifies the IC50 or yields nothing, not even a lower bound | `03` |
| 5 | Censoring is biological rather than random | Dependence on cancer type in 181/188 drugs (96.3%), 2.18 times the permutation null; ABT737 0.00 censored in LAML, AZ960 0.00 in LCML | `02` |
| 6 | Models exploit it, and increasingly so | Potency Spearman 0.539 on all pairs against 0.382 on identified pairs only; 69% of the gain from adding transcriptomics is censorship prediction | `04` |
| 7 | The values are not concentrations | IC50 above clinical Cmax in 85.1% of non-identified curves against 24.2% of identified curves; 18/40 approved drugs under 5% usable | `05` |
| 8 | The values are ordinally informative | Spearman 0.867 against AUC and 0.890 against observed Emax; 0 sign flips | `05` |
| 9 | The result replicates in an independent screen | GDSC1: 60.2% censored; across 104,623 shared pairs, measured IC50s replicate at r = 0.885 and extrapolated ones at 0.605 | `07` |
| 10 | AUC does not transport | AUC replication 0.737 with the same concentration window against 0.595 with different windows; only 36.2% of shared pairs share a window | `07` |
| 11 | Established IC50s are reliably measured | Same-assay plate replicates: 90.3% agree on identification status. Where both establish an IC50, r = 0.927, median 1.53 times apart, within-drug Spearman 0.783, giving a ceiling of 0.885; models reach 0.318, which is 36% of it | `08` section 7 |
| 12 | Nothing transports across assays | Cross-assay within-drug Spearman 0.428, giving a transport ceiling of 0.654 | `08` |
| 13 | The field's other convention is worse | CCLE's capping rule applied to the same curves: false positives 9.18% against 5.11% under a t-test (1.80 times; 363 FDR hits from pure noise against 1). A rank test fixes that, but effect sizes still attenuate to 0.468 times in drugs more than 90% censored | `10` |
| 14 | The Cmax table is externally validated | Cmax derived from FDA labels against the hand-entered values: median ratio 0.78, 90% within 3 times, 100% within 10 times | `10` |
| 15 | Scope | 7,026 papers cite GDSC; 1,665 combine it with IC50 and machine learning; 1,948 pool it with CCLE; the drug-response-prediction literature grew from 15 to 121 papers per year (2018 to 2025) | `10` section 7 |
| 16 | A valid replacement exists, at a cost | Bounded measures recover about 60% of the extrapolated IC50's associations (Emax 0.63 times, per-drug VIAB@C 0.60 times, both with Spearman about 0.89 and about 0% sign flips). A global fixed reference costs two-thirds of the signal (0.32 times) | `11` |
| 17 | The replacement transports where AUC does not | Recomputed from raw wells in both screens (105,562 pairs): VIAB@C loses 0.025 when the concentration windows differ, AUC loses 0.079 | `11` section 3 |
| 18 | A stronger learner does not close the gap | Identical features, 133 drugs: ridge 0.345, gradient boosting 0.338 (p = 0.59, not significant), MLP 0.272 (p = 1.6e-16). The best reaches 39% of the 0.885 ceiling; pan-drug sharing gives 0.302 | `12` |

# 3. Predictions and outcomes

| Test | Pre-registered threshold | Outcome |
|---|---|---|
| P1: censored fraction from raw wells within +/-5 percentage points | +/-5 percentage points | met, 0.0 percentage points |
| P2: censoring depends on cancer type within drug | - | met, 96.3% of drugs, 2.18 times the null |
| P3a: censorship classifier AUROC >= 0.80 | 0.80 | not met, 0.721 (mutations), 0.756 (with expression added) |
| P3b: regression worse on identified pairs | "markedly" | met, 0.539 to 0.382, p = 1.05e-22 |
| P4: corrected and standard rankings differ (Spearman < 0.95) | 0.95 | met, Spearman 0.51 to 0.75 |
| P4: corrected model performs better | - | negative: standard ridge is best on potency; this holds for Tobit, hurdle and a converged EM cure model on matched features |
| P5: corrected view agrees better with clinical reality | - | met, 85.1% against 24.2% |

Two of the seven outcomes went against the project's expectations.

# 4. Claims withdrawn

I withdrew six of my own claims on evidence from later analyses in this project.

1. "The field trains on garbage." This was too strong. The values are ordinally informative
   (section 2, row 8).
2. "Censoring-aware correction improves discovery." False. Binary collapse scores 4.17 against 13.89
   on canonical pharmacogenomics and loses PIK3CA/Pictilisib entirely, because PI3K inhibitors are
   cytostatic. (`05`)
3. "Measure choice determines which associations you find." False. It was a power artefact; effect
   sizes correlate at 0.87 to 0.89 with no sign flips. (`05`)
4. "The cure mixture is unidentified." False. The cause was non-convergence (8/12 drugs needed more
   than 250 iterations) together with over-parameterisation (sigma pinned at 205 features, stable
   at 20). (`06`)
5. "Prefer AUC." This is right only within one screen. AUC depends on the concentration window and
   does not transport; an established IC50 does. (`07`)
6. "Measurement noise is the binding constraint on this field." Withdrawn. Reliability was computed
   on mean viability and then used to bound IC50 prediction. Recomputed from IC50 to IC50 it is
   0.783, with a ceiling of 0.885 and models at 36%, which is a modelling gap and not a noise floor.
   (`08` section 7)

Each was caught by a check that could have failed: raw-signal inspection, a permutation null, an
optimiser-convergence audit, a sigma-floor sweep, an independent screen, and a re-derivation of the
reliability statistic on the correct quantity. One of the six (the hurdle's precision@10 win) was in
the project's favour before it was withdrawn (`06` section 6.2).

# 5. Deliverables

- `GDSC2_rescored` (240,324 rows, 12.2 MB). For each curve it gives `state` and the
  profile-likelihood IC50 interval where one is established. Every row has bounded `emax_obs` and
  `auc_response`, a clinical Cmax annotation, and the one flag users need, `ic50_is_concentration`.
- Evaluation protocol (`protocol.py`). It reports potency on the identified subset, detection AUROC,
  and the inflation between them as separate numbers, in place of one aggregate that mixes them.
- Screening-design table. 5 approved drugs are both screened below their clinical Cmax and blind:
  Cyclophosphamide (needs a 15 times higher top concentration), Rapamycin, Vismodegib, Erlotinib,
  Temozolomide (2 to 2.5 times).
- Figures: `fig1_curves.png` (measured wells beside the IC50 GDSC reports for them),
  `fig2_coverage.png`, `fig3_cmax.png`, `fig4_conventions.png` (the failure modes of the two
  conventions), `fig5_literature.png`.

# 6. Recommendations

1. Never read an extrapolated IC50 as a concentration: no exposure comparisons, no therapeutic
   index, no "resistant" calls. This applies to 77.6% of the benchmark.
2. Within one screen, ranking is fine. IC50, AUC and observed Emax agree ordinally.
3. Across screens, only an established IC50 transports. Always report the concentration window
   with an AUC; 63.8% of cross-screen comparisons compare different windows without saying so.
4. Do not collapse the response to binary responsiveness, because that removes the signal of
   cytostatic drugs.
5. Report performance split by identification status and against the applicable ceiling: 0.885 for
   IC50 on established curves, 0.654 for anything crossing screens. A per-drug Spearman above the
   applicable ceiling indicates an easier evaluation, not a better model.
6. Never analyse a capped response variable with a t-test or a linear model; the false-positive
   rate is 1.8 times nominal. Use rank statistics, and still treat the effect size as attenuated
   (`docs/10`).
7. For a bounded, semantically valid target, use observed Emax, or VIAB@C with a per-drug
   reference, and never a global fixed reference. Expect about 60% of the association power, with
   cross-screen transportability gained in exchange (`docs/11`).

# 7. Limitations

- Plate replicates share cell-line stock and passage, so the reliability figures overstate true
  reproducibility and the ceilings are optimistic.
- The IC50-to-IC50 reliability (Spearman 0.783) is conditional on both replicates establishing an
  IC50: 9,273 of 53,441 pairs, and 61 drugs with n >= 40. By construction it is a best-case subset.
- Clinical Cmax is a crude reference. A 72-hour continuous in-vitro exposure is not intermittent
  dosing, tumour concentration is not plasma concentration, and active metabolites (irinotecan to
  SN-38, cyclophosphamide, tamoxifen to endoxifen) are not captured. It bounds what the screen
  could observe, not clinical efficacy.
- The reliability analysis uses mean viability across the dose series, not a refitted IC50, because
  most replicate instances have too few points to refit.
- The bounded-measure comparison is on GDSC2 biomarker associations. It has not been repeated on
  model training, where the trade-off may differ.
- The MLP in `docs/12` is sample-starved (about 750 rows per drug against 205 features), so its
  deficit reflects a capacity mismatch and is not evidence that neural networks cannot help. A
  purpose-built multi-task architecture with drug-structure inputs is untested.
- Two numbers in earlier drafts were wrong and are corrected in place. docs/10 section 0 said that
  91% of a drug's curves share the capped value (the actual figure is 78.0%; the earlier number was
  written from assumption, not from output). docs/03 section 3.2 quoted CI widths under the
  linear-sigma model while designating the Hill-sigma model as primary (the actual median is 0.191
  log10, with 98.4% under 10-fold). Both were caught by a systematic re-verification pass, and all
  31 recomputable claims now check out.
- The findings are established on GDSC1 and GDSC2. CCLE's capping rule was tested by applying it to
  GDSC curves, not by analysing CCLE itself. The DepMap portal is behind a Cloudflare challenge and
  the figshare mirror carries CRISPR data rather than drug data. An 8 uM ceiling is estimated to
  censor about 78% of these curves, so the same failure is expected to transfer, but that is an
  estimate (`docs/10` section 6). Direct measurement on CCLE and PRISM remains the clearest open
  gap.
  Update 2026-10-21: this gap is closed. E4 (docs/14) measured capping on CCLE's own release (t-test
  false positives 3.7 times nominal). E16 measured it on PRISM's own curves, where CCLE's rule gives
  2.5 times nominal. PRISM's own convention, dropping the value, keeps false positives nominal but
  misses 46% of the AAC associations, with resistance markers lost at 1.8 times the rate of
  sensitivity markers.

---

# 8. The 72.3% and 77.6% figures

Both numbers appear above. They are not in conflict, because they measure different things.

| Number | Criterion | Meaning |
|---|---|---|
| 72.3% | Observed viability never reached 0.5 anywhere in the tested range | Model-free; needs no curve fitting. Used for P1, where it matched GDSC's own `IC50 > MAX_CONC` flag to 0.0 percentage points. The purpose of that test was agreement: it established that the censoring is real and not an artefact of GDSC's fitting. |
| 77.6% | No IC50 value is statistically compatible with the data, by profile likelihood | Stricter, and the main reported figure. It additionally rejects curves that dip below 0.5 at a single noisy well without establishing an IC50, and curves whose fitted asymptote cannot be excluded from lying above 0.5. |

The 5.3 percentage point gap consists of those marginal curves. The 72.3% figure is the floor, and
it can be seen in the raw wells with no model at all. The 77.6% figure is the one the statistical
criterion supports, and it is the one used in `GDSC2_rescored`. Under the alternative sigma model it
is 81.9% (`docs/03` section 3.3), so the supported range is 77.6% to 81.9%, and the conservative
figure quoted throughout is 77.6%.
