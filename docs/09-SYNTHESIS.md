---
title: "SYNTHESIS. What a 240,324-curve cancer drug-response benchmark actually measures, and what it cannot."
status: MASTER SUMMARY, updated 2026-09-17. Indexes docs/01-12. PROJECT COMPLETE. All 31 recomputable headline numbers re-verified against the data (tools/verify_claims.py).
date: 2026-09-16
---

# 1. The finding, in one paragraph

GDSC2 is among the most-used benchmarks in computational cancer pharmacology. It reports a
half-maximal inhibitory concentration (IC50) for each of 240,324 (cell line, drug) pairs. **For
77.6% of them the experiment never observed half-maximal inhibition**, and the reported IC50 is
read off the extrapolated tail of a fitted curve — typically **11× above any concentration a
patient achieves**. Those numbers are not useless: they rank pairs about as well as bounded,
well-defined measures (ρ = 0.87–0.89, **zero sign flips** in 2,265 co-significant biomarker tests).
They are simply **not concentrations**. Where an IC50 *is* established the measurement is good
(replicates agree to 1.53×, within-drug ρ = 0.783), and models reach only **36%** of the resulting
ceiling — so for that subset the limit is modelling, not noise. The deliverable is a re-scored
benchmark that separates what was measured from what was inferred, an evaluation protocol that
stops one from being reported as the other, and a screening-design fix.

# 2. Evidence chain

| # | claim | evidence | doc |
|---|---|---|---|
| 1 | 77.6% of curves establish no IC50 | profile-likelihood interval per curve; validated **r = 0.977** against GDSC's own IC50 where data are informative | `03` |
| 2 | not an artefact of GDSC's curve fitting | rebuilt all 242,190 curves from **15,069,449 raw wells**; model-free criterion agrees to **0.0 pp** (72.3% vs 72.3%) | `03` |
| 3 | censored curves genuinely fail to kill | median viability **0.888 at the highest dose tested**; median minimum viability 0.825 | `03` |
| 4 | no usable middle ground | **LOWER = 0** — a 7-point design either identifies the IC50 or yields nothing, not even a lower bound | `03` |
| 5 | censoring is biological, not random | cancer-type dependence in **181/188 drugs (96.3%)**, 2.18× permutation null; ABT737 0.00 censored in LAML, AZ960 0.00 in LCML | `02` |
| 6 | models exploit it, increasingly | potency ρ 0.539 all pairs vs 0.382 identified-only; **69% of the gain from adding transcriptomics is censorship prediction** | `04` |
| 7 | the numbers are not concentrations | IC50 > clinical Cmax in **85.1%** of non-identified vs 24.2% of identified curves; 18/40 approved drugs <5% usable | `05` |
| 8 | but they are ordinally informative | ρ 0.867 vs AUC, 0.890 vs observed Emax, **0 sign flips** | `05` |
| 9 | it replicates in an independent screen | GDSC1: 60.2% censored; across **104,623 shared pairs**, measured IC50s replicate at r = 0.885, extrapolated ones at 0.605 | `07` |
| 10 | AUC does not transport | AUC replication 0.737 same concentration window vs 0.595 different; only 36.2% of shared pairs share a window | `07` |
| 11 | established IC50s are reliably measured | same-assay plate replicates: **90.3% agree on identification status**; where both establish an IC50, r = 0.927, median **1.53×** apart, within-drug **ρ = 0.783** → ceiling **0.885**, models reach 0.318 = **36%** | `08` §7 |
| 12 | but nothing transports across assays | cross-assay within-drug ρ = 0.428 → transport ceiling **0.654** | `08` |
| 13 | the field's OTHER convention is worse | applying CCLE's capping rule to the same curves: false positives **9.18% vs 5.11%** under a t-test (1.80×, 363 FDR hits from pure noise vs 1); a rank test fixes that, but effect sizes still attenuate to **0.468×** in >90%-censored drugs | `10` |
| 14 | the Cmax table is externally validated | FDA-label-derived Cmax vs the hand-entered values: median ratio **0.78×**, 90% within 3×, 100% within 10× | `10` |
| 15 | scope | **7,026** papers cite GDSC; **1,665** combine it with IC50 + ML; **1,948** pool it with CCLE; the drug-response-prediction literature grew 15 → 121 papers/year (2018 → 2025) | `10` §7 |
| 16 | a valid replacement exists, at a price | bounded measures recover **~60%** of the extrapolated IC50's associations (Emax 0.63×, per-drug VIAB@C 0.60×, both ρ ≈ 0.89 and ~0% sign flips). A **global** fixed reference costs two-thirds of the signal (0.32×) | `11` |
| 17 | and it transports where AUC does not | recomputed from raw wells in both screens (105,562 pairs): VIAB@C loses **0.025** when the concentration windows differ, AUC loses **0.079** | `11` §3 |
| 18 | a stronger learner does not close the gap | identical features, 133 drugs: ridge **0.345**, gradient boosting 0.338 (**p = 0.59, n.s.**), MLP 0.272 (p = 1.6e-16). Best reaches **39%** of the 0.885 ceiling; pan-drug sharing gives 0.302 | `12` |

# 3. Pre-registered outcomes, reported as they fell

| test | pre-registered bar | outcome |
|---|---|---|
| **P1** censored fraction from raw wells within ±5 pp | ±5 pp | **PASS** — 0.0 pp |
| **P2** censoring depends on cancer type within drug | — | **PASS** — 96.3% of drugs, 2.18× null |
| **P3a** censorship classifier AUROC ≥ 0.80 | 0.80 | **MISSED** — 0.721 (mutations), 0.756 (+expression) |
| **P3b** regression worse on identified pairs | "markedly" | **PASS** — 0.539 → 0.382, p = 1.05 × 10⁻²² |
| **P4** corrected and standard rankings differ (ρ < 0.95) | 0.95 | **PASS** — ρ 0.51–0.75 |
| **P4** corrected model performs better | — | **NEGATIVE** — standard ridge best on potency; holds for Tobit, hurdle and a converged EM cure model on matched features |
| **P5** corrected view agrees better with clinical reality | — | **PASS** — 85.1% vs 24.2% |

**Two of seven did not go the project's way and are reported as such.**

# 4. Six claims of mine withdrawn on my own evidence

1. *"The field trains on garbage."* — **too strong.** The values are ordinally informative (§2.8).
2. *"Censoring-aware correction improves discovery."* — **false.** Binary collapse scores 4.17 vs
   13.89 on canonical pharmacogenomics and loses PIK3CA/Pictilisib outright, because PI3K
   inhibitors are cytostatic. (`05`)
3. *"Measure choice determines which associations you find."* — **false.** A power artefact; effect
   sizes correlate 0.87–0.89 with zero sign flips. (`05`)
4. *"The cure mixture is unidentified."* — **false.** It was non-convergence (8/12 drugs needed
   >250 iterations) plus over-parameterisation (σ pinned at 205 features, stable at 20). (`06`)
5. *"Prefer AUC."* — **right only within one screen.** AUC is window-dependent and does not
   transport; an established IC50 does. (`07`)

6. *"Measurement noise is the binding constraint on this field."* — **withdrawn.** Reliability was
   computed on mean viability then used to bound IC50 prediction. Refit IC50-to-IC50 it is 0.783,
   ceiling 0.885, models at 36% — a modelling gap, not a noise floor. (`08` §7)

Each was caught by a check designed to be able to fail — raw-signal inspection, a permutation null,
an optimiser-convergence audit, a σ-floor sweep, an independent screen, and a re-derivation of the
reliability statistic on the right quantity. **One of the six (the hurdle's precision@10 win) was in
the project's favour before it was withdrawn** (`06` §6.2).

# 5. Deliverables

- **`GDSC2_rescored`** (240,324 rows, 12.2 MB) — per-curve `state`, profile-likelihood IC50 interval
  where established, bounded `emax_obs` and `auc_response` for every row, clinical Cmax annotation,
  and the single flag users need: **`ic50_is_concentration`**.
- **Evaluation protocol** (`protocol.py`) — reports potency-on-identified, detection AUROC, and the
  inflation between them separately, instead of one aggregate that mixes them.
- **Screening-design table** — 5 approved drugs are screened below their clinical Cmax *and* blind:
  Cyclophosphamide (needs 15× higher top concentration), Rapamycin, Vismodegib, Erlotinib,
  Temozolomide (2–2.5×).
- **Figures** — `fig1_curves.png` (real wells beside the IC50 GDSC reports for them),
  `fig2_coverage.png`, `fig3_cmax.png`, `fig4_conventions.png` (the two conventions' failure
  modes), `fig5_literature.png`.

# 6. What the project tells the field to do

1. **Never** read an extrapolated IC50 as a concentration — no exposure comparisons, no therapeutic
   index, no "resistant" calls. That is 77.6% of the benchmark.
2. **Within one screen, ranking is fine** — IC50, AUC and observed Emax agree ordinally.
3. **Across screens, only an established IC50 transports.** Always report the concentration window
   with an AUC; 63.8% of cross-screen comparisons silently compare different windows.
4. **Do not collapse to binary responsiveness** — it destroys cytostatic-drug signal.
5. **Report performance split by identification status**, and against the right ceiling: **0.885**
   for IC50 on established curves, **0.654** for anything crossing screens. A per-drug Spearman
   above the applicable ceiling indicates an easier evaluation, not a better model.
6. **If your response variable is capped, never analyse it with a t-test or linear model** — the
   false-positive rate is 1.8× nominal. Use rank statistics, and still treat the effect size as
   attenuated (`docs/10`).
7. **For a bounded, semantically valid target:** observed Emax, or VIAB@C with a **per-drug**
   reference. Never a global fixed reference. Expect ~60% of the association power, and take
   cross-screen transportability in exchange (`docs/11`).

# 7. Honest limits

- Plate replicates share cell-line stock and passage, so the reliability figures **overstate**
  true reproducibility and the ceilings are optimistic.
- The IC50-to-IC50 reliability (ρ = 0.783) is conditional on **both** replicates establishing an
  IC50 — 9,273 of 53,441 pairs, 61 drugs with n ≥ 40. It is a best-case subset by construction.
- Clinical Cmax is a crude reference: 72-hour continuous in-vitro exposure is not intermittent
  dosing, tumour ≠ plasma concentration, and active metabolites (irinotecan→SN-38,
  cyclophosphamide, tamoxifen→endoxifen) are not captured. It bounds **what the screen could
  observe**, not clinical efficacy.
- The reliability analysis uses mean viability across the dose series, not a refitted IC50, because
  most replicate instances have too few points to refit.
- The bounded-measure comparison is on GDSC2 biomarker associations; it has not been repeated on
  model training, where the trade-off may differ.
- The MLP in `docs/12` is sample-starved (≈750 rows per drug against 205 features), so its deficit
  is capacity mismatch rather than evidence that neural networks cannot help. A purpose-built
  multi-task architecture with drug-structure inputs is untested.
- **Two numbers in earlier drafts were wrong and are corrected in place**: docs/10 §0 said 91% of a
  drug's curves share the capped value (actual **78.0%** — written from assumption, not output), and
  docs/03 §3.2 quoted linear-σ CI widths while designating Hill-σ as primary (actual median
  **0.191** log₁₀, **98.4%** under 10-fold). Both were caught by a systematic re-verification pass;
  all 31 recomputable claims now check out.
- Findings are established on GDSC1 + GDSC2. **CCLE's capping rule was tested by applying it to
  GDSC curves, not by analysing CCLE itself** — the DepMap portal is Cloudflare-gated and the
  figshare mirror carries CRISPR rather than drug data. An 8 µM ceiling is estimated to censor
  ~78% of these curves, so the pathology is expected to transfer, but that is an estimate
  (`docs/10` §6). Direct measurement on CCLE and PRISM remains the clearest open gap.
  **Update 2026-10-21: closed.** E4 (docs/14) measured capping on CCLE's own release (t-test
  false positives 3.7x) and E16 on PRISM's own curves (2.5x for CCLE's rule; PRISM's own
  convention, dropping the value, keeps false positives nominal but misses 46% of the AAC
  associations, resistance markers lost at 1.8x the rate of sensitivity markers).

---

# 8. Two numbers that are not in conflict — 72.3% and 77.6%

Both appear above and they measure different things. Stated explicitly so no reader has to guess:

| number | criterion | what it means |
|---|---|---|
| **72.3%** | **observed viability never reached 0.5** anywhere in the tested range | model-free, needs no curve fitting. Used for **P1**, where it matched GDSC's own `IC50 > MAX_CONC` flag to **0.0 pp** — the point of that test was *agreement*, establishing that the censoring is real and not an artefact of GDSC's fitting. |
| **77.6%** | **no IC50 value is statistically compatible with the data**, by profile likelihood | stricter, and the headline. It additionally rejects curves that dip below 0.5 at a single noisy well without establishing an IC50, and curves whose fitted asymptote cannot be excluded from sitting above 0.5. |

The 5.3 pp gap is exactly those marginal curves. **72.3% is the floor** (you can see it in the raw
wells with no model at all); **77.6% is the statistically defensible figure**, and it is the one
used in `GDSC2_rescored`. Under the alternative σ model it is 81.9% (`docs/03` §3.3), so the
defensible range is **77.6–81.9%**, and the conservative claim quoted throughout is 77.6%.
