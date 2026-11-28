---
title: "the constructive proposal, and the trade-off it cannot escape: bounded, semantically valid measures recover ~60% of the associations an extrapolated IC50 does"
status: RESULT, 2026-09-17. Code: tools/{fixedconc,fixedconc_genomewide,fixedconc_cross,perdrug_ref,viab_at_cmax}.py
date: 2026-09-17
---

# 0. The question, and the answer

`docs/03`–`10` mostly say what *not* to do. A criticism without a replacement is worth much less
than one with a replacement, so: **is there a response measure that is semantically valid AND as
informative as the extrapolated IC50?**

> **No — and the gap is quantified. The best bounded measures recover about 60% of the
> associations an extrapolated IC50 finds. They buy valid semantics and cross-screen
> transportability with a real loss of statistical power, and that trade is unavoidable rather
> than a failure of any particular measure.**

# 1. Candidates

| measure | definition | coverage |
|---|---|---|
| **EXTRAP** | GDSC's LN_IC50 (the incumbent) | 100% |
| **EMAXOBS** | 1 − minimum observed viability | 100% |
| **VIAB@1 µM** | viability interpolated at a fixed **global** 1 µM, inside the tested range | 93.5% |
| **REF_MED** | viability at a **per-drug** reference = that drug's own median established IC50 | 99.9% |
| **REF_STEEP** | viability where the drug's median curve is steepest | 94.8% |
| **VIAB@Cmax** | viability at the drug's clinical Cmax | 29/40 PK drugs |

All except EXTRAP are bounded and require no extrapolation.

# 2. Genome-wide comparison — 30,321 drug × gene tests, Mann-Whitney, tie-aware effect size

| measure | significant q<0.05 | vs EXTRAP | ρ with EXTRAP | sign flips |
|---|---|---|---|---|
| **EXTRAP** | **713** | 1.00× | 1.000 | — |
| **EMAXOBS** | 450 | **0.63×** | **0.890** | 0.09% |
| **REF_MED** (per-drug) | 428 | **0.60×** | **0.888** | **0.00%** |
| VIAB@1 µM (global) | 228 | 0.32× | 0.662 | 0.59% |
| REF_STEEP | 231 | 0.32× | 0.698 | 0.62% |

**Observed Emax and a per-drug-referenced VIAB@C are essentially tied and clearly best among the
bounded measures.** Neither matches the extrapolated IC50 for raw association-finding power.

## 2.1 A recommendation of mine, withdrawn on the same day I made it

An earlier draft of this document recommended **VIAB@1 µM** on the strength of the 15 canonical
associations, where it scored **14.45 against EXTRAP's 15.14** — "95% of the signal at 93.5%
coverage". **Genome-wide it finds 228 significant associations against 713, i.e. 32%.**

The reason is obvious in hindsight and was predictable: a **global** 1 µM reference is saturating
for nanomolar drugs (Bortezomib) and inert for weak ones (Temozolomide), so it has little variance
to work with for most of the panel. The canonical set is dominated by BRAF/MEK/EGFR/PI3K inhibitors
that happen to act near 1 µM.

> **This is the second time in two days that a conclusion drawn from the canonical set was wrong
> genome-wide** — the first was capping in `docs/10` §3.2. The canonical set is useful for checking
> *direction* and catching gross errors. It must not be used to rank measures.

**The per-drug reference is the fix**, and it works: REF_MED nearly doubles VIAB@1 µM's power
(428 vs 228), raises agreement with EXTRAP from 0.662 to 0.888, and drops sign flips to zero.

# 3. Where the bounded measures win: transport across screens

`docs/07` showed AUC does not transport because it is integrated over each screen's own window.
`VIAB@C` is window-independent **by construction**. Tested like-for-like — the same quantity
recomputed from raw wells in both GDSC1 and GDSC2, **105,562 overlapping pairs, 122 drugs**, of
which only **37.3% share a concentration window**:

| measure | overall r | same window | different window | **drop** |
|---|---|---|---|---|
| AUC-like | 0.584 | 0.642 | 0.562 | **0.079** |
| **VIAB@1 µM** | **0.649** | 0.664 | 0.639 | **0.025** |

**VIAB@C delivers on its design claim: three times less window-dependent than AUC, and better
overall cross-screen agreement.** This is the one axis on which a bounded fixed-concentration
measure clearly beats the alternatives.

# 4. VIAB@Cmax — the clinically anchored version

Anchoring the per-drug reference to each drug's clinical Cmax. Defined for **29 of 40** drugs with
clinical PK — the other 11 are exactly the drugs `docs/05` §3.1 found were never screened to their
own Cmax. On the 7 canonical associations where both are defined it **beats EXTRAP on 5 of 7**, all
directions correct.

Read directly — median viability at clinically achievable exposure, and the share of lines it
drives below 50%:

| drug | median viab@Cmax | % of lines below 50% |
|---|---|---|
| Irinotecan | 0.658 | 35% |
| Vorinostat | 0.754 | 15% |
| Dasatinib | 0.795 | 17% |
| Trametinib | 0.838 | 10% |
| Dabrafenib | 0.922 | 6% |
| **Gefitinib** | **0.950** | **2%** |
| **Ribociclib** | 0.967 | **1%** |
| **Lenalidomide** | 1.002 | **0%** |

> At concentrations patients actually achieve, most approved targeted agents reduce viability below
> 50% in **fewer than 10% of cell lines** in a 72-hour assay.

**This is a statement about the assay's window, not about the drugs.** Cell lines are not tumours,
72-hour continuous exposure is not chronic dosing, and several of these agents act through
mechanisms a short-term viability readout cannot see at all — Lenalidomide is immunomodulatory;
anti-angiogenic and differentiating agents are likewise invisible. The honest reading is that
short-term viability at clinical exposure is a **narrow** window onto drug activity, and the IC50
has been obscuring how narrow. **VIAB@Cmax is proposed for clinically-framed questions, on ~29
drugs, not as a general-purpose replacement.**

# 5. The recommendation, final form

1. **Within one screen, for modelling and biomarker discovery:** use **observed Emax**, or
   **VIAB@C with a per-drug reference**. They are equivalent (0.63× and 0.60× of EXTRAP's power,
   ρ ≈ 0.89, ~0% sign flips) and both are bounded and semantically valid.
2. **Across screens:** use **VIAB@C**. It is three times less window-dependent than AUC (drop 0.025
   vs 0.079) and agrees better overall (0.649 vs 0.584).
3. **Never use a global fixed reference** across a panel spanning nanomolar to millimolar — it costs
   two-thirds of the signal.
4. **For clinically-framed questions:** **VIAB@Cmax**, reported with the fraction of drugs whose
   screen never reached Cmax — that fraction is itself a finding.
5. **If raw association-finding power is what you want, the extrapolated IC50 still wins** — and you
   must then never interpret it as a concentration (`docs/05`). **That is the trade, stated
   plainly.** It exists because the extrapolated value borrows information from the shape of the
   whole curve, including the region where nothing was observed.

# 6. Why the trade cannot be escaped

The extrapolated IC50 is not free information. It is a model-based summary that uses the fitted
curve's tail — which is why it carries more association signal *and* why it is not a measurement
(`docs/03`, `docs/07`: it replicates at r = 0.605 versus 0.885 for established values). A bounded
measure refuses to use the unobserved region, and pays for that refusal in power.

**The correct response is therefore not to pick one measure, but to report the pair:** a bounded
measure for anything interpreted in physical units, and the identification status alongside it so a
reader knows which curves carry a real IC50 at all. That is exactly what `GDSC2_rescored` ships.
