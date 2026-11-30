# Re-scored GDSC2 table

`GDSC2_rescored_public.csv.gz` has 240,324 rows, one per cell line and drug curve in GDSC2 release
8.5. The curves were rebuilt from 15,069,449 raw wells rather than taken from the published summary
file. The method and its validation are described in `docs/15` and `docs/14`, and the table is built
by `tools/release_v2.py`.

This version contains only the columns computed in this project. GDSC's own IC50 and AUC are omitted
because the GDSC terms of use do not grant redistribution. `tools/join_gdsc.py` adds them as
`gdsc_ic50_uM`, `gdsc_auc` and `auc_response = 1 - AUC` from a local copy of
`GDSC2_fitted_dose_response_27Oct23.xlsx` (Cell Model Passports downloads).

## Background

GDSC2 reports an IC50 for every curve. For 77.6% of curves, the data are compatible with no IC50
existing (profile likelihood), and the published value is supplied by the fitting model, which
assumes that viability eventually reaches zero and shares a position effect across all drugs tested
on a cell line. These values rank pairs similarly to bounded measures (Spearman 0.87 to 0.89), but they
are not concentrations, and part of their ranking comes from the cell line's response to other drugs.

## Columns

| column | description |
|---|---|
| `ic50_is_concentration` | True only when the curve identifies an IC50 (22.4% of rows). When False, GDSC's IC50 for that curve should not be read as a concentration. |
| `state` | `POINT`: IC50 identified. `UNINFORMATIVE`: the data are compatible with the drug never reaching 50% viability at any dose. |
| `ic50_log10_lo`, `ic50_log10_hi` | Profile-likelihood 95% interval on log10 IC50 (uM), for `POINT` rows only. Most span one step of the profile grid (0.19 log10, a 1.55-fold range). On GDSC2 plate replicates the intervals need to be about 1.5 times wider to cover plate-to-plate variation (`docs/14`, E21). |
| `ic50_ci_width_log10` | Interval width. 98.5% of `POINT` rows are narrower than 10-fold. |
| `emax_obs` | 1 minus the minimum observed viability. Bounded, model-free and defined for every row. |
| `minviab`, `viab_at_max` | Minimum observed viability and viability at the highest dose, from the rebuilt curve. |
| `einf_fitted`, `hill_fitted` | Fitted lower plateau and Hill slope. |
| `min_conc_uM`, `max_conc_uM` | Lowest and highest screened concentrations. |
| `cmax_uM` | Total plasma Cmax at the highest recommended dose (Liston and Davis, Clin Cancer Res 2017;23:3489-98, Tables 1 and 2), for 53 drugs; empty otherwise. |
| `cmax_free_uM` | Cmax corrected for plasma protein binding, from the same source. |
| `cmax_source` | Citation for the two Cmax columns. |
| `screen_covers_cmax` | Whether the highest screened concentration reached `cmax_uM`. |
| `ic50_above_cmax` | Whether GDSC's published IC50 exceeds `cmax_uM` (84.0% of unidentified and 25.1% of identified curves). |
| `SANGER_MODEL_ID`, `CELL_LINE_NAME`, `TCGA_DESC`, `DRUG_ID`, `DRUG_NAME`, `PUTATIVE_TARGET`, `PATHWAY_NAME` | Identifiers and annotation as in GDSC release 8.5. |

## Usage notes

Ranking within one screen. GDSC's IC50, its AUC and `emax_obs` agree ordinally. For drug-specific
biomarkers, adjust for the cell line's general sensitivity (Geeleher et al. 2016). On these data the
adjustment removes two thirds of the extrapolated IC50's associations, and every canonical
association strengthens.

Analyses in concentration units, such as exposure comparisons, therapeutic indices or resistance
calls, should use only rows with `ic50_is_concentration == True` and report the interval.

Comparisons across screens. Within a drug, published IC50s agree better between GDSC1 and GDSC2 when
the curve identifies the IC50 in GDSC2 and the IC50 lies inside the tested range in GDSC1 (median
Spearman 0.388) than when neither holds (0.265; `docs/14`, E2). Correlations pooled across drugs are
much higher and mostly reflect drug identity. No bounded measure transports across laboratories
clearly better than AUC. Report `max_conc_uM` alongside any AUC.

Statistical tests. When a response is capped or floored, use rank tests: a capped IC50 gives a
t-test false-positive rate of 18.4% on CCLE data. Curves without an IC50 should not be dropped.
Dropping them keeps false positives near nominal but loses resistance markers far more often than
sensitivity markers.

Model evaluation. Report potency on identified pairs and detection of unidentified curves separately
(`tools/protocol.py`), or combine them with the censored concordance index in `ic50id`, and compare
against a general-sensitivity baseline. A pooled correlation over all pairs mostly reflects drug
identity: the drug mean alone gives r = 0.844.

Training targets. Viability interpolated at a per-drug reference concentration (the drug's median
identified IC50) is bounded and defined for every curve. It is more reproducible across plates than
an extrapolated IC50 (0.669 against 0.618), and models trained on it rank potency as well as models
trained on GDSC's IC50 (0.351 against 0.343).

## Caveats

Plasma Cmax is only an approximate reference for a 72-hour continuous exposure in culture, since
tumour exposure and active metabolites differ. Where Liston and Davis list two regimens, the higher
Cmax is used, which makes the IC50-above-Cmax comparison conservative. Bleomycin is excluded because
its listed value is implausible by orders of magnitude.

## Sources and license

Source data: GDSC release 8.5 (Wellcome Sanger Institute) and Cell Model Passports. Cite Yang et al.
2013 and Iorio et al. 2016 for GDSC, and Liston and Davis 2017 for clinical exposure. The derived
columns in this table are released under CC BY 4.0.
