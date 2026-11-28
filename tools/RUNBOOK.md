# Pipeline run order

All inputs are open data and require no login, data use agreement or institutional affiliation.
Python is run with
`uv run --with pandas --with numpy --with pyarrow --with scipy --with scikit-learn
--with openpyxl --with matplotlib`.

## Input files

| File | Source | Size |
|---|---|---|
| `GDSC2.xlsx` | `cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC2_fitted_dose_response_27Oct23.xlsx` | 21 MB |
| `GDSC2_raw.csv.zip` | `.../GDSC2_public_raw_data_27Oct23.csv.zip` | 123 MB |
| `GDSC1.xlsx` | `.../GDSC1_fitted_dose_response_27Oct23.xlsx` | 29 MB |
| `GDSC1_raw.csv.zip` | `.../GDSC1_public_raw_data_27Oct23.csv.zip` | 66 MB |
| `model_list.csv.gz`, `mutations.csv.gz`, `rnaseq.csv.gz` | `cog.sanger.ac.uk/cmp/download/...` | 0.1 MB / 309 MB / 1.17 GB |

The DepMap portal API should not be used: it is behind a Cloudflare challenge and cannot be reached
from a script. Cell-line features come from Cell Model Passports.

## Run order

| # | Script | Output | Notes |
|---|---|---|---|
| 1 | `extrap.py` | the 71.8% figure from the fitted file | no raw data needed |
| 2 | `normalize.py` | `curves.parquet`: 3.3M normalised drug wells, 242,190 curves | GDSC2 uses `NC-1` and GDSC1 uses `NC-0`. A pipeline written only for GDSC2 yields zero curves on GDSC1 without an error |
| 3 | `p1.py` | `p1_joined.parquet`: P1, model-free censoring against the fitted flag | |
| 4 | in order: `decompose.py`, `decompose2.py`, `decompose3.py` | the FLAT/DECLINING split, then the analysis that refuted it | kept to show that the threshold approach was discarded, not tuned |
| 5 | `hillfit.py` | `hillfit.parquet`: profile-likelihood IC50 intervals | `hillfit.py sigma_hill.npy hillfit_hs.parquet` for the Hill-sigma variant (primary) |
| 6 | `sigmacheck.py`, `sensitivity.py` | sigma calibration (chi-square per df = 1.047) and the sweep over sigma models | |
| 7 | `classify.py` | `classified.parquet`: POINT / LOWER / UNINFORMATIVE and the r = 0.977 control | |
| 8 | `features.py`, `expr.py` | `features.parquet`, `expr_pcs.parquet` | `expr.py` streams 78.8M rows |
| 9 | `p2fast.py` | P2: censoring depends on cancer type | `p2.py` is the slower independent cross-check |
| 10 | `p3.py`, `p3b.py` | P3 with and without expression | |
| 11 | in order: `p4.py`, `p4b.py`, `curecheck.py`, `sigmafloor.py`, `cure_em.py`, `p4d.py` | the four-arm model comparison and two corrections to the CURE arm | `p4c.py` is the circularity check and the held-out-drug run |
| 12 | `release.py` | `GDSC2_rescored.csv.gz`, the released table | |
| 13 | `indications.py`, `p5.py` | P5, clinical Cmax comparison | |
| 14 | `cmax_fda.py` | FDA-label Cmax validation | use the narrow, field-restricted search only; the broad fallback is contaminated (it matches other drugs' labels) |
| 15 | `replicate.py`, `ceiling.py`, `within_rep.py`, `rep_ic50.py` | GDSC1 external validation and the reliability ceilings | `rep_ic50.py` refits 231,587 replicate instances |
| 16 | `biomarker.py`, `biomarker2.py`, `measure_disagree.py` | 33,727 drug x gene association tests under four measures | |
| 17 | in order: `convention.py`, `cap_pathology.py`, `cap_ranktest.py`, `cap_recovery_rank.py`, `cap_recovery_rank2.py`, `cap_attenuation.py` | GDSC extrapolation compared with CCLE capping | the `rank2` step corrects a median-based direction estimator that made capping look far worse than it is |
| 18 | in order: `fixedconc.py`, `fixedconc_genomewide.py`, `perdrug_ref.py`, `fixedconc_cross.py`, `viab_at_cmax.py` | the constructive proposal | the VIAB@1 uM recommendation was withdrawn on the result of `fixedconc_genomewide.py` |
| 19 | `models_strong.py` | ridge, gradient boosting and MLP against the reliability ceiling | |
| 20 | `protocol.py`, `blast_radius.py`, `figures.py`, `figures2.py` | evaluation protocol, literature scope, figures | |

## Known pitfalls

1. Negative-control tags differ between screens (`NC-1` and `NC-0`). See step 2.
2. Response measures should not be ranked on the 15 canonical associations. Two conclusions drawn
   that way, on capping (step 17) and on VIAB@1 uM (step 18), were wrong genome-wide. The canonical
   set is for checking direction and catching gross errors only.

## Compute

Everything runs on a laptop. The slowest steps are `expr.py` (about 10 min), `rep_ic50.py`
(231,587 curve fits) and `models_strong.py` (MLP across about 230 drugs x 5 folds). The full data
footprint is about 1.6 GB of inputs and 68 MB of outputs.

## Extension (docs/13-15) and manuscript, 2026-09-23/24

| # | Script | Output |
|---|---|---|
| 21 | `drivers.py` | rebuilds `drivers.parquet` from Cell Model Passports (`cancer_driver` flag); matches exactly |
| 22 | `fetch_pharmacodb.py` | per-dose viability for 9 screens from the public PharmacoDB GraphQL API, written to `ext/pdb/` |
| 23 | `e1_multiscreen_fit.py [cal\|raw]` | profile-likelihood refit of 1.73M curves, written to `e1_fits.parquet` (cal = primary) |
| 24 | `e2_crosslab.py`, `e2b_neither_stratum.py`, `e14_rescue_viabref.py` | cross-lab replication, transport, higher-dose rescue |
| 25 | `e4_ccle_capping.py` | capping null on CCLE's own release (download `CCLE_NP24.2009_Drug_data_2015.02.24.csv` from data.broadinstitute.org/ccle_legacy_data) and on GDSC2 |
| 26 | `e5_genotype_censoring.py`, `e5b_lineage_adjusted.py`, `e6_growth_rate.py` | genotype within lineage; growth rate (gCSI GR release) |
| 27 | `e7_metric_decomposition.py`, `e8_multitask_net.py` (GPU venv), `e11_general_sensitivity.py`, `drug_smiles.py` | what models learn |
| 28 | `e10_targets.py`, `e12_coverage.py`, `e13_imported_information.py`, `e13b_biomarkers_gs.py` | targets, calibration, imported general sensitivity |
| 29 | `p5_liston.py` | P5 on Liston and Davis 2017 Cmax (article HTML saved as `ext/liston_ccr2017.html`) |
| 30 | `paper_figures.py fig1 ... fig6` | manuscript figures, written to `figures/paper/` |
| 31 | `verify_extension.py` | recomputes the 31 extension numbers in the manuscript (31/31) |

For the GPU environment, run `uv venv .venv-gpu` in data/work, then
`uv pip install torch --index-url https://download.pytorch.org/whl/cu128`, and install pandas,
pyarrow, scipy, scikit-learn and rdkit.

## Pre-submission pass, 2026-11-19

| # | Script | Output |
|---|---|---|
| 32 | `primary_workspace.py` | `data/work_primary/` with the primary (Hill-sigma) states; rerun `p3.py`, `p3b.py`, `models_strong.py`, `e7_metric_decomposition.py`, `e8_multitask_net.py` there (outputs copied back to data/work; linear-sigma versions kept as `*_linear.*`) |
| 33 | `e17_prep.py` | `e17_inputs.npz` (E7's pairs and folds, 735 GDSC genomic features from GraphDRP's repo in `ext/graphdrp/`, drug graphs) |
| 34 | `e17_modal.py` | GraphDRP, tCNNS and DeepCDR on Modal: `modal run tools/e17_modal.py` from a directory holding `e17_inputs.npz`; predictions are written to the volume `drb-e17` and fetched into `data/work/e17_preds/`. On a local GPU: `python e17_modal.py local <model> <split> <fold> [tag] [seed_offset]` |
| 35 | `e17_evaluate.py [primary\|linear]` | `e17_results_*.csv`, `e17_perdrug_*.csv`, outcomes of the pre-registered predictions |
| 36 | `e18_uncertainty.py`, `e19_threshold.py sigma_hill.npy` | drug-clustered CIs; threshold sweep (heavy CPU) |
| 37 | `release_v2.py`, `join_gdsc.py` | release v2 in `data/` (Liston Cmax) and `data/public/` (derived columns only) |
| 38 | `verify_manuscript.py` | recomputes every number in the manuscript (needs `--with openpyxl`; `--no-raw` skips the raw-well scan) |

## Robustness pass, 2026-11-20 (pre-registered in docs/13, E20-E23)

| # | Script | Output |
|---|---|---|
| 39 | `e20_fixed_plateau.py sigma_hill.npy`, then `e20b_posthoc.py` | free plateau against full kill (E_inf = 0) on every GDSC2 curve: `e20_fixed_plateau.csv`, `e20_crosstab.csv`, `e20_per_curve.parquet`; post hoc split in `e20b_posthoc.csv` |
| 40 | `e21_replicate_calibration.py` | plate-by-plate fits of 53,262 replicated pairs, real and simulated: `e21_calibration.csv`, `e21_pairs.parquet`, `e21_z_{real,sim}.npz` |
| 41 | `e21b_sigma_inflation.py write`, `hillfit.py sigma_hill_x.npy hillfit_hs_x.parquet`, `e21b_sigma_inflation.py report` | unidentified share with the noise model widened by E21's factor: `e21b_sigma_inflation.csv` |
| 42 | in `data/work_gdsc1/`: `GDSC_RAW=../work/GDSC1_raw.csv.zip normalize.py`, `hillfit.py linear hillfit.parquet`, `sigmacheck.py`, `hillfit.py sigma_hill.npy hillfit_hs.parquet` | GDSC1 rebuilt from raw wells with the GDSC2 pipeline |
| 43 | `e22_decomposition_screens.py` (needs openpyxl) | E7's decomposition on GDSC1 and CTRPv2: `e22_decomposition.csv`, `e22_pairs_*.parquet`, `e22_pred_*.npy` |
| 44 | `e17_evaluate.py primary` (run again; it now also writes `e17_allpreds_primary.npz`), then `e23_censored_concordance.py` | censored within-drug concordance for every saved prediction: `e23_concordance.csv`, `e23_perdrug.csv` |
| 45 | `paper_figures.py figS1` | Supplementary Fig. 1 (robustness) |
| 46 | `ic50id/` package: `DRB_WORK=../data/work pytest ic50id/tests` | classifier and concordance score; reproduces the released states (99.999%) |
