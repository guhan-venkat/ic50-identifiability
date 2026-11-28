# Pipeline — run order

Everything here runs on open data with no login, no DUA, and no institutional affiliation.
Python via `uv run --with pandas --with numpy --with pyarrow --with scipy --with scikit-learn
--with openpyxl --with matplotlib`.

## Inputs to fetch first

| file | source | size |
|---|---|---|
| `GDSC2.xlsx` | `cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC2_fitted_dose_response_27Oct23.xlsx` | 21 MB |
| `GDSC2_raw.csv.zip` | `.../GDSC2_public_raw_data_27Oct23.csv.zip` | 123 MB |
| `GDSC1.xlsx` | `.../GDSC1_fitted_dose_response_27Oct23.xlsx` | 29 MB |
| `GDSC1_raw.csv.zip` | `.../GDSC1_public_raw_data_27Oct23.csv.zip` | 66 MB |
| `model_list.csv.gz`, `mutations.csv.gz`, `rnaseq.csv.gz` | `cog.sanger.ac.uk/cmp/download/...` | 0.1 MB / 309 MB / 1.17 GB |

**Do not use the DepMap portal API** — it is behind a Cloudflare challenge and is not usable
headlessly. Cell Model Passports is the features route.

## Order

| # | script | what it produces | notes |
|---|---|---|---|
| 1 | `extrap.py` | the 71.8% headline from the fitted file | no raw data needed |
| 2 | `normalize.py` | `curves.parquet` — 3.3M normalised drug wells, 242,190 curves | **GDSC2 uses `NC-1`; GDSC1 uses `NC-0`.** A GDSC2-only pipeline silently yields zero curves on GDSC1 |
| 3 | `p1.py` | `p1_joined.parquet` — P1, model-free censoring vs the fitted flag | |
| 4 | `decompose.py` → `decompose2.py` → `decompose3.py` | the FLAT/DECLINING split, then its own refutation | kept to show the threshold approach was discarded, not tuned |
| 5 | `hillfit.py` | `hillfit.parquet` — profile-likelihood IC50 intervals | `hillfit.py sigma_hill.npy hillfit_hs.parquet` for the Hill-σ variant (primary) |
| 6 | `sigmacheck.py`, `sensitivity.py` | σ calibration (χ²/df = 1.047) and the σ-model sweep | |
| 7 | `classify.py` | `classified.parquet` — POINT / LOWER / UNINFORMATIVE + the r = 0.977 control | |
| 8 | `features.py`, `expr.py` | `features.parquet`, `expr_pcs.parquet` | expr.py streams 78.8M rows |
| 9 | `p2fast.py` | P2 — censoring depends on cancer type | `p2.py` is the slower independent cross-check |
| 10 | `p3.py`, `p3b.py` | P3 with and without expression | |
| 11 | `p4.py` → `p4b.py` → `curecheck.py` → `sigmafloor.py` → `cure_em.py` → `p4d.py` | the four-arm model comparison and two self-corrections on the CURE arm | `p4c.py` = circularity check + held-out drugs |
| 12 | `release.py` | **`GDSC2_rescored.csv.gz`** — the deliverable | |
| 13 | `indications.py`, `p5.py` | P5, clinical Cmax comparison | |
| 14 | `cmax_fda.py` | FDA-label Cmax validation | **narrow, field-restricted search only** — the broad fallback is contaminated (matches other drugs' labels) |
| 15 | `replicate.py`, `ceiling.py`, `within_rep.py`, `rep_ic50.py` | GDSC1 external validation and the reliability ceilings | `rep_ic50.py` refits 231,587 replicate instances |
| 16 | `biomarker.py`, `biomarker2.py`, `measure_disagree.py` | 33,727 drug × gene association tests under four measures | |
| 17 | `convention.py` → `cap_pathology.py` → `cap_ranktest.py` → `cap_recovery_rank.py` → `cap_recovery_rank2.py` → `cap_attenuation.py` | GDSC extrapolation vs CCLE capping | the `rank2` step corrects a median-based direction estimator that made capping look far worse than it is |
| 18 | `fixedconc.py` → `fixedconc_genomewide.py` → `perdrug_ref.py` → `fixedconc_cross.py` → `viab_at_cmax.py` | the constructive proposal | `fixedconc_genomewide.py` is what withdrew the VIAB@1 µM recommendation |
| 19 | `models_strong.py` | ridge vs gradient boosting vs MLP against the reliability ceiling | |
| 20 | `protocol.py`, `blast_radius.py`, `figures.py`, `figures2.py` | evaluation protocol, literature scope, figures | |

## Two traps worth repeating

1. **Negative-control tags differ between screens** (`NC-1` vs `NC-0`). Step 2.
2. **Never rank response measures on the 15 canonical associations.** Two conclusions drawn that
   way were flatly wrong genome-wide — capping (step 17) and VIAB@1 µM (step 18). Use the canonical
   set to check *direction* and catch gross errors only.

## Compute

Everything runs on a laptop. The slowest steps are `expr.py` (~10 min), `rep_ic50.py`
(231,587 curve fits), and `models_strong.py` (MLP across ~230 drugs × 5 folds). The full data
footprint is about 1.6 GB of inputs and 68 MB of outputs.

## Extension (docs/13-15) and manuscript, 2026-09-23/24

| # | script | what it produces |
|---|---|---|
| 21 | `drivers.py` | rebuilds `drivers.parquet` from Cell Model Passports (`cancer_driver` flag); matches exactly |
| 22 | `fetch_pharmacodb.py` | per-dose viability for 9 screens from the public PharmacoDB GraphQL API → `ext/pdb/` |
| 23 | `e1_multiscreen_fit.py [cal\|raw]` | profile-likelihood refit of 1.73M curves → `e1_fits.parquet` (cal = primary) |
| 24 | `e2_crosslab.py`, `e2b_neither_stratum.py`, `e14_rescue_viabref.py` | cross-lab replication, transport, higher-dose rescue |
| 25 | `e4_ccle_capping.py` | capping null on CCLE's own release (download `CCLE_NP24.2009_Drug_data_2015.02.24.csv` from data.broadinstitute.org/ccle_legacy_data) and GDSC2 |
| 26 | `e5_genotype_censoring.py`, `e5b_lineage_adjusted.py`, `e6_growth_rate.py` | genotype within lineage; growth rate (gCSI GR release) |
| 27 | `e7_metric_decomposition.py`, `e8_multitask_net.py` (GPU venv), `e11_general_sensitivity.py`, `drug_smiles.py` | what models learn |
| 28 | `e10_targets.py`, `e12_coverage.py`, `e13_imported_information.py`, `e13b_biomarkers_gs.py` | targets, calibration, imported general sensitivity |
| 29 | `p5_liston.py` | P5 on Liston & Davis 2017 Cmax (article HTML saved as `ext/liston_ccr2017.html`) |
| 30 | `paper_figures.py fig1 ... fig6` | manuscript figures → `figures/paper/` |
| 31 | `verify_extension.py` | recomputes the 31 extension numbers in the manuscript (31/31) |

GPU environment: `uv venv .venv-gpu` in data/work, then
`uv pip install torch --index-url https://download.pytorch.org/whl/cu128` and pandas, pyarrow,
scipy, scikit-learn, rdkit.

## Pre-submission pass, 2026-11-19

| # | script | what it produces |
|---|---|---|
| 32 | `primary_workspace.py` | `data/work_primary/` with the primary (Hill-sigma) states; rerun `p3.py`, `p3b.py`, `models_strong.py`, `e7_metric_decomposition.py`, `e8_multitask_net.py` there (outputs copied back to data/work; linear-sigma versions kept as `*_linear.*`) |
| 33 | `e17_prep.py` | `e17_inputs.npz` (E7's pairs and folds, 735 GDSC genomic features from GraphDRP's repo in `ext/graphdrp/`, drug graphs) |
| 34 | `e17_modal.py` | GraphDRP, tCNNS, DeepCDR on Modal: `modal run tools/e17_modal.py` from a directory holding `e17_inputs.npz`; predictions on volume `drb-e17` -> `data/work/e17_preds/`. Local GPU: `python e17_modal.py local <model> <split> <fold> [tag] [seed_offset]` |
| 35 | `e17_evaluate.py [primary\|linear]` | `e17_results_*.csv`, `e17_perdrug_*.csv`, pre-registered verdicts |
| 36 | `e18_uncertainty.py`, `e19_threshold.py sigma_hill.npy` | drug-clustered CIs; threshold sweep (heavy CPU) |
| 37 | `release_v2.py`, `join_gdsc.py` | release v2 in `data/` (Liston Cmax) and `data/public/` (derived columns only) |
| 38 | `verify_manuscript.py` | every number in the manuscript (needs `--with openpyxl`; `--no-raw` skips the raw-well scan) |

## Robustness pass, 2026-11-20 (pre-registered in docs/13, E20-E23)

| # | script | what it produces |
|---|---|---|
| 39 | `e20_fixed_plateau.py sigma_hill.npy`, then `e20b_posthoc.py` | free plateau vs full kill (E_inf = 0) on every GDSC2 curve: `e20_fixed_plateau.csv`, `e20_crosstab.csv`, `e20_per_curve.parquet`; post hoc split `e20b_posthoc.csv` |
| 40 | `e21_replicate_calibration.py` | plate-by-plate fits of 53,262 replicated pairs, real vs simulated: `e21_calibration.csv`, `e21_pairs.parquet`, `e21_z_{real,sim}.npz` |
| 41 | `e21b_sigma_inflation.py write`, `hillfit.py sigma_hill_x.npy hillfit_hs_x.parquet`, `e21b_sigma_inflation.py report` | unidentified share with the noise model widened by E21's factor: `e21b_sigma_inflation.csv` |
| 42 | in `data/work_gdsc1/`: `GDSC_RAW=../work/GDSC1_raw.csv.zip normalize.py`, `hillfit.py linear hillfit.parquet`, `sigmacheck.py`, `hillfit.py sigma_hill.npy hillfit_hs.parquet` | GDSC1 rebuilt from raw wells with the GDSC2 pipeline |
| 43 | `e22_decomposition_screens.py` (needs openpyxl) | E7's decomposition on GDSC1 and CTRPv2: `e22_decomposition.csv`, `e22_pairs_*.parquet`, `e22_pred_*.npy` |
| 44 | `e17_evaluate.py primary` (again; now also writes `e17_allpreds_primary.npz`), then `e23_censored_concordance.py` | censored within-drug concordance for every saved prediction: `e23_concordance.csv`, `e23_perdrug.csv` |
| 45 | `paper_figures.py figS1` | Supplementary Fig. 1 (robustness) |
| 46 | `ic50id/` package: `DRB_WORK=../data/work pytest ic50id/tests` | classifier + concordance score; reproduces the released states (99.999%) |
