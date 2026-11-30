# IC50 identifiability in public cancer drug screens

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24638500.svg)](https://doi.org/10.5281/zenodo.24638500)

Code and data for a curve-level analysis of whether the dose-response data in public cancer cell-line
screens identify the IC50 values published for them.

Guhan Venkat. Manuscript in preparation.

## Summary

Cell-line drug screens summarize each dose-response curve by an IC50, and these values are widely
used for pharmacogenomic biomarker discovery and as training targets for drug-response models. I
applied profile likelihood under a Hill model with a free lower plateau to 1,726,445 curves from nine
public screens run by six laboratories. For 54.0% of the curves (31% to 74% by screen, and 37% to 73%
for the same 22 drugs), the data are compatible with no IC50 existing. In GDSC2, rebuilt from 15,069,449 raw well measurements, the share
is 77.6% of 240,324 curves. A curve that never crosses 50% viability cannot bound the IC50 even from
below under this model, yet GDSC2 publishes a finite IC50 for each of these curves.

The published values for unidentified curves rank cell lines similarly to bounded response measures
(Spearman 0.87 to 0.89), but they are not concentrations. Within a drug, on unidentified curves,
GDSC's published IC50 correlates at 0.569 with the cell line's sensitivity to unrelated drugs,
compared with 0.221 for an extrapolation fitted to the curve alone, which is consistent with GDSC's
multilevel model sharing information across the drugs tested on a line.

## Main results

| Analysis | Result |
|---|---|
| Model evaluation | A predictor that uses only the drug reaches pooled r = 0.844. Gradient boosting reaches 0.927; 82.9% of its explained variance is drug identity and 0.9% is potency on identified curves. |
| Published architectures (GraphDRP, tCNNS, DeepCDR), retrained on the same folds | Pooled r of 0.926 to 0.937 on random pairs. On held-out cell lines, within-drug potency ranking of 0.11 to 0.25, below per-drug ridge regression (0.35). |
| Biomarker tests with capped IC50s (the CCLE convention) | Welch's t-test false-positive rate of 18.4% on CCLE data and 12.5% on PRISM curves. Rank tests stay near nominal. |
| Biomarker tests that exclude missing IC50s | False positives stay near nominal, but 64% of sensitivity markers are recovered against 33% of resistance markers. |
| Adjustment for general drug sensitivity | Associations of the extrapolated IC50 fall from 766 to 265, and the effect size of every canonical association grows. |
| Comparison with clinical exposure (53 approved drugs) | The published IC50 exceeds the peak plasma concentration for 84.0% of unidentified curves and 25.1% of identified ones. |
| Alternative training target | Viability at a per-drug reference concentration (VIAB@REF) trains per-drug ridge models that rank potency slightly better than the published IC50 (0.351 against 0.343). |

## Validation

- With the lower plateau fixed at zero, as in GDSC's own model, 21.7% of curves bound the IC50
  within the tested range, compared with 22.4% identified with a free plateau.
- In simulation, curves with a true IC50 inside the tested range were classified as identified 89.2%
  of the time, and curves with no IC50 0.8% of the time.
- On GDSC2 plate replicates, the profile-likelihood intervals are about 1.5 times narrower than
  plate-to-plate variation requires. Widening the noise model by that factor raises the unidentified
  share to 80.0%.
- Predictions were written down before each analysis (`docs/01`, `docs/13`). Outcomes, including
  failed predictions and claims later withdrawn, are reported in `docs/09` (section 4), `docs/14`
  and `docs/15`.

## Repository contents

```
data/      re-scored GDSC2 table (derived columns only) and its documentation
docs/      research record: docs/01-12 in chronological order, docs/13 the extension
           pre-registration, docs/14 its results, docs/15 the final synthesis
figures/   manuscript figures (PDF and PNG)
ic50id/    the identifiability classifier and censored concordance index as a Python package
tools/     analysis scripts, RUNBOOK.md (run order and data sources) and verification scripts
```

## Re-scored GDSC2 table

`data/GDSC2_rescored_public.csv.gz` has 240,324 rows, one per cell line and drug curve in GDSC2
release 8.5. The column `ic50_is_concentration` is True only when the curve identifies an IC50 (22.4%
of rows). The column definitions and usage notes are in [`data/README.md`](data/README.md).

GDSC's published IC50 and AUC are not included, because the GDSC terms of use do not grant
redistribution. `tools/join_gdsc.py` adds them from a local copy of the GDSC2 fitted dose-response
file:

```bash
python tools/join_gdsc.py data/GDSC2_rescored_public.csv.gz GDSC2_fitted_dose_response_27Oct23.xlsx GDSC2_rescored.csv.gz
```

```python
import pandas as pd
R = pd.read_csv("data/GDSC2_rescored_public.csv.gz")
identified = R[R.ic50_is_concentration]    # use with the ic50_log10_lo and ic50_log10_hi interval
```

## The ic50id package

`ic50id` is a NumPy implementation of the classifier and of a censored within-drug concordance index,
which scores predictions without assigning values to unidentified curves. On GDSC2 it reproduces the
released states for 99.999% of curves.

```bash
pip install ./ic50id
```

```python
from ic50id import identify, censored_concordance
r = identify(conc_list, viability_list)    # one array of doses and one of viabilities per curve
r["state"]                                  # "identified", "unidentified" or "lower_bound"
```

The model, noise model and known limitations are described in [`ic50id/README.md`](ic50id/README.md).

## Reproducing the analysis

All inputs are public and require no login: GDSC release 8.5 and Cell Model Passports (Wellcome
Sanger Institute), PharmacoDB, the CCLE 2015 release, the gCSI growth-rate release, and Liston and
Davis (2017) for clinical exposure. `tools/RUNBOOK.md` lists the download links and the order in
which to run the scripts. The scripts write intermediate files to `data/work/` (about 2 GB, not
included because most of it is GDSC data).

`tools/verify_claims.py`, `tools/verify_extension.py` and `tools/verify_manuscript.py` recompute each
reported number from these outputs and print one check per number:

```bash
cd data/work
uv run --with pandas --with numpy --with pyarrow --with scipy --with scikit-learn \
       --with openpyxl --with matplotlib python ../../tools/verify_claims.py
```

## Related work

The extrapolation and capping conventions were described by Pozdeyev et al. (Oncotarget 2016), the
uncertainty of IC50s beyond the highest tested dose by Wang et al. (eLife 2020), the weak practical
identifiability of the IC50 in simulated treatment data by Kuehle Genannt Botmann and Dobrovolny
(Frontiers in Applied Mathematics and Statistics 2025), unsupported potency estimates from
incomplete curves by Labelle et al. (Bioinformatics Advances 2026), the role of insensitive cell
lines in disagreement between screens by Bouhaddou et al. (Nature 2016), general drug sensitivity as
a confounder by Geeleher et al. (Genome Biology 2016), separate models for drugs of broad and of
targeted effect by Ploenzke and Irizarry (Biostatistics 2023), and the dominance of drug identity in
model evaluation by Ovchinnikova et al. (2024), Branson et al. (2025), Codicè et al. (2025), Bernett
et al. (2026), Herbert et al. (2026) and Heo (2026). This work adds a curve-level classification
across nine screens, a calibration of that classification, an account of where the ordinal
information in extrapolated values comes from, and measurements of the effect on each downstream
use.

## License

Code in `tools/` and `ic50id/` is released under the MIT License (see `LICENSE`). The derived data in
`data/`, the documents in `docs/` and the figures are released under CC BY 4.0. Source data remain
under their providers' terms: GDSC and Cell Model Passports under the Sanger data usage policy (cite
Yang et al. 2013 and Iorio et al. 2016 when using GDSC values), and the PharmacoDB screens under
their own licenses.

## Citation

Venkat G. IC50 identifiability in public cancer drug screens: code and re-scored GDSC2 benchmark,
version 1.0.1. Zenodo; 2026. https://doi.org/10.5281/zenodo.24638500

This DOI refers to all versions and resolves to the latest. Citation metadata is also in
`CITATION.cff`.

## Contact

Guhan Venkat. Questions and corrections are welcome as GitHub issues.
