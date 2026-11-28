# ic50id

`ic50id` classifies each dose-response curve by whether its data identify an IC50, and scores
drug-response predictions without assigning values to curves that do not.

```python
from ic50id import identify, censored_concordance, chi2_per_df

r = identify(conc_list, viability_list)    # one array of doses and one of viabilities per curve
r["state"]                                  # "identified", "unidentified" or "lower_bound"
r["ic50_log10_lo"], r["ic50_log10_hi"]      # 95% profile-likelihood interval (identified only)
chi2_per_df(r)                              # close to 1 if the noise model fits the screen
```

## Model

v(c) = E_inf + (1 - E_inf) / (1 + (c / EC50)^h), with a free lower plateau E_inf in [0, 1], fitted by
weighted least squares on an EC50 x h grid with E_inf solved exactly. The noise model is
heteroscedastic (the SD of one viability measurement as a function of viability), and the default is
the one estimated for GDSC2 from Hill-fit residuals. A curve is identified when the best fit that
never reaches 50% viability is rejected (likelihood-ratio threshold 3.84) and the interval on the
absolute IC50 is bounded.

Call `identify` on a whole screen at once: the grid spans three decades below and four above the
input's dose range. For a different screen, check `chi2_per_df`. If it is far from 1, estimate that
screen's own noise model or scale `sigma` by its square root.

## Known limitations

On GDSC2 plate replicates the intervals are about 1.5 times too narrow for plate-to-plate variation,
because the noise model is per well and contains no plate effect. Intervals are also resolved only
to the grid step (0.19 log10 on GDSC2's range).

## Scoring predictions

`censored_concordance(drug, identified, ic50_log10, top_dose_log10, prediction)` is a within-drug
concordance index. Two identified curves are ordered by IC50. An identified and an unidentified curve
are ordered, with the unidentified curve taken as more resistant, when the identified IC50 lies
inside the other curve's tested range. Two unidentified curves are not compared. A prediction that
uses only the drug scores 0.5. The function returns the median over drugs and the per-drug values
with their two components.

## Tests

`pytest tests/`. The reproduction test needs `DRB_WORK` set to the project's `data/work` directory;
on GDSC2 it reproduces the released states.
