"""Two reusable outputs for the field.

(1) EVALUATION PROTOCOL — score a drug-response model the way the data support:
    report potency skill only on curves that establish an IC50, detection skill on the
    binary label, and the INFLATION between the two. A single aggregate Spearman against
    LN_IC50 mixes the two and overstates potency prediction by up to +0.157 (docs/04 Section 7).

(2) SCREENING-DESIGN TABLE — for approved drugs, the fold-increase in maximum screened
    concentration needed to reach the drug's own clinical Cmax. Fully supported by the data
    (it uses only the screen's concentration grid and published PK), and directly actionable.
"""
import numpy as np
import pandas as pd
from scipy import stats as st


def evaluate(pred, truth_log_ic50, identified, name="model"):
    """The protocol. pred: higher = more sensitive predicted."""
    identified = np.asarray(identified).astype(bool)
    pred = np.asarray(pred, float)
    out = {}
    if identified.sum() >= 20:
        out["potency_spearman_identified"] = st.spearmanr(
            pred[identified], -np.asarray(truth_log_ic50, float)[identified]).statistic
    else:
        out["potency_spearman_identified"] = np.nan
    from sklearn.metrics import roc_auc_score
    out["detection_auroc"] = (roc_auc_score(identified, pred)
                              if 0 < identified.sum() < len(identified) else np.nan)
    allrank = st.spearmanr(pred, -np.asarray(truth_log_ic50, float)).statistic
    out["naive_spearman_all_pairs"] = allrank
    out["inflation"] = allrank - out["potency_spearman_identified"]
    out["frac_identified"] = identified.mean()
    out["n"] = len(pred)
    return pd.Series(out, name=name)


if __name__ == "__main__":
    R = pd.read_parquet("GDSC2_rescored.parquet")

    print("=" * 84)
    print("(2) SCREENING-DESIGN TABLE — approved drugs not screened to their clinical Cmax")
    print("=" * 84)
    ap = R[R.cmax_uM.notna()].copy()
    g = (ap.groupby("DRUG_NAME")
           .agg(n=("state", "size"),
                pct_usable=("ic50_is_concentration", lambda s: 100 * s.mean()),
                max_conc=("max_conc_uM", "median"), cmax=("cmax_uM", "first"),
                med_emax=("emax_obs", "median"))
           .assign(fold_short=lambda d: d.cmax / d.max_conc))
    need = g[g.fold_short > 1].sort_values("fold_short", ascending=False)
    print(f"  {len(need)} of {len(g)} approved drugs are screened below their clinical Cmax.\n")
    print(f"  {'drug':<20}{'max tested':>12}{'Cmax uM':>10}{'fold short':>12}"
          f"{'% usable':>10}{'med Emax':>10}")
    for k, r in need.iterrows():
        print(f"  {k[:19]:<20}{r.max_conc:>12.4g}{r.cmax:>10.3g}{r.fold_short:>12.1f}"
              f"{r.pct_usable:>10.1f}{r.med_emax:>10.3f}")
    print(f"\n  Raising the top concentration to at least Cmax is a concrete design change.")
    print(f"  For the drugs above with high median Emax the screen already sees full killing,")
    print(f"  so the shortfall is harmless; the ones that matter are those with LOW Emax AND")
    print(f"  low usable fraction — the screen is blind precisely where the question is open.")
    crit = need[(need.pct_usable < 5) & (need.med_emax < 0.5)]
    print(f"\n  CRITICAL (below Cmax, <5% usable, median Emax <0.5): {len(crit)}")
    for k, r in crit.iterrows():
        print(f"    {k:<20} would need {r.fold_short:>5.1f}x higher top concentration")

    print("\n" + "=" * 84)
    print("(1) EVALUATION PROTOCOL — worked example on GDSC's own AUC as a 'model'")
    print("=" * 84)
    rows = []
    for d, s in R.groupby("DRUG_NAME"):
        if len(s) < 250 or not (30 <= s.ic50_is_concentration.sum() <= len(s) - 30):
            continue
        mid = 0.5 * (s.ic50_log10_lo + s.ic50_log10_hi)
        truth = mid.fillna(np.log10(s.max_conc_uM) + 1.0)
        rows.append(evaluate(s.auc_response.to_numpy(), truth.to_numpy(),
                             s.ic50_is_concentration.to_numpy(), d))
    E = pd.DataFrame(rows)
    print(f"  drugs: {len(E)}")
    print(f"  naive Spearman over all pairs        median {E.naive_spearman_all_pairs.median():.3f}")
    print(f"  potency Spearman, identified only    median {E.potency_spearman_identified.median():.3f}")
    print(f"  detection AUROC                      median {E.detection_auroc.median():.3f}")
    print(f"  INFLATION (naive - honest)           median {E.inflation.median():+.3f}")
    print("\n  A single aggregate number hides that split. The protocol reports all four.")
    E.to_csv("protocol_example.csv")
    need.to_csv("screening_design.csv")
    print("\nwrote protocol_example.csv, screening_design.csv")
