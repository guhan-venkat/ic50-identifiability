import numpy as np

from ic50id import censored_concordance, identify

DOSES = np.logspace(-3, 1, 7)          # 7 doses, 1 nM to 10 uM


def hill(c, ec50, h, einf):
    return einf + (1 - einf) / (1 + (c / ec50) ** h)


def test_complete_curve_is_identified_and_covers_truth():
    rng = np.random.default_rng(0)
    truth = np.log10(0.1)                                # einf = 0, so IC50 = EC50 = 0.1 uM
    v = [hill(DOSES, 0.1, 1.0, 0.0) + rng.normal(0, 0.03, DOSES.size) for _ in range(50)]
    r = identify([DOSES] * 50, v, conc_range=(1e-5, 2000))
    assert (r["state"] == "identified").mean() > 0.9
    ok = r["state"] == "identified"
    cover = (r["ic50_log10_lo"][ok] - r["grid_step"] <= truth) & (truth <= r["ic50_log10_hi"][ok] + r["grid_step"])
    assert cover.mean() > 0.85


def test_flat_and_incomplete_curves_are_unidentified():
    rng = np.random.default_rng(1)
    flat = [1.0 + rng.normal(0, 0.05, DOSES.size) for _ in range(20)]
    partial = [hill(DOSES, 30.0, 1.0, 0.0) + rng.normal(0, 0.05, DOSES.size) for _ in range(20)]  # reaches ~0.75
    r = identify([DOSES] * 40, flat + partial, conc_range=(1e-5, 2000))
    assert (r["state"] == "unidentified").mean() > 0.9


def test_concordance_properties():
    rng = np.random.default_rng(2)
    n = 200
    idn = rng.random(n) < 0.4
    ic50 = np.where(idn, rng.uniform(-2, 0.5, n), np.nan)
    top = np.full(n, 1.0)
    truth_score = np.where(idn, ic50, 5.0)              # unidentified = most resistant
    drug = np.zeros(n, int)
    med, per = censored_concordance(drug, idn, ic50, top, truth_score)
    assert abs(med - 1.0) < 1e-12
    med0, _ = censored_concordance(drug, idn, ic50, top, np.zeros(n))
    assert abs(med0 - 0.5) < 1e-12
    medr, _ = censored_concordance(drug, idn, ic50, top, -truth_score)
    assert abs(medr) < 1e-12
