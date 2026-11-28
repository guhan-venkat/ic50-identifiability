"""E20 post hoc (not pre-registered; labelled as such in docs/14): why E20c failed.

E20c predicted that the upper end of the full-kill interval of an unidentified curve is set by the
slope floor (median shift > 1 log10 from h >= 0.3 to h >= 1.0). The median shift was 0.0. This
splits those curves by whether the data give any upper limit on the grid. Run from data/work/.
"""
import numpy as np
import pandas as pd

o = pd.read_parquet("e20_per_curve.parquet")
u = o[(o.primary_state != "POINT") & o.fk_group_03.isin(["straddling", "above range"])]
none03, none10 = u.fk_hi_at_grid_top_03, u.fk_hi_at_grid_top_10
b = u[~none03 & ~none10]
rows = [("censored unidentified curves", len(u)),
        ("no upper limit on the grid, h >= 0.3", none03.mean()),
        ("no upper limit on the grid, h >= 1.0", none10.mean()),
        ("no upper limit under either floor", (none03 & none10).mean()),
        ("bounded under both floors: share", len(b) / len(u)),
        ("bounded under both: median upper end above top dose, h >= 0.3", float(np.median(b.fk_hi_03 - b.ltop))),
        ("bounded under both: median upper end above top dose, h >= 1.0", float(np.median(b.fk_hi_10 - b.ltop))),
        ("bounded under both: median shift (h >= 0.3 minus h >= 1.0)", float(np.median(b.fk_hi_03 - b.fk_hi_10))),
        ("bounded under both: share with shift > 1 log10", float(((b.fk_hi_03 - b.fk_hi_10) > 1).mean()))]
R = pd.DataFrame(rows, columns=["statistic", "value"])
print(R.to_string(index=False))
R.to_csv("e20b_posthoc.csv", index=False)
