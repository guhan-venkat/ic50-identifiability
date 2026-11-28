"""Reproduce the released GDSC2 states (needs the project's data/work; skipped otherwise).

  DRB_WORK=/path/to/ic50-identifiability/data/work pytest tests/test_reproduce.py
"""
import os

import numpy as np
import pytest

from ic50id import identify

WORK = os.environ.get("DRB_WORK", "")


@pytest.mark.skipif(not os.path.exists(os.path.join(WORK, "curves.parquet")), reason="set DRB_WORK to data/work")
def test_reproduces_released_gdsc2_states():
    import pandas as pd
    cur = pd.read_parquet(os.path.join(WORK, "curves.parquet")).sort_values(["SANGER_MODEL_ID", "DRUG_ID", "CONC"])
    g = cur.groupby(["SANGER_MODEL_ID", "DRUG_ID"], observed=True, sort=True)
    keys = g.size().reset_index()[["SANGER_MODEL_ID", "DRUG_ID"]]
    conc = [x.to_numpy() for _, x in g["CONC"]]
    viab = [x.to_numpy() for _, x in g["viab"]]
    r = identify(conc, viab)
    rel = pd.read_parquet(os.path.join(WORK, "GDSC2_rescored.parquet"), columns=["SANGER_MODEL_ID", "DRUG_ID", "state"])
    m = keys.assign(mine=r["state"]).merge(rel, on=["SANGER_MODEL_ID", "DRUG_ID"])
    mine = np.where(m.mine == "identified", "POINT", np.where(m.mine == "lower_bound", "LOWER", "UNINFORMATIVE"))
    agree = (mine == m.state.to_numpy()).mean()
    print(f"agreement with released states: {agree:.5f} over {len(m):,} curves")
    assert agree > 0.999
