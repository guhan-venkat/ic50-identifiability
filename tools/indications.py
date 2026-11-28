"""P5 clinical anchor — map GDSC2 drugs to ChEMBL drug indications and clinical phase.

ChEMBL REST:
  /molecule/search?q=<name>      -> molecule_chembl_id, max_phase
  /drug_indication?molecule_chembl_id=<id> -> efo_term, max_phase_for_ind
Cached to disk; the network is the slow part, not the compute.
"""
import json
import time
import urllib.parse
import urllib.request

import pandas as pd

BASE = "https://www.ebi.ac.uk/chembl/api/data"


def get(url, tries=3):
    for k in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=45) as r:
                return json.loads(r.read().decode())
        except Exception:
            if k == tries - 1:
                return None
            time.sleep(1.5 * (k + 1))
    return None


cls = pd.read_parquet("classified.parquet")
drugs = sorted(cls["DRUG_NAME"].dropna().unique())
print(f"GDSC2 drugs: {len(drugs)}")

rows = []
for i, d in enumerate(drugs):
    q = urllib.parse.quote(str(d))
    j = get(f"{BASE}/molecule/search?q={q}&format=json&limit=3")
    mol, mx, pref = None, None, None
    if j and j.get("molecules"):
        m = j["molecules"][0]
        mol = m.get("molecule_chembl_id")
        mx = m.get("max_phase")
        pref = m.get("pref_name")
    inds = []
    if mol:
        k = get(f"{BASE}/drug_indication?molecule_chembl_id={mol}&format=json&limit=200")
        if k:
            for it in k.get("drug_indications", []):
                inds.append((it.get("efo_term"), it.get("max_phase_for_ind")))
    rows.append(dict(DRUG_NAME=d, chembl_id=mol, pref_name=pref, max_phase=mx,
                     n_indications=len(inds),
                     indications=json.dumps(inds[:60])))
    if (i + 1) % 20 == 0:
        print(f"  {i+1}/{len(drugs)}", end="\r")

df = pd.DataFrame(rows)
df.to_csv("drug_indications.csv", index=False)
print()
print(f"matched in ChEMBL: {df.chembl_id.notna().sum()} / {len(df)}")
mp = pd.to_numeric(df.max_phase, errors="coerce")
print(f"max_phase distribution: {mp.value_counts(dropna=False).sort_index().to_dict()}")
print(f"approved (phase 4): {int((mp == 4).sum())}")
print(f"with >=1 indication: {int((df.n_indications > 0).sum())}")
print("wrote drug_indications.csv")
