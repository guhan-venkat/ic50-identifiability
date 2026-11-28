"""Canonical SMILES for every GDSC2 drug, for the structure-aware network in E8.

Route: GDSC2 drug name -> PharmacoDB compound (normalised name) -> PubChem CID -> PubChem SMILES.
Drugs that do not match by name are looked up by name in PubChem directly. Anything still
unresolved (in-house GDSC codes such as 'CDK9_5576') is reported and gets no fingerprint.
Run from data/work/. Writes drug_smiles.csv.
"""
import json
import os
import re
import time
import urllib.parse
import urllib.request

import pandas as pd

norm = lambda s: re.sub(r"[^A-Z0-9]", "", str(s).upper())
a = pd.DataFrame([{"pdb_name": c["name"], "pubchem": (c["annotation"] or {}).get("pubchem")}
                  for c in json.load(open("ext/compounds_annot.json"))["data"]["compounds"]])
a = a.dropna(subset=["pubchem"])
a["k"] = a.pdb_name.map(norm)
a = a.drop_duplicates("k")

g = pd.read_parquet("classified.parquet", columns=["DRUG_ID", "DRUG_NAME"]).drop_duplicates()
g["k"] = g.DRUG_NAME.map(norm)
g = g.merge(a[["k", "pubchem"]], on="k", how="left")
g["pubchem"] = g.pubchem.map(lambda c: str(c).split("///")[0].strip() if pd.notna(c) else None)
print(f"GDSC2 drug ids {len(g)}; CID via PharmacoDB name {g.pubchem.notna().sum()}")

PUG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"


def get(url):
    for i in range(4):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return r.read().decode()
        except Exception:  # noqa: BLE001
            time.sleep(1 + i)
    return ""


cache = json.load(open("ext/pubchem_name_cache.json")) if os.path.exists("ext/pubchem_name_cache.json") else {}
for i in g.index[g.pubchem.isna()]:
    name = re.sub(r"\s*\(.*\)$", "", g.at[i, "DRUG_NAME"]).strip()
    if name not in cache:
        cache[name] = get(f"{PUG}/compound/name/{urllib.parse.quote(name)}/cids/TXT").split()
        time.sleep(0.25)
    if cache[name]:
        g.at[i, "pubchem"] = cache[name][0]
json.dump(cache, open("ext/pubchem_name_cache.json", "w"))
print(f"CID after PubChem name lookup: {g.pubchem.notna().sum()}")

cids = sorted({str(int(float(c))) for c in g.pubchem.dropna()})
smi = {}
for j in range(0, len(cids), 100):
    txt = get(f"{PUG}/compound/cid/{','.join(cids[j:j+100])}/property/SMILES/CSV")
    for line in txt.strip().splitlines()[1:]:
        cid, s = line.split(",", 1)
        smi[cid.strip('"')] = s.strip('"')
g["smiles"] = g.pubchem.map(lambda c: smi.get(str(int(float(c)))) if pd.notna(c) else None)
print(f"with SMILES: {g.smiles.notna().sum()} / {len(g)}")
print("unresolved:", g[g.smiles.isna()].DRUG_NAME.tolist())
g[["DRUG_ID", "DRUG_NAME", "pubchem", "smiles"]].to_csv("drug_smiles.csv", index=False)
