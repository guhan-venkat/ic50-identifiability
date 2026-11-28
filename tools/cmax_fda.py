"""Extract Cmax from FDA drug labels, to replace the hand-entered Cmax table.

docs/05 flagged the hand-entered table as the project's weakest input. openFDA serves the full
label text, including the Clinical Pharmacology section, which states Cmax for most approved
drugs. The unit conversion and the molecular weight are recorded with each value, so every
number can be traced to a source document.

Label sections are searched for "Cmax ... <number> <unit>", the values are converted to
micromolar with the molecular weight from ChEMBL, and the median across matches is kept (a
label quotes Cmax many times: different doses, fed and fasted, different populations).
"""
import json
import re
import time
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd

FDA = "https://api.fda.gov/drug/label.json"
CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"
SECTIONS = ["clinical_pharmacology", "pharmacokinetics", "description",
            "clinical_pharmacology_table", "dosage_and_administration"]

# number + unit, within 160 characters after a Cmax mention and in the same sentence
NUM = r"([0-9]+(?:[.,][0-9]+)?)"
UNIT = r"(ng\s*/\s*mL|ng\s*/\s*ml|mcg\s*/\s*mL|microgram[s]?\s*/\s*mL|ug\s*/\s*mL|µg\s*/\s*mL|nM|nmol\s*/\s*L|µM|uM|micromolar|mg\s*/\s*L)"
PAT = re.compile(r"C\s?max[^.;]{0,160}?" + NUM + r"\s*" + UNIT, re.I)

TO_UM = {  # unit -> (kind, multiplier to micromolar); mass units also need the MW
    "nM": ("conc", 1e-3), "nmol/L": ("conc", 1e-3),
    "uM": ("conc", 1.0), "µM": ("conc", 1.0), "micromolar": ("conc", 1.0),
    "ng/mL": ("mass", 1e-3), "mcg/mL": ("mass", 1.0), "ug/mL": ("mass", 1.0),
    "µg/mL": ("mass", 1.0), "microgram/mL": ("mass", 1.0), "micrograms/mL": ("mass", 1.0),
    "mg/L": ("mass", 1.0),
}


def norm_unit(u):
    u = re.sub(r"\s+", "", u).lower()
    return {"ng/ml": "ng/mL", "mcg/ml": "mcg/mL", "ug/ml": "ug/mL", "µg/ml": "µg/mL",
            "microgram/ml": "microgram/mL", "micrograms/ml": "micrograms/mL",
            "mg/l": "mg/L", "nm": "nM", "nmol/l": "nmol/L", "um": "uM", "µm": "µM",
            "micromolar": "micromolar"}.get(u, u)


def get(url, tries=3):
    for k in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=45) as r:
                return json.loads(r.read().decode())
        except Exception:
            if k == tries - 1:
                return None
            time.sleep(1.2 * (k + 1))
    return None


HAND = {"Gefitinib":0.8,"Erlotinib":4.0,"Osimertinib":0.5,"Afatinib":0.05,"Lapatinib":4.0,
        "Dabrafenib":2.5,"Trametinib":0.03,"Selumetinib":4.0,"Crizotinib":0.8,"Olaparib":15.0,
        "Talazoparib":0.05,"Niraparib":2.0,"Rucaparib":5.0,"Palbociclib":0.2,"Ribociclib":2.0,
        "Venetoclax":3.0,"Dasatinib":0.2,"Nilotinib":3.0,"Bosutinib":0.3,"Axitinib":0.07,
        "Sorafenib":20.0,"Vorinostat":1.5,"Bortezomib":0.1,"Temozolomide":60.0,"Docetaxel":3.5,
        "Paclitaxel":5.0,"Vinorelbine":1.0,"Vinblastine":0.5,"Epirubicin":7.0,"Irinotecan":4.0,
        "Oxaliplatin":4.0,"5-Fluorouracil":150.0,"Cyclophosphamide":150.0,"Tamoxifen":0.4,
        "Alpelisib":5.0,"Ibrutinib":0.3,"Temsirolimus":1.0,"Rapamycin":0.05,"Lenalidomide":2.0,
        "Vismodegib":25.0}

di = pd.read_csv("drug_indications.csv")
mp = pd.to_numeric(di.max_phase, errors="coerce")
targets = di[(mp >= 3) & di.chembl_id.notna()][["DRUG_NAME", "chembl_id", "pref_name"]]
print(f"drugs at clinical phase >=3 with a ChEMBL id: {len(targets)}")

rows = []
for i, r in targets.reset_index(drop=True).iterrows():
    name = str(r.pref_name or r.DRUG_NAME)
    # molecular weight from ChEMBL
    mw = None
    j = get(f"{CHEMBL}/molecule/{r.chembl_id}?format=json")
    if j:
        props = (j.get("molecule_properties") or {})
        try:
            mw = float(props.get("full_mwt") or props.get("mw_freebase"))
        except (TypeError, ValueError):
            mw = None
    vals, srcs = [], set()
    queries = [f'openfda.generic_name:"{name}"', f'openfda.brand_name:"{name}"',
               f'openfda.substance_name:"{name}"',
               f'openfda.generic_name:"{r.DRUG_NAME}"', f'"{name}"']
    for qq in queries:
        q = urllib.parse.quote(qq)
        lab = get(f"{FDA}?search={q}&limit=5")
        if not lab or "results" not in lab:
            continue
        for res in lab["results"]:
            for sec in SECTIONS:
                txt = res.get(sec)
                if not txt:
                    continue
                txt = " ".join(txt) if isinstance(txt, list) else str(txt)
                for m in PAT.finditer(txt):
                    num = float(m.group(1).replace(",", ""))
                    u = norm_unit(m.group(2))
                    if u not in TO_UM:
                        continue
                    kind, mult = TO_UM[u]
                    if kind == "conc":
                        vals.append(num * mult)
                    elif mw:
                        vals.append(num * mult / mw * 1000.0)  # ug/mL -> uM
                    srcs.add(sec)
        if vals:
            break
    rows.append(dict(DRUG_NAME=r.DRUG_NAME, pref_name=name, chembl_id=r.chembl_id, mw=mw,
                     n_matches=len(vals),
                     cmax_fda_uM=float(np.median(vals)) if vals else np.nan,
                     cmax_lo=float(np.percentile(vals, 10)) if vals else np.nan,
                     cmax_hi=float(np.percentile(vals, 90)) if vals else np.nan,
                     sections=";".join(sorted(srcs))))
    if (i + 1) % 15 == 0:
        print(f"  {i+1}/{len(targets)}", end="\r")

F = pd.DataFrame(rows)
F["cmax_hand"] = F.DRUG_NAME.map(HAND)
F.to_csv("cmax_fda2.csv", index=False)
print()
print(f"drugs with >=1 Cmax match in an FDA label: {int(F.cmax_fda_uM.notna().sum())} / {len(F)}")
print(f"  median matches per drug: {F[F.n_matches>0].n_matches.median():.0f}")

cmp_ = F.dropna(subset=["cmax_fda_uM", "cmax_hand"])
print(f"\noverlap with the hand-entered table: {len(cmp_)} drugs")
if len(cmp_):
    lr = np.log10(cmp_.cmax_fda_uM / cmp_.cmax_hand)
    print(f"  log10 ratio FDA/hand: median {lr.median():+.2f} ({10**lr.median():.2f}x)")
    print(f"  within 3x: {100*(lr.abs()<np.log10(3)).mean():.0f}%   "
          f"within 10x: {100*(lr.abs()<1).mean():.0f}%")
    print(f"  Spearman: {cmp_.cmax_fda_uM.corr(cmp_.cmax_hand, method='spearman'):.3f}")
    print("\n  largest disagreements:")
    cmp_ = cmp_.assign(ratio=10**lr).reindex(lr.abs().sort_values(ascending=False).index)
    print(cmp_[["DRUG_NAME", "cmax_hand", "cmax_fda_uM", "ratio", "n_matches"]].head(8)
          .to_string(index=False, float_format=lambda v: f"{v:.3g}"))
print("\nwrote cmax_fda2.csv")
