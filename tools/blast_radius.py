"""How much literature is downstream of this? Reproducible counts from Europe PMC.

Every count here is a live API query with the exact query string printed, so anyone can re-run it.
This is a SCOPE estimate, not a claim that every hit is affected - stated explicitly.
"""
import json
import time
import urllib.parse
import urllib.request

EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"


def count(q, tries=3):
    url = f"{EPMC}?query={urllib.parse.quote(q)}&format=json&pageSize=1&resultType=idlist"
    for k in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=45) as r:
                return json.loads(r.read().decode()).get("hitCount")
        except Exception:
            if k == tries - 1:
                return None
            time.sleep(1.5 * (k + 1))
    return None


QUERIES = [
    ("GDSC cited at all",
     '"Genomics of Drug Sensitivity in Cancer" OR "GDSC database"'),
    ("GDSC + drug response prediction",
     '("Genomics of Drug Sensitivity in Cancer" OR GDSC) AND "drug response prediction"'),
    ("GDSC + IC50 + machine learning",
     '("Genomics of Drug Sensitivity in Cancer" OR GDSC) AND IC50 AND ("machine learning" OR "deep learning")'),
    ("drug response prediction + IC50 as target",
     '"drug response prediction" AND IC50'),
    ("GDSC + CCLE pooled",
     '("Genomics of Drug Sensitivity in Cancer" OR GDSC) AND ("Cancer Cell Line Encyclopedia" OR CCLE)'),
    ("GDSC + AUC (the other target)",
     '("Genomics of Drug Sensitivity in Cancer" OR GDSC) AND "area under the dose-response curve"'),
    ("papers reporting IC50 vs Cmax comparison",
     'IC50 AND Cmax AND ("clinically achievable" OR "clinically relevant concentration")'),
    ("GDSC + biomarker discovery",
     '("Genomics of Drug Sensitivity in Cancer" OR GDSC) AND (biomarker AND (mutation OR genomic))'),
]

print("=" * 88)
print("EUROPE PMC HIT COUNTS  (live queries, re-runnable)")
print("=" * 88)
res = {}
for label, q in QUERIES:
    n = count(q)
    res[label] = n
    print(f"  {label:<44} {(format(n, ',') if n is not None else 'n/a'):>10}")
    print(f"      query: {q}")

print("\n" + "=" * 88)
print("BY YEAR — is the affected literature still growing?")
print("=" * 88)
base = '("Genomics of Drug Sensitivity in Cancer" OR GDSC) AND "drug response prediction"'
for yr in range(2018, 2027):
    n = count(f'{base} AND (FIRST_PDATE:[{yr}-01-01 TO {yr}-12-31])')
    bar = "#" * int((n or 0) / 3)
    print(f"  {yr}  {(format(n, ',') if n is not None else 'n/a'):>6}  {bar}")

print("\n" + "=" * 88)
print("READING")
print("=" * 88)
print("  These are SCOPE estimates. A hit is not automatically affected: a paper using AUC, or")
print("  using GDSC only for cell-line annotation, is untouched. What the counts bound is how")
print("  many papers sit downstream of the target-variable choice this project examined.")
print("  The precise claim that IS supported: for any paper whose regression target is GDSC's")
print("  LN_IC50 across all pairs, 77.6% of that target was never measured (docs/03), and the")
print("  reported aggregate performance is inflated by up to +0.157 Spearman (docs/04).")
