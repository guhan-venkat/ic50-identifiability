"""Count papers downstream of GDSC IC50s with Europe PMC queries.

Each count is a live API query and the query string is printed, so the counts can be re-run.
They bound how many papers sit downstream of the choice of GDSC's LN_IC50 as a target. A hit
is not necessarily affected: a paper that uses AUC, or uses GDSC only for cell-line
annotation, is not.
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

print("Europe PMC hit counts (live queries)")
res = {}
for label, q in QUERIES:
    n = count(q)
    res[label] = n
    print(f"  {label:<44} {(format(n, ',') if n is not None else 'n/a'):>10}")
    print(f"      query: {q}")

print("\nby year, GDSC + drug response prediction")
base = '("Genomics of Drug Sensitivity in Cancer" OR GDSC) AND "drug response prediction"'
for yr in range(2018, 2027):
    n = count(f'{base} AND (FIRST_PDATE:[{yr}-01-01 TO {yr}-12-31])')
    bar = "#" * int((n or 0) / 3)
    print(f"  {yr}  {(format(n, ',') if n is not None else 'n/a'):>6}  {bar}")
