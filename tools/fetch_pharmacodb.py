"""Pull per-dose viability for every compound screened in the nine non-NCI60 PharmacoDB datasets
(CCLE, CTRPv2, FIMM, GDSC1, GDSC2, GRAY, PRISM, UHNBreast, gCSI) from the public PharmacoDB
GraphQL API. PharmacoDB re-processes each study with PharmacoGx, so doses, viability scale and
cell-line identifiers are harmonised across studies (Smirnov et al., NAR 2018; Feizi et al., NAR 2022).

Writes ext/pdb/<compound_id>.parquet (one row per dose) and ext/pdb_profiles.parquet.
Run from data/work/. Resumable: compounds already on disk are skipped.
"""
import json, os, sys, time, glob
import concurrent.futures as cf
import urllib.request
import pandas as pd

URL = "https://pharmacodb.ca/graphql"
OUT = "ext/pdb"
os.makedirs(OUT, exist_ok=True)
DS_IDS = [1, 2, 3, 4, 5, 6, 8, 9, 10]          # everything except NCI60 (7)
KEEP = {"CCLE", "CTRPv2", "FIMM", "GDSC1", "GDSC2", "GRAY", "PRISM", "UHNBreast", "gCSI"}


def post(query, timeout=600):
    req = urllib.request.Request(URL, data=json.dumps({"query": query}).encode(),
                                 headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read())


comp = {}
for i in DS_IDS:
    f = f"ext/comp_ds{i}.json"
    d = json.load(open(f))["data"]["type_tested_on_dataset"]
    for c in d["list"]:
        comp[c["id"]] = c["name"]
print(f"compounds to fetch: {len(comp):,}")

Q = ("{ experiments(compoundId: %d, all: true) { id cell_line { id uid name } tissue { name } "
     "compound { id name } dataset { name } profile { AAC IC50 EC50 Einf HS } "
     "dose_response { dose response } } }")


def fetch(cid):
    dst = f"{OUT}/{cid}.parquet"
    if os.path.exists(dst):
        return cid, "skip", 0
    for attempt in range(5):
        try:
            js = post(Q % cid)
            if "errors" in js:
                raise RuntimeError(str(js["errors"])[:200])
            rows = []
            for e in js["data"]["experiments"]:
                ds = e["dataset"]["name"]
                if ds not in KEEP:
                    continue
                p = e["profile"] or {}
                base = dict(exp_id=e["id"], dataset=ds, cell_id=e["cell_line"]["id"],
                            cell_uid=e["cell_line"]["uid"], cell=e["cell_line"]["name"],
                            tissue=(e["tissue"] or {}).get("name"), compound_id=cid,
                            compound=e["compound"]["name"], AAC=p.get("AAC"), IC50=p.get("IC50"),
                            EC50=p.get("EC50"), Einf=p.get("Einf"), HS=p.get("HS"))
                for dr in e["dose_response"] or []:
                    rows.append({**base, "dose": dr["dose"], "response": dr["response"]})
            df = pd.DataFrame(rows)
            df.to_parquet(dst, index=False)
            return cid, "ok", len(df)
        except Exception as ex:  # noqa: BLE001
            err = ex
            time.sleep(5 * (attempt + 1))
    return cid, f"FAIL {err}", 0


todo = sorted(comp)
done = 0
t0 = time.time()
with cf.ThreadPoolExecutor(max_workers=int(sys.argv[1]) if len(sys.argv) > 1 else 4) as ex:
    for cid, status, n in ex.map(fetch, todo):
        done += 1
        if status.startswith("FAIL"):
            print(f"  {cid} {comp[cid]}: {status}", flush=True)
        if done % 50 == 0:
            print(f"  {done}/{len(todo)}  {time.time()-t0:.0f}s", flush=True)

files = glob.glob(f"{OUT}/*.parquet")
print(f"files on disk: {len(files):,}")
