"""E21 (docs/13, pre-registered 2026-11-20): are the profile-likelihood intervals calibrated on REAL
replicate data, not only on curves simulated from the model (E12)?

GDSC2 screened many (cell line, drug) pairs on two or more plates. Each plate is fitted on its own
with the primary procedure (hillfit.py: sigma from each curve's preliminary linear fit and
sigma_hill.npy; free lower plateau; delta 3.84):
  states     on the primary grid (70 EC50 x 8 Hill values, 80 IC50 bins)
  intervals  on a grid twice as fine (140 EC50 values, 160 IC50 bins), because most primary
             intervals are a single 0.19-log10 bin
For pairs identified on both plates: z = (m_A - m_B) / sqrt(se_A^2 + se_B^2), m = interval midpoint,
se = (width + one bin) / (2 x 1.96).

Expectation under the model: both plates of every pair are simulated from that pair's primary fit
(hillfit_hs.parquet) at each plate's own concentrations with the primary noise model (as E12), and
refitted with identical code. Observed minus simulated isolates between-plate variation the noise
model does not contain.

Plate curves are built from raw wells as in rep_ic50.py (>= 5 wells per plate, pairs with >= 2
plates, the first two plates in barcode order), normalised as in normalize.py (NC-1, NC-0 fallback).

Run from data/work/ (CPU):  python ../../tools/e21_replicate_calibration.py
Writes e21_calibration.csv, e21_pairs.parquet (per-pair plate states, intervals, for E23's reference),
e21_z_real.npz and e21_z_sim.npz (z for pairs identified on both plates, for Fig. 7).
"""
import re
import zipfile

import numpy as np
import pandas as pd

rng = np.random.default_rng(2026)
MAXPTS, CHUNK, DELTA = 12, 20000, 3.841
CTR = np.array([0.0, 0.30, 0.50, 0.65, 0.75, 0.82, 0.88, 0.93, 0.97, 1.02, 1.10, 1.30])
SD = np.load("sigma_hill.npy")
H = np.array([0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0])
DRUGWELL = re.compile(r"^[LR]\d+-D\d+-S$")
COLS = ["TAG", "DRUG_ID", "CONC", "INTENSITY", "SANGER_MODEL_ID", "BARCODE"]

conc = pd.read_parquet("curves.parquet", columns=["CONC"]).CONC
lcmin, lcmax = np.log10(conc.min()), np.log10(conc.max())
GRID = {"primary": (np.logspace(lcmin - 3, lcmax + 4, 70), np.linspace(lcmin - 3, lcmax + 4, 81)),
        "fine": (np.logspace(lcmin - 3, lcmax + 4, 140), np.linspace(lcmin - 3, lcmax + 4, 161))}

# ---------------- raw wells -> plate-level curves ----------------
z = zipfile.ZipFile("GDSC2_raw.csv.zip"); name = z.namelist()[0]
blank, nc1, nc0 = {}, {}, {}
with z.open(name) as f:
    for ch in pd.read_csv(f, usecols=COLS, chunksize=3_000_000):
        t = ch["TAG"].astype(str)
        for tag, store in (("B", blank), ("NC-1", nc1), ("NC-0", nc0)):
            s = ch.loc[t == tag, ["BARCODE", "INTENSITY"]]
            for bc, v in s.groupby("BARCODE")["INTENSITY"].apply(list).items():
                store.setdefault(bc, []).extend(v)
ncmed = {bc: float(np.median(nc1.get(bc) or nc0.get(bc))) for bc in set(nc1) | set(nc0) if (nc1.get(bc) or nc0.get(bc))}
ctrl = pd.concat([pd.Series({k: float(np.median(v)) for k, v in blank.items()}, name="blank"),
                  pd.Series(ncmed, name="nc")], axis=1).dropna()
ctrl["win"] = ctrl.nc - ctrl.blank
ctrl = ctrl[ctrl.win > 0]
parts = []
with z.open(name) as f:
    for ch in pd.read_csv(f, usecols=COLS, chunksize=3_000_000):
        t = ch["TAG"].astype(str)
        m = t.str.match(DRUGWELL) & ch.DRUG_ID.notna() & ch.CONC.notna()
        s = ch.loc[m, ["BARCODE", "SANGER_MODEL_ID", "DRUG_ID", "CONC", "INTENSITY"]].join(ctrl, on="BARCODE", how="inner")
        s["viab"] = (s.INTENSITY - s.blank) / s.win
        parts.append(s[["BARCODE", "SANGER_MODEL_ID", "DRUG_ID", "CONC", "viab"]])
d = pd.concat(parts, ignore_index=True)
d["DRUG_ID"] = d.DRUG_ID.astype(np.int32)
key = ["SANGER_MODEL_ID", "DRUG_ID", "BARCODE"]
sz = d.groupby(key, observed=True).size()
d = d.set_index(key).loc[sz[sz >= 5].index].reset_index()
npl = d.groupby(["SANGER_MODEL_ID", "DRUG_ID"], observed=True).BARCODE.nunique()
rep = npl[npl >= 2].index
d = d.set_index(["SANGER_MODEL_ID", "DRUG_ID"]).loc[rep].reset_index()
first2 = (d[["SANGER_MODEL_ID", "DRUG_ID", "BARCODE"]].drop_duplicates()
          .sort_values(["SANGER_MODEL_ID", "DRUG_ID", "BARCODE"]))
first2["plate"] = first2.groupby(["SANGER_MODEL_ID", "DRUG_ID"]).cumcount()
first2 = first2[first2.plate < 2]
d = d.merge(first2, on=key).sort_values(["SANGER_MODEL_ID", "DRUG_ID", "plate", "CONC"])
# released pairs only, so every pair has a primary fit to simulate from
hf = pd.read_parquet("hillfit_hs.parquet", columns=["SANGER_MODEL_ID", "DRUG_ID", "log_ec50", "hill", "einf"])
rel = pd.read_parquet("GDSC2_rescored.parquet", columns=["SANGER_MODEL_ID", "DRUG_ID", "state"])
d = d.merge(rel[["SANGER_MODEL_ID", "DRUG_ID"]], on=["SANGER_MODEL_ID", "DRUG_ID"])
print(f"pairs with >= 2 plates of >= 5 wells (released pairs): {d.groupby(['SANGER_MODEL_ID','DRUG_ID']).ngroups:,}")

g = d.groupby(["SANGER_MODEL_ID", "DRUG_ID", "plate"], observed=True, sort=True)
pk = g.size().reset_index()[["SANGER_MODEL_ID", "DRUG_ID", "plate"]]
n_per = g.size().to_numpy(); take = np.minimum(n_per, MAXPTS)
starts = np.concatenate([[0], np.cumsum(n_per)[:-1]])
N = len(pk)
assert N % 2 == 0 and (pk.plate.to_numpy() == np.tile([0, 1], N // 2)).all(), "plates not paired A/B"
C = np.full((N, MAXPTS), np.nan); V = np.full((N, MAXPTS), np.nan)
ac, av = d.CONC.to_numpy(), d.viab.to_numpy()
for i, (s0, t) in enumerate(zip(starts, take)):
    C[i, :t], V[i, :t] = ac[s0:s0 + t], av[s0:s0 + t]
print(f"plate curves: {N:,}")


def sigma_prelim(C, V):
    """hillfit.py: sigma evaluated at each curve's preliminary linear-fit prediction."""
    lc = np.log10(C)
    ok = ~np.isnan(C)
    n = ok.sum(1)
    xm = np.nansum(lc, 1) / n; ymn = np.nansum(V, 1) / n
    dx = np.where(ok, lc - xm[:, None], 0); dy = np.where(ok, V - ymn[:, None], 0)
    sl = (dx * dy).sum(1) / np.maximum((dx * dx).sum(1), 1e-12)
    prelim = ymn[:, None] + sl[:, None] * dx
    return np.where(ok, np.interp(prelim, CTR, SD), np.nan)


def fit(C, V, grid):
    EC, edges = GRID[grid]
    nb = len(edges) - 1
    ctr = 0.5 * (edges[1:] + edges[:-1])
    S = sigma_prelim(C, V)
    W = np.where(np.isnan(C), 0.0, 1.0 / np.nan_to_num(S, nan=1.0) ** 2)
    Cf, Vf = np.nan_to_num(C, nan=1.0), np.nan_to_num(V, nan=0.0)
    n = len(C)
    BEST = np.empty(n); NOIC = np.empty(n); LO = np.full(n, np.nan); HI = np.full(n, np.nan)
    for lo in range(0, n, CHUNK):
        hi = min(lo + CHUNK, n)
        c, v, w = Cf[lo:hi], Vf[lo:hi], W[lo:hi]
        k = hi - lo
        best = np.full(k, np.inf); prof = np.full((k, nb), np.inf); noic = np.full(k, np.inf)
        for h in H:
            for ec in EC:
                s = 1.0 / (1.0 + (c / ec) ** h); a = 1.0 - s
                num = (w * a * (v - s)).sum(1); den = (w * a * a).sum(1)
                einf = np.clip(np.where(den > 1e-12, num / np.maximum(den, 1e-12), 0.0), 0.0, 1.0)
                sse = (w * (v - (s + einf[:, None] * a)) ** 2).sum(1)
                best = np.minimum(best, sse)
                ok = einf < 0.5
                with np.errstate(all="ignore"):
                    lic = np.log10(ec) + np.log10(np.clip((1 - einf) / np.maximum(0.5 - einf, 1e-12) - 1, 1e-12, None)) / h
                b = np.digitize(lic, edges) - 1
                ii = np.nonzero(ok & (b >= 0) & (b < nb))[0]
                if ii.size:
                    np.minimum.at(prof, (ii, b[ii]), sse[ii])
                noic = np.where(~ok & (sse < noic), sse, noic)
        inc = prof <= best[:, None] + DELTA
        has = inc.any(1)
        f_ = np.argmax(inc, 1); l_ = nb - 1 - np.argmax(inc[:, ::-1], 1)
        BEST[lo:hi], NOIC[lo:hi] = best, noic
        LO[lo:hi] = np.where(has, ctr[f_], np.nan); HI[lo:hi] = np.where(has, ctr[l_], np.nan)
    state = np.where(NOIC <= BEST + DELTA, "UNINFORMATIVE", np.where(HI >= ctr[-1] - 1e-9, "LOWER", "POINT"))
    return state, LO, HI, edges[1] - edges[0]


def summarise(C, V, label):
    st_p, _, _, _ = fit(C, V, "primary")
    st_f, lo, hi, step = fit(C, V, "fine")
    A, B = np.arange(0, N, 2), np.arange(1, N, 2)          # pk is sorted: plate 0 then plate 1 per pair
    sa, sb = st_p[A], st_p[B]
    agree = (sa == sb).mean()
    pa, pb = (sa == "POINT").mean(), (sb == "POINT").mean()
    pe = pa * pb + (1 - pa) * (1 - pb)
    kappa = (agree - pe) / (1 - pe)
    both = (st_f[A] == "POINT") & (st_f[B] == "POINT")
    mA, mB = 0.5 * (lo[A] + hi[A]), 0.5 * (lo[B] + hi[B])
    seA = (hi[A] - lo[A] + step) / (2 * 1.96); seB = (hi[B] - lo[B] + step) / (2 * 1.96)
    zz = ((mA - mB) / np.sqrt(seA ** 2 + seB ** 2))[both]
    rsd = 1.4826 * np.median(np.abs(zz - np.median(zz)))
    overlap = ((lo[A] - step / 2 <= hi[B] + step / 2) & (lo[B] - step / 2 <= hi[A] + step / 2))[both].mean()
    out = dict(data=label, pairs=len(A), state_agreement=agree, kappa=kappa,
               identified_share_plateA=pa, identified_share_plateB=pb,
               both_identified_fine=int(both.sum()), z_robust_sd=rsd, z_sd=float(np.std(zz)),
               within_1_96=float((np.abs(zz) < 1.96).mean()), interval_overlap=float(overlap),
               median_abs_diff_log10=float(np.median(np.abs(mA - mB)[both])),
               median_width_fine_log10=float(np.median((hi - lo)[np.concatenate([A[both], B[both]])])))
    np.savez_compressed(f"e21_z_{'real' if label.startswith('real') else 'sim'}.npz", z=zz)
    print(f"\n{label}:\n" + "\n".join(f"  {k:<28} {v:.4f}" if isinstance(v, float) else f"  {k:<28} {v}" for k, v in out.items()))
    print(pd.crosstab(pd.Series(sa, name="plate A"), pd.Series(sb, name="plate B")).to_string())
    return out, st_p, st_f, lo, hi


rows = []
r, st_p, st_f, lo, hi = summarise(C, V, "real plates")
rows.append(r)
# ---------------- simulation from each pair's primary fit ----------------
tr = pk.merge(hf, on=["SANGER_MODEL_ID", "DRUG_ID"], how="left")
assert tr.log_ec50.notna().all()
s = 1.0 / (1.0 + (C / 10 ** tr.log_ec50.to_numpy()[:, None]) ** tr.hill.to_numpy()[:, None])
mu = s + tr.einf.to_numpy()[:, None] * (1 - s)
Vs = mu + rng.normal(size=mu.shape) * np.interp(mu, CTR, SD)
Vs = np.where(np.isnan(C), np.nan, Vs)
rs, sst_p, _, _, _ = summarise(C, Vs, "simulated from the pair's primary fit")
rows.append(rs)
T = pd.DataFrame(rows)
T.to_csv("e21_calibration.csv", index=False)

# per-pair table for E23's replicate ceiling
A, B = np.arange(0, N, 2), np.arange(1, N, 2)
meanv = np.nanmean(V, 1)
P = pk.iloc[A][["SANGER_MODEL_ID", "DRUG_ID"]].reset_index(drop=True)
P["meanv_A"] = meanv[A]; P["state_A"] = st_p[A]; P["state_B"] = st_p[B]
P["mid_B_fine"] = np.where(st_f[B] == "POINT", 0.5 * (lo[B] + hi[B]), np.nan)
P["ident_B_fine"] = st_f[B] == "POINT"
P["ltop_B"] = np.log10(np.nanmax(C[B], 1))
P.to_parquet("e21_pairs.parquet", index=False)

print("\nPRE-REGISTERED (docs/13 E21)")
gap = rows[0]["state_agreement"] - rows[1]["state_agreement"]
print(f"  E21a state agreement real {rows[0]['state_agreement']:.4f} vs simulated {rows[1]['state_agreement']:.4f} "
      f"(gap {gap:+.4f}; bar within 0.05) -> {'PASS' if abs(gap) <= 0.05 else 'FAIL'}")
ratio = rows[0]["z_robust_sd"] / rows[1]["z_robust_sd"]
print(f"  E21b robust SD of z real {rows[0]['z_robust_sd']:.3f} vs simulated {rows[1]['z_robust_sd']:.3f} "
      f"(ratio {ratio:.3f}; bar <= 1.3) -> {'PASS' if ratio <= 1.3 else 'FAIL'}")
print("wrote e21_calibration.csv, e21_pairs.parquet")
