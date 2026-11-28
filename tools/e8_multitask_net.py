"""E8 (docs/13): does a modern pan-drug, multi-task network with drug structure close the gap?

docs/12 tested per-drug ridge, gradient boosting and a small per-drug MLP (sample-starved, ~750 rows
against 205 features). This is the architecture the objection asks for: ONE network over all
~234,000 GDSC2 pairs, sharing a cell-line encoder across drugs, with drug identity AND drug
structure (Morgan fingerprints) as inputs, trained on GPU.

Arms (identical folds, identical evaluation):
  RIDGE    per-drug ridge on the 205 docs/12 features (the docs/12 winner), refit on these folds
  NET-STD  pan-drug network trained on GDSC's LN_IC50 only (what the field does)
  NET-MT   pan-drug network, four heads: LN_IC50, identified (logit), profile-likelihood potency
           (identified pairs only), observed Emax. Potency is scored from the potency head and
           detection from the identified head.
Cell input: 422 mutation/tissue features + 2,000 top-variance expression genes (richer than
docs/12's 205, to give the network every advantage).

Splits: 5-fold held-out CELL LINES (primary, comparable to docs/12) and 5-fold held-out DRUGS.
Scored per drug on the uncontaminated target: Spearman against the profile-likelihood IC50 among
identified pairs, and detection AUROC. Drugs: >= 250 curves and >= 60 identified (docs/12's set).

Run from data/work/ with the GPU environment:  .venv-gpu/Scripts/python.exe ../../tools/e8_multitask_net.py
"""
import sys
import warnings

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from scipy import stats as st
from sklearn.linear_model import Ridge
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold

warnings.filterwarnings("ignore")
torch.manual_seed(0); np.random.seed(0)
dev = "cuda"
SPLITS = sys.argv[1:] or ["cells", "drugs"]

# ---------------- features ----------------
X0 = pd.read_parquet("features.parquet")
P = pd.read_parquet("expr_pcs.parquet")
E = pd.read_parquet("expr_top.parquet")
mutcols = [c for c in X0.columns if c.startswith("mut_")]
tis = [c for c in X0.columns if c.startswith(("tis_", "ct_"))]
top40 = X0[mutcols].sum().sort_values(ascending=False).head(40).index.tolist()
z = lambda d: ((d - d.mean()) / d.std().replace(0, 1)).fillna(0).astype(np.float32)
Xr = z(X0[tis + top40 + ["msi", "mutational_burden", "ploidy"]].join(P, how="inner"))  # 205
Xn = z(X0.join(E, how="inner"))                                                          # 2,422
lines = Xr.index.intersection(Xn.index)

c = pd.read_parquet("classified.parquet")
c = c[c.SANGER_MODEL_ID.isin(lines)].reset_index(drop=True)
emx = pd.read_parquet("GDSC2_rescored.parquet", columns=["SANGER_MODEL_ID", "DRUG_ID", "emax_obs"])
c = c.merge(emx, on=["SANGER_MODEL_ID", "DRUG_ID"], how="left")
c["y"] = c.LN_IC50 / np.log(10)
c["ident"] = (c.state == "POINT").astype(np.float32)
c["pot"] = 0.5 * (c.ic50_ci_lo + c.ic50_ci_hi)
c["emax"] = c.emax_obs.fillna(c.emax_obs.median())
dcode, dnames = pd.factorize(c.DRUG_ID)
c["d"] = dcode
lcode = pd.Index(lines)
c["l"] = lcode.get_indexer(c.SANGER_MODEL_ID)

# drug fingerprints
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator
RDLogger.DisableLog("rdApp.*")
sm = pd.read_csv("drug_smiles.csv").set_index("DRUG_ID").smiles
gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
FP = np.zeros((len(dnames), 2049), np.float32)
for i, did in enumerate(dnames):
    s = sm.get(did)
    m = Chem.MolFromSmiles(s) if isinstance(s, str) else None
    if m is not None:
        FP[i, :2048] = gen.GetFingerprintAsNumPy(m)
    else:
        FP[i, 2048] = 1.0                                   # "no structure" flag
print(f"pairs {len(c):,}  lines {len(lines)}  drugs {len(dnames)}  "
      f"with structure {int((FP[:, 2048] == 0).sum())}")

XN = torch.tensor(Xn.loc[lines].to_numpy(), device=dev)
FPt = torch.tensor(FP, device=dev)
L = torch.tensor(c.l.to_numpy(), device=dev)
D = torch.tensor(c.d.to_numpy(), device=dev)
Y = torch.tensor(c.y.to_numpy(np.float32), device=dev)
I = torch.tensor(c.ident.to_numpy(), device=dev)
PT = torch.tensor(np.nan_to_num(c.pot.to_numpy(np.float32)), device=dev)
EM = torch.tensor(c.emax.to_numpy(np.float32), device=dev)
ymu, ysd = float(c.y.mean()), float(c.y.std())
pmu, psd = float(c.pot.mean()), float(c.pot.std())


class Net(nn.Module):
    def __init__(self, nd, use_id=True):
        super().__init__()
        self.use_id = use_id
        self.cell = nn.Sequential(nn.Linear(XN.shape[1], 1024), nn.GELU(), nn.Dropout(0.4),
                                  nn.LayerNorm(1024), nn.Linear(1024, 256), nn.GELU())
        self.fp = nn.Sequential(nn.Linear(2049, 512), nn.GELU(), nn.Dropout(0.2),
                                nn.Linear(512, 256))
        self.emb = nn.Embedding(nd, 256)
        nn.init.normal_(self.emb.weight, std=0.02)
        self.trunk = nn.Sequential(nn.Linear(768, 512), nn.GELU(), nn.Dropout(0.3),
                                   nn.Linear(512, 256), nn.GELU())
        self.heads = nn.Linear(256, 4)                     # y, ident logit, potency, emax

    def forward(self, l, d):
        h = self.cell(XN[l])
        g = self.fp(FPt[d]) + (self.emb(d) if self.use_id else 0)
        return self.heads(self.trunk(torch.cat([h, g, h * g], 1)))


def train(tr_idx, va_idx, mode, use_id, epochs=40, bs=2048):
    net = Net(len(dnames), use_id).to(dev)
    opt = torch.optim.AdamW(net.parameters(), lr=1e-3, weight_decay=1e-4)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, epochs)
    tr = torch.tensor(tr_idx, device=dev); va = torch.tensor(va_idx, device=dev)
    best, state, bad = np.inf, None, 0
    bce = nn.BCEWithLogitsLoss(reduction="none")

    def loss_on(ix):
        o = net(L[ix], D[ix])
        ly = ((o[:, 0] - (Y[ix] - ymu) / ysd) ** 2).mean()
        if mode == "std":
            return ly
        m = I[ix]
        lp = (m * (o[:, 2] - (PT[ix] - pmu) / psd) ** 2).sum() / m.sum().clamp(min=1)
        return ly + bce(o[:, 1], m).mean() + lp + 4 * ((o[:, 3] - EM[ix]) ** 2).mean()

    for ep in range(epochs):
        net.train()
        perm = tr[torch.randperm(len(tr), device=dev)]
        for j in range(0, len(perm), bs):
            opt.zero_grad(); loss_on(perm[j:j + bs]).backward(); opt.step()
        sched.step()
        net.eval()
        with torch.no_grad():
            v = float(np.mean([loss_on(va[j:j + 8192]).item() for j in range(0, len(va), 8192)]))
        if v < best - 1e-4:
            best, bad = v, 0
            state = {k: t.detach().clone() for k, t in net.state_dict().items()}
        else:
            bad += 1
            if bad >= 6:
                break
    net.load_state_dict(state)
    return net


def predict(net, ix):
    net.eval()
    ix = torch.tensor(ix, device=dev)
    with torch.no_grad():
        return torch.cat([net(L[ix[j:j + 16384]], D[ix[j:j + 16384]])
                          for j in range(0, len(ix), 16384)]).cpu().numpy()


xr = Xr.loc[lines].to_numpy()
drugs_eval = [d for d, s in c.groupby("d") if len(s) >= 250 and s.ident.sum() >= 60]
print(f"evaluation drugs: {len(drugs_eval)}")
rng = np.random.default_rng(0)
results = []
for split in SPLITS:
    groups = c.l.to_numpy() if split == "cells" else c.d.to_numpy()
    pred = {k: np.full((len(c), 4), np.nan) for k in ("NET-STD", "NET-MT")}
    ridge = np.full(len(c), np.nan)
    for k, (tr, te) in enumerate(GroupKFold(5).split(c, groups=groups)):
        g_tr = np.unique(groups[tr])
        g_va = rng.choice(g_tr, size=max(1, len(g_tr) // 10), replace=False)
        inner_va = tr[np.isin(groups[tr], g_va)]
        inner_tr = tr[~np.isin(groups[tr], g_va)]
        for arm, mode in (("NET-STD", "std"), ("NET-MT", "mt")):
            net = train(inner_tr, inner_va, mode, use_id=(split == "cells"))
            pred[arm][te] = predict(net, te)
        if split == "cells":
            for d in drugs_eval:
                s_tr = tr[c.d.to_numpy()[tr] == d]; s_te = te[c.d.to_numpy()[te] == d]
                if len(s_te) == 0:
                    continue
                ridge[s_te] = Ridge(alpha=200.0).fit(
                    xr[c.l.to_numpy()[s_tr]], c.y.to_numpy()[s_tr]).predict(xr[c.l.to_numpy()[s_te]])
        print(f"  {split} fold {k+1}/5 done", flush=True)
    for d in drugs_eval:
        s = c[c.d == d]
        i = s.index.to_numpy(); idn = s.ident.to_numpy().astype(bool)
        row = dict(split=split, drug=dnames[d], n=len(s), n_ident=int(idn.sum()))
        scores = {"NET-STD": (pred["NET-STD"][i, 0], -pred["NET-STD"][i, 0]),
                  "NET-MT": (pred["NET-MT"][i, 2], pred["NET-MT"][i, 1]),
                  "NET-MT(y-head)": (pred["NET-MT"][i, 0], -pred["NET-MT"][i, 0])}
        if split == "cells":
            scores["RIDGE"] = (ridge[i], -ridge[i])
        for arm, (potp, detp) in scores.items():
            row[f"pot_{arm}"] = st.spearmanr(potp[idn], s.pot.to_numpy()[idn]).statistic
            row[f"det_{arm}"] = roc_auc_score(idn, detp)
        results.append(row)

R = pd.DataFrame(results)
R.to_csv("e8_multitask_net.csv", index=False)
for split, s in R.groupby("split"):
    print(f"\n=== held-out {split}: median over {len(s)} drugs ===")
    arms = [a[4:] for a in s.columns if a.startswith("pot_")]
    base = "RIDGE" if split == "cells" else "NET-STD"
    for a in arms:
        dp = s[f"pot_{a}"] - s[f"pot_{base}"]
        p = st.wilcoxon(dp.dropna()).pvalue if a != base else np.nan
        print(f"  {a:<16} potency {s[f'pot_{a}'].median():.3f}   detection {s[f'det_{a}'].median():.3f}"
              f"   vs {base}: {dp.median():+.3f} (p={p:.2g})   % of 0.885 ceiling "
              f"{100*s[f'pot_{a}'].median()/0.885:.0f}%")
