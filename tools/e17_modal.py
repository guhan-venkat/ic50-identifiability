"""E17 (docs/13): train three published drug-response architectures on GDSC2 under E7's folds, on Modal.

Architectures are ported layer for layer from the official repositories (read 2026-11-19):
  GraphDRP  github.com/hauldhut/GraphDRP  models/ginconv.py (GINConvNet), training.py
  tCNNS     github.com/Lowpassfilter/tCNNS-Project  network_model.py
  DeepCDR   github.com/kimmo1019/DeepCDR  prog/model.py, prog/layers/graph.py, prog/run_DeepCDR.py
Molecular graphs are held as dense padded matrices, one copy per pair as in the originals, with
padding atoms masked out of batch normalisation and pooling. Published optimiser, learning rate,
batch size, target transform and stopping rule. DeepCDR deviation (fixed in docs/13 before
training): its 34,673-locus mutation matrix and methylation are unavailable for GDSC2's lines, so
the mutation branch takes the 735 GDSC genomic features through a dense branch shaped like the
expression branch, and methylation is omitted. Atom features are GraphDRP's 78-d set for both
graph models (DeepCDR used DeepChem's 75-d set).

Every (model, split, fold) job writes its out-of-fold predictions to the Modal volume `drb-e17`,
so a dropped client loses nothing; the local entrypoint assembles e17_preds.npz.

  E17_INPUTS=/path/e17_inputs.npz modal run tools/e17_modal.py [--smoke 1]
"""
import json
import os
import time

try:
    import modal
except ImportError:          # local runs (python e17_modal.py local ...) need only torch and numpy
    modal = None

INPUTS = os.environ.get("E17_INPUTS", "e17_inputs.npz")
MODELS = ("graphdrp", "tcnns", "deepcdr")
SPLITS = ("random", "cells", "drugs")


def run_job(model, split, k, max_epochs=0, tag="", seed_offset=0, inputs="/data/e17_inputs.npz",
            out_dir="/vol", commit=None, dev="cuda"):
    """One (model, split, fold) training run; identical on Modal and on a local GPU."""
    import numpy as np
    import torch
    import torch.nn as nn
    import torch.nn.functional as F

    out_path = f"{out_dir}/{tag}{model}_{split}_{k}.npz"
    if os.path.exists(out_path):
        z = np.load(out_path, allow_pickle=True)
        return {"model": model, "split": split, "k": k, "cached": True, "log": json.loads(str(z["log"]))}

    t0 = time.time()
    seed = {"graphdrp": 0, "tcnns": 100, "deepcdr": 200}[model] + {"random": 0, "cells": 10, "drugs": 20}[split] + k + seed_offset
    torch.manual_seed(seed)
    Z = np.load(inputs, allow_pickle=True)
    use, fold = Z["use"], Z[f"fold_{split}"]
    line, drug, ln = Z["line"], Z["drug"], Z["ln_ic50"]
    tr_all = np.where(use & (fold != k))[0]
    te = np.where(use & (fold == k))[0]
    rng = np.random.default_rng(seed)
    groups = {"random": np.arange(len(use)), "cells": line, "drugs": drug}[split]
    g_tr = np.unique(groups[tr_all])
    g_va = rng.choice(g_tr, size=max(1, len(g_tr) // 10), replace=False)
    is_va = np.isin(groups[tr_all], g_va)
    va, tr = tr_all[is_va], tr_all[~is_va]

    T = lambda a, dt=torch.float32: torch.tensor(a, dtype=dt, device=dev)
    GEN, EXP, AF, ADJ, SMI = T(Z["GEN"]), T(Z["EXP"]), T(Z["AF"]), T(Z["ADJ"]), T(Z["SMI"])
    NAT = T(Z["NAT"], torch.long)
    nmax = AF.shape[1]
    MASK = (torch.arange(nmax, device=dev)[None, :] < NAT[:, None])            # drugs x atoms
    L, D = T(line, torch.long), T(drug, torch.long)
    LN = T(ln)
    sig = model in ("graphdrp", "tcnns")
    # GraphDRP/tCNNS target: 1 / (1 + exp(LN_IC50)^-0.1); DeepCDR: LN_IC50 itself
    Y = torch.sigmoid(0.1 * LN) if sig else LN

    def masked_bn(bn, x, m):                    # batch norm over real atoms only
        out = torch.zeros_like(x)
        out[m] = bn(x[m])
        return out

    # ------------------------------ GraphDRP (GINConvNet) ------------------------------
    class GraphDRP(nn.Module):
        def __init__(self, dim=32, n_filters=32, output_dim=128):
            super().__init__()
            self.gin = nn.ModuleList()
            self.bns = nn.ModuleList()
            din = 78
            for _ in range(5):
                self.gin.append(nn.Sequential(nn.Linear(din, dim), nn.ReLU(), nn.Linear(dim, dim)))
                self.bns.append(nn.BatchNorm1d(dim))
                din = dim
            self.fc1_xd = nn.Linear(dim, output_dim)
            self.conv_xt_1 = nn.Conv1d(1, n_filters, 8)
            self.conv_xt_2 = nn.Conv1d(n_filters, n_filters * 2, 8)
            self.conv_xt_3 = nn.Conv1d(n_filters * 2, n_filters * 4, 8)
            self.fc1_xt = nn.Linear(2944, output_dim)
            self.fc1 = nn.Linear(2 * output_dim, 1024)
            self.fc2 = nn.Linear(1024, 128)
            self.out = nn.Linear(128, 1)
            self.dropout = nn.Dropout(0.5)

        def forward(self, l, d):
            x, A, m = AF[d], ADJ[d], MASK[d]
            for g, bn in zip(self.gin, self.bns):     # GINConv (eps = 0): nn(x + sum of neighbours)
                x = F.relu(g(x + A @ x))
                x = masked_bn(bn, x, m)
            x = (x * m[..., None]).sum(1)              # global_add_pool
            x = F.dropout(F.relu(self.fc1_xd(x)), p=0.2, training=self.training)
            t = GEN[l][:, None, :]
            t = F.max_pool1d(F.relu(self.conv_xt_1(t)), 3)
            t = F.max_pool1d(F.relu(self.conv_xt_2(t)), 3)
            t = F.max_pool1d(F.relu(self.conv_xt_3(t)), 3)
            t = self.fc1_xt(t.flatten(1))
            h = torch.cat([x, t], 1)
            h = self.dropout(F.relu(self.fc1(h)))
            h = self.dropout(F.relu(self.fc2(h)))
            return torch.sigmoid(self.out(h)).squeeze(1)

    # ------------------------------ tCNNS ------------------------------
    def pool_same(x):                                  # TF max_pool 'SAME', kernel = stride = 3
        Ln = x.shape[-1]
        pad = 3 * ((Ln + 2) // 3) - Ln
        x = F.pad(x, (pad // 2, pad - pad // 2))       # inputs are post-ReLU, so 0-padding = -inf padding
        return F.max_pool1d(x, 3)

    class TCNNS(nn.Module):
        def __init__(self):
            super().__init__()
            self.d1, self.d2, self.d3 = nn.Conv1d(28, 40, 7, padding="same"), nn.Conv1d(40, 80, 7, padding="same"), nn.Conv1d(80, 60, 7, padding="same")
            self.c1, self.c2, self.c3 = nn.Conv1d(1, 40, 7, padding="same"), nn.Conv1d(40, 80, 7, padding="same"), nn.Conv1d(80, 60, 7, padding="same")
            self.fc1, self.fc2, self.fc3 = nn.Linear(60 * (7 + 28), 1024), nn.Linear(1024, 1024), nn.Linear(1024, 1)
            for mod in self.modules():                 # tf.truncated_normal(stddev=0.1), bias 0.1
                if isinstance(mod, (nn.Conv1d, nn.Linear)):
                    nn.init.trunc_normal_(mod.weight, std=0.1, a=-0.2, b=0.2)
                    nn.init.constant_(mod.bias, 0.1)
            for mod in (self.c1, self.fc3):            # these biases use weight_variable in the original
                nn.init.trunc_normal_(mod.bias, std=0.1, a=-0.2, b=0.2)

        def forward(self, l, d):
            s = SMI[d].transpose(1, 2)                 # B x 28 x 188
            for cv in (self.d1, self.d2, self.d3):
                s = pool_same(F.relu(cv(s)))
            c = GEN[l][:, None, :]
            for cv in (self.c1, self.c2, self.c3):
                c = pool_same(F.relu(cv(c)))
            h = torch.cat([s, c], 2).transpose(1, 2).flatten(1)   # concat along length, as tf.concat(axis=1)
            h = F.dropout(F.relu(self.fc1(h)), 0.5, self.training)
            h = F.dropout(F.relu(self.fc2(h)), 0.5, self.training)
            return torch.sigmoid(self.fc3(h)).squeeze(1)

    # ------------------------------ DeepCDR ------------------------------
    A_hat = ADJ + torch.diag_embed(MASK.float())                     # A + I on real atoms
    dinv = A_hat.sum(-1).clamp(min=1e-9).pow(-0.5) * MASK
    A_hat = dinv[:, :, None] * A_hat * dinv[:, None, :]              # D^-1/2 (A + I) D^-1/2

    def kbn(n):                                        # Keras BatchNormalization defaults
        return nn.BatchNorm1d(n, eps=1e-3, momentum=0.01)

    class DeepCDR(nn.Module):
        def __init__(self, units=(256, 256, 256)):
            super().__init__()
            dims = [78, *units, 100]
            self.W = nn.ModuleList(nn.Linear(a, b) for a, b in zip(dims[:-1], dims[1:]))
            self.bn = nn.ModuleList(kbn(b) for b in dims[1:])
            def branch(n):
                return nn.Sequential(nn.Linear(n, 256), nn.Tanh(), kbn(256), nn.Dropout(0.1),
                                     nn.Linear(256, 100), nn.ReLU())
            self.mut = branch(GEN.shape[1])            # adapted: dense branch on the 735 genomic features
            self.gexp = branch(EXP.shape[1])
            self.fc = nn.Linear(300, 300)
            self.cv1, self.cv2, self.cv3 = nn.Conv1d(1, 30, 150), nn.Conv1d(30, 10, 5), nn.Conv1d(10, 5, 5)
            self.out = nn.Linear(30, 1)
            for mod in self.modules():                 # Keras glorot_uniform, zero bias
                if isinstance(mod, (nn.Conv1d, nn.Linear)):
                    nn.init.xavier_uniform_(mod.weight)
                    nn.init.zeros_(mod.bias)

        def forward(self, l, d):
            x, A, m = AF[d], A_hat[d], MASK[d]
            for W, bn in zip(self.W, self.bn):         # GraphConv: A_hat (X W + b), relu, BN, dropout 0.1
                x = F.relu(A @ W(x))
                x = F.dropout(masked_bn(bn, x, m), 0.1, self.training)
            x = x.masked_fill(~m[..., None], -1e9).max(1).values   # GlobalMaxPooling over real atoms
            h = torch.cat([x, self.mut(GEN[l]), self.gexp(EXP[l])], 1)
            h = F.dropout(torch.tanh(self.fc(h)), 0.1, self.training)[:, None, :]
            h = F.max_pool1d(F.relu(self.cv1(h)), 2)
            h = F.max_pool1d(F.relu(self.cv2(h)), 3)
            h = F.max_pool1d(F.relu(self.cv3(h)), 3)
            h = F.dropout(F.dropout(h, 0.1, self.training).flatten(1), 0.2, self.training)
            return self.out(h).squeeze(1)

    cfg = {  # published settings: (class, lr, batch, max epochs, patience or None, selection metric)
        "graphdrp": (GraphDRP, 1e-4, 1024, 300, None, "mse"),
        "tcnns": (TCNNS, 1e-4, 100, 1000, 10, "mse"),
        "deepcdr": (DeepCDR, 1e-3, 64, 100, 10, "pearson"),
    }[model]
    Net, lr, bs, epochs, patience, metric = cfg
    if max_epochs:
        epochs = max_epochs
    net = Net().to(dev)
    opt = torch.optim.Adam(net.parameters(), lr=lr)
    trt, vat = T(tr, torch.long), T(va, torch.long)

    def predict(ix):
        net.eval()
        with torch.no_grad():
            return torch.cat([net(L[ix[j:j + 4096]], D[ix[j:j + 4096]]) for j in range(0, len(ix), 4096)])

    best, best_state, best_ep, wait, hist = None, None, -1, 0, []
    for ep in range(epochs):
        net.train()
        perm = trt[torch.randperm(len(trt), device=dev)]
        tot = 0.0
        for j in range(0, len(perm), bs):
            b = perm[j:j + bs]
            opt.zero_grad()
            loss = F.mse_loss(net(L[b], D[b]), Y[b])
            loss.backward()
            opt.step()
            tot += loss.item() * len(b)
        pv = predict(vat)
        if metric == "mse":
            score = -F.mse_loss(pv, Y[vat]).item()
        else:
            score = float(np.corrcoef(pv.cpu().numpy(), Y[vat].cpu().numpy())[0, 1])
        hist.append((ep, tot / len(trt), score))
        if best is None or score > best:
            best, best_ep, wait = score, ep, 0
            best_state = {kk: v.detach().clone() for kk, v in net.state_dict().items()}
        else:
            wait += 1
            if patience and wait >= patience:
                break
    net.load_state_dict(best_state)
    p = predict(T(te, torch.long)).cpu().numpy().astype(np.float64)
    if sig:                                            # back to LN_IC50: ln x = 10 * logit(y)
        p = np.clip(p, 1e-6, 1 - 1e-6)
        p = 10 * np.log(p / (1 - p))
    log = {"model": model, "split": split, "k": k, "n_train": int(len(tr)), "n_val": int(len(va)),
           "n_test": int(len(te)), "epochs_run": len(hist), "best_epoch": best_ep, "best_val": best,
           "minutes": (time.time() - t0) / 60, "hist": hist}
    np.savez(out_path, te=te, pred_ln=p, log=json.dumps(log))
    if commit:
        commit()
    return {"model": model, "split": split, "k": k, "cached": False, "log": log}


if modal is not None:
    app = modal.App("drb-e17-published-models")
    vol = modal.Volume.from_name("drb-e17", create_if_missing=True)
    image = (modal.Image.debian_slim(python_version="3.11")
             .pip_install("torch==2.5.1", "numpy==1.26.4")
             .add_local_file(INPUTS, "/data/e17_inputs.npz"))

    @app.function(image=image, gpu=["L4", "A10G", "L40S", "T4"], timeout=4 * 3600, volumes={"/vol": vol}, retries=1)
    def train_one(model: str, split: str, k: int, max_epochs: int = 0, tag: str = "", seed_offset: int = 0) -> dict:
        return run_job(model, split, k, max_epochs, tag, seed_offset, commit=vol.commit)


def _entry(models: str = ",".join(MODELS), splits: str = ",".join(SPLITS), smoke: int = 0,
         out: str = "e17_preds.npz", restart: str = ""):
    """--restart "tcnns:random:1,..." reruns runs that collapsed at initialisation with a new seed
    (seed + 1000), saved under the tag r1_ so the collapsed run stays on the volume for the record."""
    jobs = [(m, s, k) for m in models.split(",") for s in splits.split(",") for k in range(5)]
    if smoke:
        jobs = [(m, "random", 0) for m in models.split(",")]
    tag = "smoke_" if smoke else ""
    kw = {"max_epochs": 2, "tag": tag} if smoke else {"tag": tag}
    if restart:
        jobs = [(m, s, int(k)) for m, s, k in (x.split(":") for x in restart.split(","))]
        kw = {"tag": "r1_", "seed_offset": 1000}
        out = "e17_restart.npz"
    res = list(train_one.starmap(jobs, kwargs=kw, return_exceptions=True))
    logs = []
    for r in res:
        if isinstance(r, Exception):
            print("FAILED:", repr(r))
            continue
        lg = r["log"]
        logs.append({k: v for k, v in lg.items() if k != "hist"})
        print(f"{lg['model']:<9}{lg['split']:<7}fold {lg['k']}  epochs {lg['epochs_run']:>3}  best {lg['best_epoch']:>3}"
              f"  val {lg['best_val']:.4f}  {lg['minutes']:.1f} min{'  (cached)' if r['cached'] else ''}")
    with open(out.replace(".npz", "_log.json"), "w") as f:
        json.dump(logs, f, indent=1)
    print(f"wrote {out.replace('.npz', '_log.json')}; predictions are on volume drb-e17 "
          f"(modal volume get drb-e17 / <dir>)")


if modal is not None:
    main = app.local_entrypoint()(_entry)

if __name__ == "__main__":   # local GPU:  python e17_modal.py local tcnns random 1 [tag] [seed_offset]
    import sys
    if len(sys.argv) >= 5 and sys.argv[1] == "local":
        m, sp, kk = sys.argv[2], sys.argv[3], int(sys.argv[4])
        tg = sys.argv[5] if len(sys.argv) > 5 else ""
        so = int(sys.argv[6]) if len(sys.argv) > 6 else 0
        os.makedirs("e17_preds_local", exist_ok=True)
        r = run_job(m, sp, kk, tag=tg, seed_offset=so, inputs=INPUTS, out_dir="e17_preds_local")
        lg = r["log"]
        print(f"{m} {sp} fold {kk}: epochs {lg['epochs_run']} best {lg['best_epoch']} val {lg['best_val']:.4f} {lg['minutes']:.1f} min")
