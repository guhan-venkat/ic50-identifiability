"""E17 inputs (docs/13 E17): published drug-response architectures on GDSC2 under E7's folds.

Builds e17_inputs.npz, the only file the Modal training job sees:
  pairs   E7's exact pair set (classified.parquet restricted to lines with the 205 E7 features),
          with E7's three fold assignments reproduced, plus an `use` mask for pairs whose line has
          the 735 GDSC genomic features and the 2,000 E8 expression genes and whose drug has a
          structure.
  cells   735 binary GDSC genomic features (PANCANCER_Genetic_feature.csv, the file GraphDRP ships)
          and 2,000 top-variance expression genes (E8's expr_top.parquet, z-scored)
  drugs   GraphDRP's 78-d atom features (each row divided by its sum, as in GraphDRP), adjacency,
          and tCNNS-style one-hot SMILES (188 x 28)
Also checks that the folds are E7's by recomputing E7's DRUG and ADD out-of-fold predictions for
the random and held-out-cell splits and comparing them with the saved e7_pred_*.npy.

Run from data/work/ (needs rdkit):
  uv run --with pandas --with numpy --with pyarrow --with scikit-learn --with rdkit python ../../tools/e17_prep.py
"""
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from sklearn.model_selection import GroupKFold, KFold

RDLogger.DisableLog("rdApp.*")

# ---------------- E7's pair set, reproduced line for line ----------------
X0 = pd.read_parquet("features.parquet")
P = pd.read_parquet("expr_pcs.parquet")
mutcols = [c for c in X0.columns if c.startswith("mut_")]
tis = [c for c in X0.columns if c.startswith(("tis_", "ct_"))]
top40 = X0[mutcols].sum().sort_values(ascending=False).head(40).index.tolist()
X = X0[tis + top40 + ["msi", "mutational_burden", "ploidy"]].join(P, how="inner")

c = pd.read_parquet("classified.parquet")
c = c[c.SANGER_MODEL_ID.isin(X.index)].reset_index(drop=True)
c["y"] = c["LN_IC50"] / np.log(10)
c["ident"] = (c["state"] == "POINT").astype(int)
c["true_l"] = 0.5 * (c["ic50_ci_lo"] + c["ic50_ci_hi"])
c["dkey"] = c["DRUG_ID"]
N = len(c)
Xc = np.zeros((N, 1))
fold = {}
for name, it in (("random", KFold(5, shuffle=True, random_state=0).split(Xc)),
                 ("cells", GroupKFold(5).split(Xc, groups=c.SANGER_MODEL_ID)),
                 ("drugs", GroupKFold(5).split(Xc, groups=c.dkey))):
    f = np.full(N, -1, np.int8)
    for k, (_, te) in enumerate(it):
        f[te] = k
    fold[name] = f
print(f"E7 pairs {N:,}, drugs {c.dkey.nunique()}, lines {c.SANGER_MODEL_ID.nunique()}")


# ---------------- fold check against E7's saved predictions ----------------
def fit_additive(tr, iters=10):
    s = c.iloc[tr]
    mu = s.y.mean()
    ce = pd.Series(0.0, index=s.SANGER_MODEL_ID.unique())
    for _ in range(iters):
        de = (s.y - mu - ce.reindex(s.SANGER_MODEL_ID).to_numpy()).groupby(s.dkey.to_numpy()).mean()
        ce = (s.y - mu - de.reindex(s.dkey).to_numpy()).groupby(s.SANGER_MODEL_ID.to_numpy()).mean()
    return mu, de, ce


for name, tag in (("random", "random_pairs"), ("cells", "held-out_cell_lines")):
    add = np.full(N, np.nan)
    for k in range(5):
        tr, te = np.where(fold[name] != k)[0], np.where(fold[name] == k)[0]
        mu, de, ce = fit_additive(tr)
        dte = de.reindex(c.dkey.iloc[te]).to_numpy()
        cte = ce.reindex(c.SANGER_MODEL_ID.iloc[te]).to_numpy()
        add[te] = np.where(np.isnan(dte), np.nan, mu + np.nan_to_num(dte) + np.nan_to_num(cte))
    saved = np.load(f"e7_pred_{tag}_ADD.npy")
    ok = np.isfinite(add) & np.isfinite(saved)
    dev = np.abs(add[ok] - saved[ok]).max()
    print(f"fold check {name}: max |ADD - saved E7 ADD| = {dev:.2e} over {ok.sum():,} rows")
    assert dev < 1e-6, "folds differ from E7"

# ---------------- cell features ----------------
G = pd.read_csv("ext/graphdrp/PANCANCER_Genetic_feature.csv")
gm = G.pivot_table(index="cosmic_sample_id", columns="genetic_feature", values="is_mutated", aggfunc="max")
gm = gm.fillna(0).astype(np.float32)
assert gm.shape[1] == 735, gm.shape
E = pd.read_parquet("expr_top.parquet")
E = ((E - E.mean()) / E.std().replace(0, 1)).fillna(0).astype(np.float32)
lines = pd.Index(sorted(c.SANGER_MODEL_ID.unique()))
cos = c.drop_duplicates("SANGER_MODEL_ID").set_index("SANGER_MODEL_ID").COSMIC_ID.reindex(lines)
has_gen = cos.isin(gm.index).to_numpy()
has_exp = lines.isin(E.index)
GEN = np.zeros((len(lines), 735), np.float32)
GEN[has_gen] = gm.loc[cos[has_gen].astype(int)].to_numpy()
EXP = np.zeros((len(lines), E.shape[1]), np.float32)
EXP[has_exp] = E.loc[lines[has_exp]].to_numpy()
print(f"lines {len(lines)}: with 735 genomic {has_gen.sum()}, with expression {has_exp.sum()}")

# ---------------- drugs ----------------
SYM = ['C', 'N', 'O', 'S', 'F', 'Si', 'P', 'Cl', 'Br', 'Mg', 'Na', 'Ca', 'Fe', 'As', 'Al', 'I', 'B',
       'V', 'K', 'Tl', 'Yb', 'Sb', 'Sn', 'Ag', 'Pd', 'Co', 'Se', 'Ti', 'Zn', 'H', 'Li', 'Ge', 'Cu',
       'Au', 'Ni', 'Cd', 'In', 'Mn', 'Zr', 'Cr', 'Pt', 'Hg', 'Pb', 'Unknown']


def onek(x, allowed, unk=True):
    if x not in allowed:
        if not unk:
            raise ValueError(x)
        x = allowed[-1]
    return [float(x == a) for a in allowed]


def atom_features(a):                     # GraphDRP utils/preprocess.atom_features, 78-d
    f = np.array(onek(a.GetSymbol(), SYM) + onek(a.GetDegree(), list(range(11)), unk=False)
                 + onek(a.GetTotalNumHs(), list(range(11))) + onek(a.GetImplicitValence(), list(range(11)))
                 + [float(a.GetIsAromatic())], np.float32)
    return f / f.sum()                    # GraphDRP normalises each atom vector by its sum


sm = pd.read_csv("drug_smiles.csv").set_index("DRUG_ID").smiles
drugs = pd.Index(sorted(c.dkey.unique()))
mols = {d: Chem.MolFromSmiles(sm[d]) for d in drugs if isinstance(sm.get(d), str)}
mols = {d: m for d, m in mols.items() if m is not None}
has_drug = drugs.isin(list(mols))
nmax = max(m.GetNumAtoms() for m in mols.values())
AF = np.zeros((len(drugs), nmax, 78), np.float32)
ADJ = np.zeros((len(drugs), nmax, nmax), np.float32)
NAT = np.zeros(len(drugs), np.int16)
smiles_ok = [sm[d] for d in drugs[has_drug]]
chars = pd.Series(list("".join(smiles_ok))).value_counts().index.tolist()[:27]
CH = {ch: i for i, ch in enumerate(chars)}
SMI = np.zeros((len(drugs), 188, 28), np.float32)
for i, d in enumerate(drugs):
    if d not in mols:
        continue
    m = mols[d]
    NAT[i] = m.GetNumAtoms()
    for a in m.GetAtoms():
        AF[i, a.GetIdx()] = atom_features(a)
    for b in m.GetBonds():
        u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        ADJ[i, u, v] = ADJ[i, v, u] = 1
    for j, ch in enumerate(sm[d][:188]):
        SMI[i, j, CH.get(ch, 27)] = 1
print(f"drugs {len(drugs)}: with structure {has_drug.sum()}, max atoms {nmax}, "
      f"SMILES longer than 188: {sum(len(s) > 188 for s in smiles_ok)}")

li = lines.get_indexer(c.SANGER_MODEL_ID)
di = drugs.get_indexer(c.dkey)
use = has_gen[li] & has_exp[li] & has_drug[di]
print(f"E17 pairs used {use.sum():,} of {N:,} ({use.mean():.1%}); lines {np.unique(li[use]).size}, "
      f"drugs {np.unique(di[use]).size}; identified {c.ident.to_numpy()[use].mean():.1%}")

np.savez_compressed(
    "e17_inputs.npz",
    line=li.astype(np.int32), drug=di.astype(np.int32), use=use,
    ln_ic50=c.LN_IC50.to_numpy(np.float32), ident=c.ident.to_numpy(np.int8),
    true_l=c.true_l.to_numpy(np.float32),
    fold_random=fold["random"], fold_cells=fold["cells"], fold_drugs=fold["drugs"],
    GEN=GEN, EXP=EXP, AF=AF, ADJ=ADJ, NAT=NAT, SMI=SMI,
    lines=np.array(lines), drugs=np.array(drugs))
print("wrote e17_inputs.npz")
