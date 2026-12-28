"""Rebuild SCC CD8 regulons from the pySCENIC motif table and check they reproduce the stored AUC."""
import pickle, numpy as np, pandas as pd, loompy
from pyscenic.transform import df2regulons
from pyscenic.utils import load_motifs
from pyscenic.aucell import aucell
D = "/home/roger/Github/Master_thesis/python/totscd8/"
R = "/home/roger/Itx_anl/Itx_anl/revision2/results/bcc/"
regs = df2regulons(load_motifs(D + "regulons.csv"))
print(len(regs), "regulons")
pickle.dump(regs, open(R + "scc_cd8_regulons.pkl", "wb"))
pd.DataFrame([(r.name, g) for r in regs for g in r.gene2weight], columns=["regulon", "gene"]).to_csv(R + "scc_cd8_regulon_genes.csv", index=False)
stored = pd.read_csv(D + "auc_mtx.csv", index_col=0)
with loompy.connect(D + "filtered.loom", "r", validate=False) as ds:
    rng = np.random.default_rng(0); idx = np.sort(rng.choice(ds.shape[1], 1500, replace=False))
    ex = pd.DataFrame(ds[:, idx].T, index=ds.ca.CellID[idx], columns=ds.ra.Gene)
auc = aucell(ex, regs, num_workers=8, seed=0)
common = auc.columns.intersection(stored.columns)
print("regulons in common with stored AUC:", len(common), "of", stored.shape[1])
r = [np.corrcoef(auc[c], stored.loc[auc.index, c])[0, 1] for c in common]
print("per-regulon Pearson r (recomputed vs stored): median %.4f, min %.4f" % (np.nanmedian(r), np.nanmin(r)))
