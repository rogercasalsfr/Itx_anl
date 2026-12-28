"""AUCell for the BCC branch cells that script 08 did not score (GEO calls them CD8, the BCC Seurat ident
calls them Naive/Th17/Treg/Tfh). AUCell is per-cell, so these scores are directly comparable. pyscenic env."""
import pickle, numpy as np, pandas as pd, scipy.io
from pyscenic.aucell import aucell
R = "/home/roger/Itx_anl/Itx_anl/revision2/"; B = R + "results/bcc/"
regs = pickle.load(open(B + "scc_cd8_regulons.pkl", "rb"))
m = scipy.io.mmread(B + "bcc_cd8_counts.mtx").tocsc(); genes = open(B + "bcc_cd8_genes.txt").read().split()
meta = pd.read_csv(B + "bcc_cd8_meta.csv"); done = pd.read_csv(B + "auc_bcc.csv", index_col=0, usecols=[0]).index
pt = pd.read_csv(R + "results/branch_pseudotime.csv"); want = set(pt[pt.dataset == "BCC"].cell) - set(done)
keep = meta.cell.isin(want).values
print("extra cells to score:", keep.sum(), "of", len(want), "unscored branch cells (rest not in the count matrix)")
ex = pd.DataFrame(m[:, keep].T.toarray(), index=meta.cell[keep], columns=genes)
aucell(ex, regs, num_workers=12, seed=0).to_csv(B + "auc_bcc_extra_branch_cells.csv")
