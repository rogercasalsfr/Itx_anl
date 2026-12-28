"""AUCell for every BCC cell that GEO labels CD8 (cluster CD8_*) and that 08/14a did not score. pyscenic env."""
import pickle, pandas as pd, scipy.io
from pyscenic.aucell import aucell
B = "/home/roger/Itx_anl/Itx_anl/revision2/results/bcc/"
regs = pickle.load(open(B + "scc_cd8_regulons.pkl", "rb"))
m = scipy.io.mmread(B + "bcc_cd8_counts.mtx").tocsc(); genes = open(B + "bcc_cd8_genes.txt").read().split()
meta = pd.read_csv(B + "bcc_cd8_meta.csv")
done = set(pd.read_csv(B + "auc_bcc.csv", index_col=0, usecols=[0]).index) | \
       set(pd.read_csv(B + "auc_bcc_extra_branch_cells.csv", index_col=0, usecols=[0]).index)
keep = (meta.cluster.str.startswith("CD8") & ~meta.cell.isin(done)).values
print("GEO-CD8 cells still unscored:", keep.sum())
ex = pd.DataFrame(m[:, keep].T.toarray(), index=meta.cell[keep], columns=genes)
aucell(ex, regs, num_workers=12, seed=0).to_csv(B + "auc_bcc_extra_geo_cd8.csv")
