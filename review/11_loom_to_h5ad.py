"""Convert the pySCENIC input looms (raw counts) to h5ad for decoupler (dcp env has no loompy). pyscenic env."""
import loompy, scipy.sparse as sp, anndata as ad, pandas as pd
D = "/home/roger/Github/Master_thesis/python/"; O = "/home/roger/Itx_anl/Itx_anl/revision2/results/decoupler/"
for lin, d in [("CD8", "totscd8"), ("CD4", "totscd4")]:
    with loompy.connect(D + d + "/filtered.loom", "r", validate=False) as ds:
        X = sp.csr_matrix(ds[:, :].T); cells = ds.ca.CellID; genes = ds.ra.Gene
    a = ad.AnnData(X, obs=pd.DataFrame(index=pd.Index(cells, dtype=str)), var=pd.DataFrame(index=pd.Index(genes, dtype=str)))
    a.var_names_make_unique(); a.write_h5ad(O + f"counts_{lin}.h5ad"); print(lin, a.shape)
