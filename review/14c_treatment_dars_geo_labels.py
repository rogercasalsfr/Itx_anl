"""Point 3, treatment-associated DARs (POST vs PRE within each CD8 state), SCC vs BCC, with the SAME rules in
both datasets: GEO state labels, all GEO-CD8 cells scored (08 used the BCC Seurat ident and CD8-ident cells only).
Rule as in the manuscript: |median z difference| > 0.5, t-test BH < 0.05. dcp env.
Output: results/bcc/bcc_vs_scc_treatment_dar_overlap_geo.csv"""
import numpy as np, pandas as pd
from scipy.stats import ttest_ind, fisher_exact
from statsmodels.stats.multitest import multipletests
R = "/home/roger/Itx_anl/Itx_anl/revision2/"; B = R + "results/bcc/"
zs = lambda a: (lambda b: (b - b.mean()) / b.std())(a.loc[:, a.std() > 0])
ab = pd.concat([pd.read_csv(B + f, index_col=0) for f in ["auc_bcc.csv", "auc_bcc_extra_branch_cells.csv", "auc_bcc_extra_geo_cd8.csv"]])
bm = pd.read_csv(B + "bcc_cd8_meta.csv").set_index("cell")
ab = ab.loc[ab.index.isin(bm.index[bm.cluster.str.startswith("CD8")])]     # GEO-CD8 cells only
sm = pd.read_csv(R + "results/cd8_cells_umap_patient.csv").set_index("cell")
z = {"SCC": zs(pd.read_csv(B + "auc_scc_rescored.csv", index_col=0)), "BCC": zs(ab)}
U = z["SCC"].columns.intersection(z["BCC"].columns); z = {k: v[U] for k, v in z.items()}
state = {"SCC": sm.state.str.replace("CD8_Naive", "CD8_naive"), "BCC": bm.cluster}
cond = {"SCC": sm.condition, "BCC": bm.treatment}
print("BCC GEO-CD8 cells scored:", len(z["BCC"]))


def cd(ds, st):
    c = z[ds].index.intersection(state[ds].index); s, k = state[ds].loc[c], cond[ds].loc[c]
    pre, post = z[ds].loc[c[(s == st) & (k == "pre")]], z[ds].loc[c[(s == st) & (k == "post")]]
    p = np.array([ttest_ind(post[r], pre[r]).pvalue for r in U])
    df = pd.DataFrame({"delta_z": (post.median() - pre.median()).values,
                       "padj": multipletests(np.nan_to_num(p, nan=1.0), method="fdr_bh")[1]}, index=U)
    df["DAR"] = (df.padj < 0.05) & (df.delta_z.abs() > 0.5); df.attrs["n"] = (len(pre), len(post)); return df


rows = []
for st in ["CD8_mem", "CD8_act", "CD8_ex", "CD8_eff"]:
    a, b = cd("SCC", st), cd("BCC", st)
    if min(a.attrs["n"] + b.attrs["n"]) < 30: continue
    A, Bs = set(a.index[a.DAR]), set(b.index[b.DAR]); sh = A & Bs
    odds, p = fisher_exact([[len(sh), len(A - Bs)], [len(Bs - A), len(U) - len(A | Bs)]], alternative="greater")
    conc = 100 * np.mean([np.sign(a.delta_z[r]) == np.sign(b.delta_z[r]) for r in sh]) if sh else np.nan
    rows.append(dict(state=st, SCC_pre_post=a.attrs["n"], BCC_pre_post=b.attrs["n"], n_SCC=len(A), n_BCC=len(Bs),
                     shared=len(sh), odds_ratio=round(odds, 2), fisher_p=p, concordance_pct=conc,
                     EOMES_SCC=round(a.delta_z["EOMES(+)"], 2), EOMES_BCC=round(b.delta_z["EOMES(+)"], 2),
                     shared_regulons=", ".join(sorted(r.replace("(+)", "") for r in sh))))
o = pd.DataFrame(rows); o.to_csv(B + "bcc_vs_scc_treatment_dar_overlap_geo.csv", index=False)
print(o.to_string(index=False))
