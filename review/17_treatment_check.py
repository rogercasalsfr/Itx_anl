"""Review, point 2, CD4+ side, and check of the treatment DARs behind Figs. 3C/5C (SI Tables 6 and 11). dcp env.
1. CD4 state composition per patient x condition (GEO labels).
2. CD4 treatment effects named in the text, pooled and within each patient (>= 30 cells per condition).
3. POST vs PRE DARs per state, each P value matched to its own regulon. delta_z = POST - PRE (positive = higher after therapy).
   Welch t-test, BH over all regulons of the state, DAR = padj < 0.05 and |mean delta_z| > 0.5.
Outputs: results/cd4_composition_per_patient.csv, results/cd4_treatment_per_patient.csv, results/treatment_dars_corrected.csv"""
import numpy as np, pandas as pd
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests
R = "/home/roger/Itx_anl/Itx_anl/revision2/"; M = "/home/roger/Github/Master_thesis/"
PAT = ["su010", "su011", "su013", "su014"]; MIN = 30
CD4 = ["Naive", "Treg", "Tfh", "Th17"]
geo = pd.read_csv(M + "GSE123813_scc_metadata.txt.gz", sep="\t").set_index("cell.id")

c = geo[geo.cluster.isin(CD4)].groupby(["treatment", "patient", "cluster"]).size().unstack(fill_value=0)[CD4]
out = c.copy(); out["n"] = c.sum(axis=1)
for s in CD4: out[s + "_pct"] = (100 * c[s] / out.n).round(1)
out.reset_index().to_csv(R + "results/cd4_composition_per_patient.csv", index=False)

NAMED = {"Naive": ["YY1", "SMAD3"], "Treg": ["FOXP3", "FOXO1"], "Tfh": ["ETS1", "IRF7", "IRF9"], "Th17": ["SOX4"]}
rows, allr = [], []
for lin, states in [("CD8", ["CD8_mem", "CD8_act", "CD8_ex", "CD8_eff"]), ("CD4", CD4)]:
    a = pd.read_csv(M + f"python/tots{lin.lower()}/auc_mtx.csv", index_col=0); a = a.loc[:, a.std() > 0]
    z = (a - a.mean()) / a.std(); m = geo.loc[z.index]
    for st in states:
        pre, post = z[(m.cluster == st) & (m.treatment == "pre")], z[(m.cluster == st) & (m.treatment == "post")]
        d = pd.DataFrame({"lineage": lin, "state": st, "regulon": z.columns, "n_PRE": len(pre), "n_POST": len(post),
                          "delta_z_POST_minus_PRE": (post.mean() - pre.mean()).values,
                          "p": ttest_ind(post, pre, equal_var=False).pvalue})
        d["padj_BH"] = multipletests(np.nan_to_num(d.p, nan=1.0), method="fdr_bh")[1]
        d["DAR"] = (d.padj_BH < 0.05) & (d.delta_z_POST_minus_PRE.abs() > 0.5)
        allr.append(d.sort_values("delta_z_POST_minus_PRE"))
        if lin == "CD4":
            for r in NAMED[st]:
                k = r + "(+)"; o = {"state": st, "regulon": r, "all": post[k].mean() - pre[k].mean()}
                for p in PAT:
                    x, y = pre[k][m.patient[pre.index] == p], post[k][m.patient[post.index] == p]
                    o[p] = y.mean() - x.mean() if min(len(x), len(y)) >= MIN else np.nan
                rows.append(o)
t = pd.DataFrame(rows).round(2); t.to_csv(R + "results/cd4_treatment_per_patient.csv", index=False)
A = pd.concat(allr); A.to_csv(R + "results/treatment_dars_corrected.csv", index=False)
print(out.to_string()); print(t.to_string()); print(A.groupby(["lineage", "state"]).DAR.sum())
q = [("CD8_mem", "EOMES"), ("CD8_mem", "STAT5A"), ("CD8_act", "JUN"), ("CD8_act", "FOS"), ("CD8_ex", "EOMES"), ("CD8_ex", "TCF7"),
     ("CD8_ex", "NFATC2"), ("Naive", "YY1"), ("Naive", "SMAD3"), ("Treg", "FOXP3"), ("Treg", "FOXO1"), ("Tfh", "ETS1"), ("Tfh", "IRF7"), ("Tfh", "IRF9"), ("Th17", "SOX4")]
print(pd.concat([A[(A.state == s) & (A.regulon == r + "(+)")] for s, r in q]).to_string())
