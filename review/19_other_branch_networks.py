"""Review, point 1: regulatory networks of the other major branches (one per destination state). dcp env.
Regulators = branch DARs of SI Figs. 8-9 (stored AUCell, SI Table 12). Targets = pySCENIC targets differentially
expressed between origin and destination cells of the branch (Wilcoxon, BH < 0.05, |log2FC| > 0.25), the same rule
as for Branch 8 (script 15). Output: results/other_branch_network_targets.csv, results/other_branch_network_coherence.csv
"""
import numpy as np, pandas as pd, scanpy as sc, warnings
warnings.filterwarnings("ignore")
R = "/home/roger/Itx_anl/Itx_anl/revision2/"
ENDS = {("CD8", "2"): ("CD8_mem", "CD8_eff"), ("CD8", "9"): ("CD8_mem", "CD8_act"), ("CD8", "10"): ("CD8_act", "CD8_ex"),
        ("CD4", "1"): ("Naive", "Treg"), ("CD4", "2"): ("Naive", "Th17"), ("CD4", "4"): ("Naive", "Tfh")}
pt = pd.read_csv(R + "results/branch_pseudotime.csv", dtype={"branch": str}); pt = pt[pt.dataset == "SCC"]
rows, coh = [], []
for lin in ["CD8", "CD4"]:
    net = pd.read_csv(R + f"results/decoupler/regulon_net_{lin}.csv", keep_default_na=False)
    a = sc.read_h5ad(R + f"results/decoupler/counts_{lin}.h5ad"); sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    dars = pd.read_csv(R + f"results/branch_dars_{lin}.csv", dtype={"branch": str})
    for (l, br), (o, d) in ENDS.items():
        if l != lin: continue
        s = pt[(pt.lineage == lin) & (pt.branch == br) & pt.state.isin([o, d]) & pt.cell.isin(a.obs_names)]
        x = a[a.obs_names.get_indexer(s.cell)].copy(); x.obs["state"] = pd.Categorical(s.state.values)
        sc.tl.rank_genes_groups(x, "state", groups=[d], reference=o, method="wilcoxon")
        de = sc.get.rank_genes_groups_df(x, d).set_index("names")[["logfoldchanges", "pvals_adj", "scores"]].set_axis(["lfc", "padj", "score"], axis=1)
        sig = de[(de.padj < 0.05) & (de.lfc.abs() > 0.25)]
        D = dars[(dars.branch == br) & dars.DAR]
        for r in D.itertuples():
            t = sig.reindex(net[net.source == r.regulon].target).dropna(); sg = np.sign(r.delta_z)
            coh.append(dict(lineage=lin, branch=br, label=r.label, condition=r.condition, regulon=r.regulon.replace("(+)", ""), delta_z=r.delta_z,
                            n_DE_targets=len(t), pct_same_direction=100 * np.mean(np.sign(t.lfc) == sg) if len(t) else np.nan))
            for g, y in t.iterrows():
                rows.append(dict(lineage=lin, branch=br, label=r.label, condition=r.condition, regulon=r.regulon.replace("(+)", ""), target=g,
                                 regulon_delta_z=r.delta_z, target_log2FC=y.lfc, target_padj=y.padj, target_score=y.score))
        print(lin, br, len(s), "cells |", len(D), "DARs |", len(sig), "DE genes")
pd.DataFrame(rows).to_csv(R + "results/other_branch_network_targets.csv", index=False)
pd.DataFrame(coh).to_csv(R + "results/other_branch_network_coherence.csv", index=False)
