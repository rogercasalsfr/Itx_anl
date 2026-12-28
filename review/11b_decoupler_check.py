"""Independent check of the branch DARs (point 1) with decoupler.

Same cells (Monocle 3 branch cells, same pseudotime) and same pySCENIC regulons (identical target genes),
but a different scoring method and a different test:
  - scoring: decoupler ULM (univariate linear model of log-normalized expression on regulon membership),
    instead of AUCell (rank-based enrichment);
  - test: dc.tl.rankby_order (distance correlation with pseudotime, t-test, BH), the test used in the
    pseudotime protocol, instead of origin-vs-destination Wilcoxon.
Three comparisons per branch, each against the AUCell Wilcoxon DARs of results/branch_dars_{lin}.csv:
  A. ULM + same Wilcoxon rule  -> does the scoring method change the answer?
  B. AUCell + dcor             -> does the test change the answer?
  C. ULM + dcor                -> fully independent (decoupler-only) pipeline.
Run in the dcp env. Outputs in results/decoupler/.
"""
import sys, importlib.util, dcor
import numpy as np, pandas as pd, scanpy as sc, decoupler as dc, anndata as ad
from scipy.stats import fisher_exact, spearmanr

R = "/home/roger/Itx_anl/Itx_anl/revision2/"
O = R + "results/decoupler/"
D = {"CD8": "/home/roger/Github/Master_thesis/python/totscd8/", "CD4": "/home/roger/Github/Master_thesis/python/totscd4/"}
spec = importlib.util.spec_from_file_location("s02", R + "scripts/02_branch_dars_heatmaps.py")
s02 = importlib.util.module_from_spec(spec); spec.loader.exec_module(s02)   # reuse ENDS, branch_dars()
# rankby_order's "stat" is the t statistic of the dcor t-test; with thousands of cells almost every regulon has
# padj < 0.05. So decoupler hits are taken threshold-free: the N regulons with the highest distance correlation
# (padj < 0.05), N = number of AUCell DARs of that branch. The distance correlation itself (0-1) is added.


def zscore(df):
    return (df - df.mean()) / df.std(ddof=0).replace(0, 1)


def overlap(a, b, universe, dir_a=None, dir_b=None):
    a, b = set(a), set(b); sh = a & b
    t = [[len(sh), len(a - b)], [len(b - a), len(universe) - len(a | b)]]
    odds, p = fisher_exact(t, alternative="greater")
    conc = np.nan if dir_a is None or not sh else 100 * np.mean([dir_a[r] == dir_b[r] for r in sh])
    return dict(n_ref=len(a), n_alt=len(b), shared=len(sh), pct_ref_recovered=100 * len(sh) / max(len(a), 1),
                jaccard=len(sh) / max(len(a | b), 1), fisher_p=p, direction_concordance_pct=conc)


def main(lin):
    a = sc.read_h5ad(O + f"counts_{lin}.h5ad")   # raw counts of the pySCENIC input loom (11_loom_to_h5ad.py)
    sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    net = pd.read_csv(O + f"regulon_net_{lin}.csv")
    dc.mt.ulm(data=a, net=net, tmin=5)
    ulm = dc.pp.get_obsm(a, key="score_ulm").to_df()
    ulm.to_csv(O + f"ulm_scores_{lin}.csv.gz")
    auc = pd.read_csv(D[lin] + "auc_mtx.csv", index_col=0)
    regs = sorted(set(ulm.columns) & set(auc.columns))
    zu, za = zscore(ulm[regs]), zscore(auc.loc[ulm.index.intersection(auc.index), regs])
    print(lin, "regulons scored by both:", len(regs), "| cells:", len(zu))
    ref = pd.read_csv(R + f"results/branch_dars_{lin}.csv", dtype={"branch": str})
    pt = pd.read_csv(R + "results/branch_pseudotime.csv", dtype={"branch": str})
    pt = pt[(pt.dataset == "SCC") & (pt.lineage == lin) & np.isfinite(pt.pseudotime)]
    rows, per_reg = [], []
    for br, sub in pt.groupby("branch", sort=False):
        sub = sub[sub.cell.isin(zu.index) & sub.cell.isin(za.index)].sort_values("pseudotime")
        r = ref[(ref.branch == br) & ref.regulon.isin(regs)].set_index("regulon")
        dars = r.index[r.DAR]; dir_ref = r.direction.to_dict()
        u = s02.branch_dars(zu, sub, lin, br).set_index("regulon")          # A: ULM + Wilcoxon
        res = {}
        for name, z in [("AUCell", za), ("ULM", zu)]:                          # B, C: dcor along pseudotime
            x = ad.AnnData(z.loc[sub.cell].values, obs=pd.DataFrame({"pt": sub.pseudotime.values}, index=sub.cell.values),
                           var=pd.DataFrame(index=regs))
            d = dc.tl.rankby_order(x, order="pt", stat="dcor").set_index("name")
            rho = {g: spearmanr(sub.pseudotime.values, x[:, g].X.ravel()).statistic for g in regs}
            d["rho"] = pd.Series(rho); d["direction"] = np.where(d.rho > 0, "up", "down")
            d = d.rename(columns={"stat": "dcor_t"})
            d["stat"] = pd.Series({g: dcor.distance_correlation(x[:, g].X.ravel(), sub.pseudotime.values, method="avl")
                                   for g in regs})
            top = d[d.padj < 0.05].stat.nlargest(len(dars)).index
            d["hit"] = d.index.isin(top)
            res[name] = d
        cmp = {"A_ULM_wilcoxon": (u.index[u.DAR], u.direction.to_dict()),
               "B_AUCell_dcor": (res["AUCell"].index[res["AUCell"].hit], res["AUCell"].direction.to_dict()),
               "C_ULM_dcor": (res["ULM"].index[res["ULM"].hit], res["ULM"].direction.to_dict())}
        for k, (hits, dirs) in cmp.items():
            rows.append(dict(lineage=lin, branch=br, label=sub.label.iloc[0], n_cells=len(sub), comparison=k,
                             **overlap(dars, hits, regs, dir_ref, dirs)))
        # rank agreement of the effect sizes over all regulons
        rows[-3]["spearman_effect"] = spearmanr(r.delta_z, u.delta_z.loc[r.index]).statistic
        rows[-2]["spearman_effect"] = spearmanr(r.delta_z.abs(), res["AUCell"].stat.loc[r.index]).statistic
        rows[-1]["spearman_effect"] = spearmanr(r.delta_z.abs(), res["ULM"].stat.loc[r.index]).statistic
        pr = pd.DataFrame({"lineage": lin, "branch": br, "regulon": r.index, "aucell_delta_z": r.delta_z.values,
                           "aucell_DAR": r.DAR.values, "ulm_delta_z": u.delta_z.loc[r.index].values,
                           "ulm_padj": u.padj.loc[r.index].values, "ulm_DAR": u.DAR.loc[r.index].values,
                           "aucell_dcor": res["AUCell"].stat.loc[r.index].values,
                           "aucell_dcor_padj": res["AUCell"].padj.loc[r.index].values,
                           "aucell_rho": res["AUCell"].rho.loc[r.index].values,
                           "ulm_dcor": res["ULM"].stat.loc[r.index].values,
                           "ulm_dcor_padj": res["ULM"].padj.loc[r.index].values,
                           "ulm_rho": res["ULM"].rho.loc[r.index].values})
        per_reg.append(pr)
        print(lin, br, sub.label.iloc[0], len(sub), "cells | DARs", len(dars), "|",
              " ".join(f"{k[:1]}:{v['shared']}/{len(dars)} ({v['pct_ref_recovered']:.0f}%)" for k, v in
                       [(rw["comparison"], rw) for rw in rows[-3:]]), flush=True)
    return pd.DataFrame(rows), pd.concat(per_reg)


if __name__ == "__main__":
    lins = sys.argv[1:] or ["CD8", "CD4"]
    out = [main(l) for l in lins]
    s = pd.concat([o[0] for o in out]); p = pd.concat([o[1] for o in out])
    tag = "" if len(lins) == 2 else "_" + "_".join(lins)
    s.to_csv(O + f"decoupler_agreement_summary{tag}.csv", index=False)
    p.to_csv(O + f"decoupler_per_regulon{tag}.csv", index=False)
