"""Review, point 1: regulon dynamics along each Monocle 3 branch.

Branch DAR (differentially activated regulon) = same logic as the branch DEGs of
Fig. 2C/4C: within the cells of one branch, compare the origin state against the
destination state. Regulon activity = pySCENIC AUC, z-scored per regulon over all
cells of the lineage (as in Fig. 3/5). Two-sided Wilcoxon rank-sum, BH correction
per branch; DAR if adj. P < 0.05 and |mean z(dest) - mean z(origin)| > 0.5.
Spearman rho of activity vs pseudotime is reported as supporting evidence.

Outputs: results/branch_dars_{CD8,CD4}.csv, figures/SI_regulon_heatmaps_{CD8,CD4}.{png,pdf}
"""
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from scipy.stats import mannwhitneyu, spearmanr
from scipy.cluster.hierarchy import linkage, leaves_list
from statsmodels.stats.multitest import multipletests

R = "/home/roger/Itx_anl/Itx_anl/revision2/"
AUC = {"CD8": "/home/roger/Github/Master_thesis/python/totscd8/auc_mtx.csv",
       "CD4": "/home/roger/Github/Master_thesis/python/totscd4/auc_mtx.csv"}
# origin -> destination state of each branch (labels as in the GEO metadata)
ENDS = {
    ("CD8", "1"): ("CD8_naive", "CD8_mem"), ("CD8", "2"): ("CD8_mem", "CD8_eff"),
    ("CD8", "3"): ("CD8_mem", "CD8_act"), ("CD8", "4"): ("CD8_act", "CD8_ex"),
    ("CD8", "5"): ("CD8_act", "CD8_ex"), ("CD8", "6"): ("CD8_ex", "CD8_ex_act"),
    ("CD8", "7"): ("CD8_ex", "CD8_ex"), ("CD8", "8"): ("CD8_mem", "CD8_ex"),
    ("CD8", "9"): ("CD8_mem", "CD8_act"), ("CD8", "10"): ("CD8_act", "CD8_ex"),
    ("CD4", "1"): ("Naive", "Treg"), ("CD4", "2"): ("Naive", "Th17"),
    ("CD4", "3"): ("Naive", "Tfh"), ("CD4", "4"): ("Naive", "Tfh"),
    ("CD4", "5"): ("Naive", "Treg"),
}
STATE_COL = {"CD8_naive": "#8dd3c7", "CD8_mem": "#4c72b0", "CD8_eff": "#55a868",
             "CD8_act": "#dd8452", "CD8_ex": "#c44e52", "CD8_ex_act": "#8172b3",
             "Naive": "#8dd3c7", "Treg": "#c44e52", "Th17": "#dd8452", "Tfh": "#4c72b0"}
MIN_DELTA, ALPHA = 0.5, 0.05


def split_ex_to_ex(sub):
    """Branch 7 goes exhausted -> exhausted: origin/destination = first/last pseudotime third."""
    q1, q2 = sub.pseudotime.quantile([1 / 3, 2 / 3])
    return sub.pseudotime <= q1, sub.pseudotime >= q2


def branch_dars(z, sub, lin, br):
    o, d = ENDS[(lin, br)]
    if o == d:
        is_o, is_d = split_ex_to_ex(sub)
    else:
        is_o, is_d = sub.state.eq(o), sub.state.eq(d)
    zo, zd = z.loc[sub.cell[is_o]], z.loc[sub.cell[is_d]]
    zb = z.loc[sub.cell]
    rows = []
    for reg in z.columns:
        p = mannwhitneyu(zd[reg], zo[reg]).pvalue
        rho = np.nan if zb[reg].nunique() < 2 else spearmanr(sub.pseudotime.values, zb[reg].values).statistic
        rows.append((reg, zd[reg].mean() - zo[reg].mean(), p, rho))
    df = pd.DataFrame(rows, columns=["regulon", "delta_z", "p", "rho_pseudotime"])
    df["p"] = df.p.fillna(1.0)
    df["padj"] = multipletests(df.p, method="fdr_bh")[1]
    df["DAR"] = (df.padj < ALPHA) & (df.delta_z.abs() > MIN_DELTA)
    df["direction"] = np.where(df.delta_z > 0, "up", "down")
    df.insert(0, "n_origin", len(zo)); df.insert(1, "n_dest", len(zd))
    return df


def spread(pos, gap, lo, hi):
    """Push sorted label positions apart to at least `gap`, keeping them in [lo, hi]."""
    pos = np.array(pos, float)
    for _ in range(200):
        for i in range(1, len(pos)):
            if pos[i] - pos[i - 1] < gap:
                pos[i] = pos[i - 1] + gap
        if pos[-1] > hi:
            pos[-1] = hi
            for i in range(len(pos) - 2, -1, -1):
                if pos[i + 1] - pos[i] < gap:
                    pos[i] = pos[i + 1] - gap
        if pos[0] >= lo:
            break
        pos[0] = lo
    return pos


def label_rows(ax, names, dars, max_labels=28):
    """Label the regulons with the largest change; labels are spread out and joined to their row by a line."""
    n = len(names)
    if n <= max_labels:
        idx = list(range(n))
    else:
        top = set(dars.reindex(dars.delta_z.abs().sort_values().index).regulon.tail(max_labels))
        idx = [i for i, nm in enumerate(names) if nm in top]
    ax.set_yticks([])
    gap = max(1.0, n / (max_labels + 1))
    ypos = spread(idx, gap, 0, n - 1)
    tr = ax.get_yaxis_transform()  # x in axes coords, y in data coords
    for i, y in zip(idx, ypos):
        ax.plot([0, -0.04, -0.10], [i, i, y], transform=tr, color="0.4", lw=0.5, clip_on=False)
        ax.text(-0.12, y, names[i].replace("(+)", ""), transform=tr, ha="right", va="center", fontsize=6)


def smooth(mat, n_bins=100):
    """Average cells (ordered by pseudotime) into equal-size bins, like a smoothed Fig. 2C."""
    bins = np.array_split(np.arange(mat.shape[1]), min(n_bins, mat.shape[1]))
    return np.column_stack([mat[:, b].mean(1) for b in bins]), bins


def main(lin):
    pt = pd.read_csv(R + "results/branch_pseudotime.csv", dtype={"branch": str})
    pt = pt[(pt.dataset == "SCC") & (pt.lineage == lin) & np.isfinite(pt.pseudotime)]
    auc = pd.read_csv(AUC[lin], index_col=0)
    auc = auc.loc[:, auc.std() > 0]
    z = (auc - auc.mean()) / auc.std()
    branches = sorted(pt.branch.unique(), key=int)
    allres, panels = [], []
    for br in branches:
        sub = pt[pt.branch == br].sort_values("pseudotime")
        res = branch_dars(z, sub, lin, br)
        res.insert(0, "branch", br); res.insert(1, "condition", sub.condition.iloc[0])
        res.insert(2, "label", sub.label.iloc[0])
        allres.append(res)
        dars = res[res.DAR].sort_values("delta_z")
        print(f"{lin} branch {br} ({sub.label.iloc[0]}, {sub.condition.iloc[0]}): "
              f"{len(sub)} cells, {len(dars)} DARs ({(dars.delta_z>0).sum()} up)")
        panels.append((br, sub, dars))
    out = pd.concat(allres)
    out.to_csv(R + f"results/branch_dars_{lin}.csv", index=False)

    # ---- figure: one heatmap per branch ----
    ncol = 5
    nrow = int(np.ceil(len(panels) / ncol))
    fig = plt.figure(figsize=(4.0 * ncol, 8.5 * nrow))
    subfigs = np.atleast_1d(fig.subfigures(nrow, 1, hspace=0.04))
    gss = [sf.add_gridspec(3, ncol, height_ratios=[0.25, 0.25, 7], hspace=0.08, wspace=0.55,
                           top=0.88, bottom=0.04) for sf in subfigs]
    for k, (br, sub, dars) in enumerate(panels):
        r, c = divmod(k, ncol)
        a_pt, a_st, a_hm = (subfigs[r].add_subplot(gss[r][i, c]) for i in range(3))
        if len(dars) == 0:
            a_hm.text(0.5, 0.5, "no DARs", ha="center"); a_hm.axis("off")
            a_pt.axis("off"); a_st.axis("off"); continue
        m = z.loc[sub.cell, dars.regulon].T.values
        sm, bins = smooth(m)
        sm = (sm - sm.mean(1, keepdims=True)) / (sm.std(1, keepdims=True) + 1e-9)
        order = leaves_list(linkage(sm, "average", metric="correlation")) if len(sm) > 2 else np.arange(len(sm))
        sm = sm[order]
        names = dars.regulon.values[order]
        a_hm.imshow(sm, aspect="auto", cmap="RdBu_r", vmin=-2.5, vmax=2.5, interpolation="nearest")
        a_hm.set_xticks([]); a_hm.set_xlabel("pseudotime →", fontsize=8)
        label_rows(a_hm, names, dars)
        ptb = np.array([sub.pseudotime.values[b].mean() for b in bins])
        a_pt.imshow(ptb[None, :], aspect="auto", cmap="viridis"); a_pt.set_xticks([]); a_pt.set_yticks([])
        a_pt.set_title(f"Branch {br} ({sub.condition.iloc[0].upper()}-IT)\n{sub.label.iloc[0]}\n{len(dars)} DARs, {len(sub)} cells", fontsize=8)
        states = sub.state.values
        dom = [pd.Series(states[b]).mode()[0] for b in bins]
        cats = sorted(set(dom)); cmap = ListedColormap([STATE_COL.get(s, "grey") for s in cats])
        a_st.imshow(np.array([cats.index(s) for s in dom])[None, :], aspect="auto", cmap=cmap,
                    vmin=-0.5, vmax=len(cats) - 0.5)
        a_st.set_xticks([]); a_st.set_yticks([])
    handles = [plt.Rectangle((0, 0), 1, 1, color=v) for k, v in STATE_COL.items() if k.startswith("CD8") == (lin == "CD8")]
    labels = [k for k in STATE_COL if k.startswith("CD8") == (lin == "CD8")]
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=len(labels), fontsize=8, title="dominant cell state (bar 2); bar 1 = pseudotime")
    fig.suptitle(f"{lin}⁺ T cells (SCC): activity of branch-specific differentially activated regulons along pseudotime\n"
                 "(rows: DARs, origin vs destination state, BH adj. P < 0.05, |Δz| > 0.5; columns: cells ordered by pseudotime, averaged in 100 bins; row-scaled)",
                 fontsize=10, y=1.03)
    for ext in ("png", "pdf"):
        fig.savefig(R + f"figures/SI_regulon_heatmaps_{lin}.{ext}", dpi=200, bbox_inches="tight")


if __name__ == "__main__":
    for lin in sys.argv[1:] or ["CD8", "CD4"]:
        main(lin)
