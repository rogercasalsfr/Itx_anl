"""Review, point 1 (optional extra): activity of the top-5 branch DARs (largest |delta z|)
along pseudotime, one panel per branch. Thin points = cells, line = rolling mean (10% of cells)."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = "/home/roger/Itx_anl/Itx_anl/revision2/"
AUC = {"CD8": "/home/roger/Github/Master_thesis/python/totscd8/auc_mtx.csv",
       "CD4": "/home/roger/Github/Master_thesis/python/totscd4/auc_mtx.csv"}
pt = pd.read_csv(R + "results/branch_pseudotime.csv", dtype={"branch": str})
pt = pt[(pt.dataset == "SCC") & np.isfinite(pt.pseudotime)]
panels = []
for lin in ["CD8", "CD4"]:
    auc = pd.read_csv(AUC[lin], index_col=0); auc = auc.loc[:, auc.std() > 0]
    z = (auc - auc.mean()) / auc.std()
    d = pd.read_csv(R + f"results/branch_dars_{lin}.csv", dtype={"branch": str})
    for br in sorted(d.branch.unique(), key=int):
        top = d[(d.branch == br) & d.DAR].assign(a=lambda x: x.delta_z.abs()).nlargest(5, "a")
        sub = pt[(pt.lineage == lin) & (pt.branch == br)].sort_values("pseudotime")
        panels.append((lin, br, sub, z.loc[sub.cell, top.regulon]))
fig, axes = plt.subplots(3, 5, figsize=(22, 12)); axes = axes.ravel()
for ax, (lin, br, sub, m) in zip(axes, panels):
    w = max(15, len(sub) // 10)
    for reg in m.columns:
        y = m[reg].values
        ax.scatter(sub.pseudotime, y, s=1, alpha=0.08)
        ax.plot(sub.pseudotime, pd.Series(y).rolling(w, center=True, min_periods=w // 2).mean(),
                lw=2, label=reg.replace("(+)", ""), color=ax.collections[-1].get_facecolor()[0][:3])
    ax.set_ylim(-2, 4); ax.axhline(0, c="grey", lw=0.5)
    ax.set_title(f"{lin} branch {br} ({sub.condition.iloc[0].upper()}-IT): {sub.label.iloc[0]}", fontsize=9)
    ax.set_xlabel("pseudotime", fontsize=8); ax.set_ylabel("regulon activity (z)", fontsize=8)
    ax.legend(fontsize=7, loc="upper left", frameon=False)
fig.suptitle("Top 5 branch-specific differentially activated regulons (largest |Δz|) along pseudotime "
             "(points: cells; lines: rolling mean)", y=1.0)
fig.tight_layout()
for ext in ("png", "pdf"): fig.savefig(R + f"figures/SI_top_regulon_curves.{ext}", dpi=180, bbox_inches="tight")
