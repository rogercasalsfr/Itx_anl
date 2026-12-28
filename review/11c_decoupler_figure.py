"""Figure for the decoupler independent check (point 1). dcp env.
A: effect sizes, AUCell vs ULM (same Wilcoxon contrast), all regulons x branches.
B: Branch 8 (memory->exhausted) along pseudotime, AUCell vs ULM, for its key regulons.
"""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import pearsonr
R = "/home/roger/Itx_anl/Itx_anl/revision2/"; O = R + "results/decoupler/"
COL = {"A_ULM_wilcoxon": "#257de0", "B_AUCell_dcor": "#f47230", "C_ULM_dcor": "#00b894"}
# recovery per branch (former panel A) is in SI Table 12, sheet decoupler_agreement
LAB = {"A_ULM_wilcoxon": "ULM scores, same Wilcoxon test (scoring check)",
       "B_AUCell_dcor": "AUCell scores, decoupler dcor test (test check)",
       "C_ULM_dcor": "ULM scores + dcor test (decoupler only)"}
INK, INK2 = "#222222", "#777777"
plt.rcParams.update({"font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False})
s = pd.read_csv(O + "decoupler_agreement_summary.csv", dtype={"branch": str})
p = pd.read_csv(O + "decoupler_per_regulon.csv", dtype={"branch": str})
nreg = p.groupby("lineage").regulon.nunique()

fig = plt.figure(figsize=(7.2, 5.6))
gs = fig.add_gridspec(2, 4, height_ratios=[1.25, 1.0], hspace=0.6, wspace=0.45)
# B
for j, lin in enumerate(["CD8", "CD4"]):
    ax = fig.add_subplot(gs[0, 2 * j:2 * j + 2])
    q = p[p.lineage == lin]
    ax.scatter(q.aucell_delta_z[~q.aucell_DAR], q.ulm_delta_z[~q.aucell_DAR], s=4, color="#c8c8c8", lw=0, label="not DAR")
    ax.scatter(q.aucell_delta_z[q.aucell_DAR], q.ulm_delta_z[q.aucell_DAR], s=4, color="#257de0", lw=0, label="AUCell DAR")
    lim = np.nanmax(np.abs(q[["aucell_delta_z", "ulm_delta_z"]].values)) * 1.05
    ax.plot([-lim, lim], [-lim, lim], color=INK2, lw=0.6, ls="--"); ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
    r = pearsonr(q.aucell_delta_z, q.ulm_delta_z).statistic
    ax.text(0.04, 0.94, f"{lin}⁺, {q.branch.nunique()} branches × {q.regulon.nunique()} regulons\nPearson r = {r:.2f}",
            transform=ax.transAxes, va="top", color=INK, fontsize=7)
    ax.set_xlabel("Δ z, destination − origin (AUCell)"); ax.set_ylabel("Δ z (ULM)")
    if j == 0:
        ax.legend(loc="lower right", frameon=False, fontsize=7, markerscale=2.5)
        ax.set_title("A", loc="left", fontweight="bold", x=-0.2)
# C: Branch 8 curves
pt = pd.read_csv(R + "results/branch_pseudotime.csv", dtype={"branch": str})
sub = pt[(pt.dataset == "SCC") & (pt.lineage == "CD8") & (pt.branch == "8")]
auc = pd.read_csv("/home/roger/Github/Master_thesis/python/totscd8/auc_mtx.csv", index_col=0)
ulm = pd.read_csv(O + "ulm_scores_CD8.csv.gz", index_col=0)
z = lambda d: (d - d.mean()) / d.std(ddof=0)
regs = ["SOX4(+)", "IKZF2(+)", "NFATC2(+)", "EOMES(+)"]
za, zu = z(auc[regs]), z(ulm[regs])
sub = sub[sub.cell.isin(za.index) & sub.cell.isin(zu.index)].sort_values("pseudotime")
bins = np.array_split(np.arange(len(sub)), 25)
for k, reg in enumerate(regs):
    ax = fig.add_subplot(gs[1, k])
    for name, zz, c in [("AUCell", za, "#257de0"), ("ULM", zu, "#f47230")]:
        v = zz.loc[sub.cell, reg].values
        ax.plot([sub.pseudotime.values[b].mean() for b in bins], [v[b].mean() for b in bins], color=c, lw=2, label=name)
    q = p[(p.lineage == "CD8") & (p.branch == "8") & (p.regulon == reg)].iloc[0]
    ax.set_title(f"{reg.replace('(+)', '')}\ndcor {q.aucell_dcor:.2f} / {q.ulm_dcor:.2f}", fontsize=7.5, color=INK)
    ax.set_xlabel("pseudotime"); ax.yaxis.grid(True, color="#e6e6e6")
    if k == 0:
        ax.set_ylabel("mean z (25 bins)"); ax.legend(frameon=False, fontsize=7)
        ax.set_title("B", loc="left", fontweight="bold", x=-0.45, y=1.0)
fig.text(0.5, 0.005, "B: CD8⁺ Branch 8 (memory → exhausted, POST-IT), 4,636 cells; dcor = distance correlation with pseudotime (AUCell / ULM)",
         ha="center", color=INK2, fontsize=7)
for ext in ["png", "pdf"]:
    fig.savefig(R + f"figures/SI_decoupler_check.{ext}", dpi=300, bbox_inches="tight")
print("saved")
