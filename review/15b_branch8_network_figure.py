"""SI Fig. 12: the Branch 8 regulatory network at three moments of pseudotime. dcp env.
Uses the tables written by 15_branch8_network.py plus expression and AUCell of the branch cells.
A: the same network (nodes chosen by the rule in node_rule.py, every pySCENIC link between them) at the first, middle and last third of the branch cells. Node colour = activity / expression in that third
   relative to the branch average; links are coloured while their regulator is above its branch average.
B: EOMES activity (stored AUCell, as SI Figs. 8/10) in the memory and exhausted cells of Branch 8 and in the exhausted
   cells of the branches that start from activated cells.
C: log2FC of all changing target genes, SCC vs BCC.
Per-regulator coherence (former panel B) is in SI Table 14.
"""
import numpy as np, pandas as pd, scanpy as sc, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from node_rule import select, order_genes, PAPER
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import FancyBboxPatch, Ellipse
R = "/home/roger/Itx_anl/Itx_anl/revision2/"; B = R + "results/bcc/"
INK, INK2 = "#222222", "#6b6b6b"
CM = LinearSegmentedColormap.from_list("div", ["#2166ac", "#8fbfe0", "#f0f0f0", "#f3a582", "#c0392b"])
NORM = Normalize(-1.2, 1.2)
plt.rcParams.update({"font.size": 7.5, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK, "axes.labelcolor": INK})
T = pd.read_csv(R + "results/branch8_network_targets.csv")
L = T.drop_duplicates("target").set_index("target")
dz = pd.read_csv(B + "branch_dars_SCC_B8_rescored.csv", index_col=0).delta_z.rename(lambda r: r.replace("(+)", ""))
_t = T.assign(regulon_delta_z=T.regulon.map(dz), target_score=T.wilcoxon_score_SCC)
ru, rd, gu, gd = select(_t, n_reg=99)          # all Branch 8 DARs with a shown gene; rule in node_rule.py
gu, gd = order_genes(gu, ru + rd, _t), order_genes(gd, ru + rd, _t)
REG, TGT, NR, NT = ru + rd, gu + gd, len(ru), len(gu)
print("regulators", ru, rd, "| genes", gu, gd)
E = T[T.regulon.isin(REG) & T.target.isin(TGT)]
print("links shown", len(E), "| against:", [(r, g) for r, g in zip(E.regulon, E.target) if np.sign(dz[r]) != np.sign(L.lfc_SCC[g])])

pt = pd.read_csv(R + "results/branch_pseudotime.csv", dtype={"branch": str})
pt = pt[(pt.dataset == "SCC") & (pt.lineage == "CD8")]
auc = pd.read_csv(B + "auc_scc_rescored.csv", index_col=0).rename(columns=lambda c: c.replace("(+)", ""))
a = sc.read_h5ad(R + "results/decoupler/counts_CD8.h5ad"); sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
s = pt[(pt.branch == "8") & pt.cell.isin(a.obs_names) & pt.cell.isin(auc.index)].sort_values("pseudotime")
X = a[a.obs_names.get_indexer(s.cell)][:, TGT].X
M = np.hstack([auc.loc[s.cell, REG].values, np.asarray(X.todense() if hasattr(X, "todense") else X)])
bins = np.array([M[b].mean(0) for b in np.array_split(np.arange(len(s)), 42)])       # 42 = 3 x 14 bins
Z = (bins - bins.mean(0)) / bins.std(0)
stage = pd.DataFrame([Z[k * 14:(k + 1) * 14].mean(0) for k in range(3)], columns=REG + TGT)
mem = [100 * (s.state.values[np.concatenate(np.array_split(np.arange(len(s)), 42)[k * 14:(k + 1) * 14])] == "CD8_mem").mean() for k in range(3)]
print(len(s), "cells; % memory per third", np.round(mem)); print(stage.T.round(2).to_string())

fig = plt.figure(figsize=(7.6, 8.6))
W, H = 0.40, 0.74                                                                  # box half-width share, box height
def ys(n_up, n_dn, top=16.6):                                                       # two blocks with a gap, same extent for both columns
    return np.r_[np.linspace(top, 9.6, n_up), np.linspace(7.0, 0, n_dn)]
yr, yt = dict(zip(REG, ys(NR, len(REG) - NR))), dict(zip(TGT, ys(NT, len(TGT) - NT)))
heads = ["1. Start: memory", "2. Middle: transition", "3. End: exhausted"]
for k in range(3):
    ax = fig.add_axes([0.02 + k * 0.33, 0.43, 0.305, 0.485]); ax.set_xlim(-0.03, 3.03); ax.set_ylim(-0.6, 18.9); ax.axis("off")
    ax.text(1.5, 18.75, heads[k], ha="center", va="center", fontweight="bold", fontsize=9, color=INK)
    ax.text(0.5, 17.7, "Regulators", ha="center", va="center", color=INK2, fontsize=7.5)
    ax.text(2.5, 17.7, "Target genes", ha="center", va="center", color=INK2, fontsize=7.5)
    on = {r: stage.iloc[k, j] > 0 for j, r in enumerate(REG)}
    for r, g in sorted(zip(E.regulon, E.target), key=lambda e: on[e[0]]):
        with_ = np.sign(dz[r]) == np.sign(L.lfc_SCC[g])
        ax.plot([0.98, 2.02], [yr[r], yt[g]], color="#c0392b" if on[r] else "#d5d5d5", lw=1.1 if on[r] else 0.7,
                ls="-" if with_ else (0, (3, 2)), alpha=0.85, zorder=2 if on[r] else 1, solid_capstyle="round")
    for names, ypos, x0, rnd in [(REG, yr, 0.02, 0.02), (TGT, yt, 2.02, 0.34)]:
        for j, n in enumerate(names):
            v = stage.iloc[k, j + (0 if names is REG else len(REG))]
            ax.add_patch(FancyBboxPatch((x0 + 0.03, ypos[n] - H / 2), 0.90, H, boxstyle="round,pad=0.0,rounding_size=" + str(rnd / 6),
                                        mutation_aspect=6, fc=CM(NORM(v)), ec="#8a8a8a", lw=0.6, zorder=3))
            ax.text(x0 + 0.48, ypos[n] - 0.03, n, ha="center", va="center", fontsize=7, zorder=4,
                    fontweight="bold" if names is REG else "normal", color="white" if abs(v) > 0.85 else INK)
fig.text(0.015, 0.937, "A", fontweight="bold", fontsize=11)
fig.text(0.06, 0.939, "The same network at three moments of Branch 8 (memory → exhausted)", fontsize=9, color=INK)
for yy, t_ in [(0.775, "switch on"), (0.53, "switch off")]:
    fig.text(0.004, yy, t_, rotation=90, ha="center", va="center", fontsize=8, color=INK2, style="italic")
# arrow between the snapshots
for x in (0.333, 0.663):
    fig.text(x, 0.672, "➤", ha="center", va="center", color=INK2, fontsize=11)
cax = fig.add_axes([0.05, 0.408, 0.2, 0.009])
cb = fig.colorbar(plt.cm.ScalarMappable(norm=NORM, cmap=CM), cax=cax, orientation="horizontal", ticks=[-1.2, 0, 1.2])
cb.ax.set_xticklabels(["low", "branch average", "high"], fontsize=6.5); cb.outline.set_visible(False); cb.ax.tick_params(length=0)
lg = fig.add_axes([0.32, 0.385, 0.66, 0.035]); lg.axis("off")
h = [plt.Line2D([], [], color="#c0392b", lw=1.6), plt.Line2D([], [], color="#cccccc", lw=1.6), plt.Line2D([], [], color=INK2, lw=1.2, ls=(0, (3, 2)))]
lg.legend(h, ["link, regulator active", "link, regulator less active", "gene changes against regulator"], ncol=3, frameon=False,
          loc="center", fontsize=7, handlelength=1.8, columnspacing=1.2)

# B: EOMES level
st = pd.read_csv("/home/roger/Github/Master_thesis/python/totscd8/auc_mtx.csv", index_col=0)["EOMES(+)"]
z = (st - st.mean()) / st.std()
rows = [("8", "CD8_mem", "Memory cells\nBranch 8, POST-IT", "#9ecae1"), ("8", "CD8_ex", "Exhausted (Tpex-like)\nBranch 8, POST-IT", "#c0392b"),
        ("10", "CD8_ex", "Exhausted, from activated\nBranch 10, POST-IT", "#bdbdbd"), ("5", "CD8_ex", "Exhausted, from activated\nBranch 5, PRE-IT", "#bdbdbd"),
        ("4", "CD8_ex", "Exhausted, from activated\nBranch 4, PRE-IT", "#bdbdbd")]
ax = fig.add_axes([0.235, 0.065, 0.235, 0.255])
ax.axvline(0, color=INK2, lw=0.6, ls=":")
for i, (b, stt, lab, col) in enumerate(rows):
    v = z.reindex(pt[(pt.branch == b) & (pt.state == stt)].cell).dropna().values
    ax.boxplot(v, positions=[i], vert=False, widths=0.55, showfliers=False, patch_artist=True, medianprops=dict(color=INK, lw=1.1),
               boxprops=dict(fc=col, ec=INK2, lw=0.6), whiskerprops=dict(color=INK2, lw=0.6), capprops=dict(visible=False))
    ax.plot(v.mean(), i, "D", ms=3.4, mfc="white", mec=INK, mew=0.7, zorder=5)
    ax.text(1.03, i, f"{v.mean():+.2f}".replace("-", "−"), transform=ax.get_yaxis_transform(), va="center", fontsize=7, color=INK)
    print(lab.replace("\n", " "), len(v), round(v.mean(), 2))
ax.text(1.03, -0.75, "mean", transform=ax.get_yaxis_transform(), fontsize=6.5, color=INK2, va="center")
ax.set_yticks(range(5), [r[2] for r in rows], fontsize=6.8); ax.invert_yaxis(); ax.tick_params(axis="y", length=0)
ax.set_xlabel("EOMES regulon activity (z-score)")
fig.text(0.015, 0.345, "B", fontweight="bold", fontsize=11); fig.text(0.06, 0.347, "Tpex-like cells keep part of their EOMES", fontsize=9, color=INK)

# C: SCC vs BCC
tt = T.dropna(subset=["lfc_BCC"]).drop_duplicates("target").set_index("target")
ax = fig.add_axes([0.655, 0.065, 0.325, 0.255])
ax.axhline(0, color=INK2, lw=0.5); ax.axvline(0, color=INK2, lw=0.5)
same = np.sign(tt.lfc_SCC) == np.sign(tt.lfc_BCC)
ax.scatter(tt.lfc_SCC[same], tt.lfc_BCC[same], s=6, color="#6f9fc8", lw=0, alpha=0.8)
ax.scatter(tt.lfc_SCC[~same], tt.lfc_BCC[~same], s=6, color="#c9c9c9", lw=0)
off = {"KIR2DL4": (4, -1, "left"), "CXCL13": (4, -2, "left"), "ENTPD1": (4, 1, "left"), "KLRG1": (-2, -9, "left"),
       "TNF": (0, 4, "center"), "GZMK": (5, -6, "left"), "LAYN": (-4, 0, "right"), "HAVCR2": (-5, -3, "right"), "TOX": (-5, 5, "right")}
for g, (dx, dy, ha) in off.items():
    if g in tt.index:
        ax.scatter(*tt.loc[g, ["lfc_SCC", "lfc_BCC"]].astype(float), s=13, color=INK, lw=0, zorder=4)
        ax.annotate(g, tt.loc[g, ["lfc_SCC", "lfc_BCC"]].astype(float), xytext=(dx, dy), textcoords="offset points", ha=ha, fontsize=6.5, color=INK, zorder=5)
ax.text(0.98, 0.03, f"{len(tt)} target genes\n{100 * same.mean():.0f}% same direction\nr = {np.corrcoef(tt.lfc_SCC, tt.lfc_BCC)[0, 1]:.2f}",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=7)
ax.set_xlim(-4.3, 5.4); ax.set_xlabel("Change in SCC, log2FC"); ax.set_ylabel("Change in BCC, log2FC")
fig.text(0.575, 0.345, "C", fontweight="bold", fontsize=11); fig.text(0.615, 0.347, "Target genes change the same way in BCC", fontsize=9, color=INK)
for ext in ["png", "pdf"]:
    fig.savefig(R + f"figures/SI_branch8_network.{ext}", dpi=300, bbox_inches="tight", facecolor="white")
print("saved", len(tt))
