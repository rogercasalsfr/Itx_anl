"""SI Fig. 16: networks of the other major branches, one per destination state. dcp env. Tables from script 19.
Each node carries three squares (start, middle, end = first, middle, last third of the branch cells along pseudotime),
coloured by regulon activity (stored AUCell) or gene expression relative to the branch average.
Nodes chosen by the rule in node_rule.py; every pySCENIC
link between the selected nodes is drawn, also those where the gene changes against the regulator (dashed)."""
import numpy as np, pandas as pd, scanpy as sc, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from node_rule import select, order_genes, PAPER
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle
R = "/home/roger/Itx_anl/Itx_anl/revision2/"; G = "/home/roger/Github/Master_thesis/python/"
INK, INK2, RED, BLUE = "#222222", "#6b6b6b", "#c0392b", "#2c6fb7"
CM = LinearSegmentedColormap.from_list("div", ["#2166ac", "#8fbfe0", "#f0f0f0", "#f3a582", "#c0392b"]); NORM = Normalize(-1.2, 1.2)
plt.rcParams.update({"font.size": 7.5})
SEL = [("CD8", "2"), ("CD8", "9"), ("CD8", "10"), ("CD4", "1"), ("CD4", "2"), ("CD4", "4")]   # one branch per destination state
T = pd.read_csv(R + "results/other_branch_network_targets.csv", dtype={"branch": str})
pt = pd.read_csv(R + "results/branch_pseudotime.csv", dtype={"branch": str}); pt = pt[pt.dataset == "SCC"]
AD, AU = {}, {}
for lin, d in [("CD8", "totscd8"), ("CD4", "totscd4")]:
    a = sc.read_h5ad(R + f"results/decoupler/counts_{lin}.h5ad"); sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a); AD[lin] = a
    AU[lin] = pd.read_csv(G + d + "/auc_mtx.csv", index_col=0).rename(columns=lambda c: c.replace("(+)", ""))


def thirds(M):
    b = np.array([M[i].mean(0) for i in np.array_split(np.arange(len(M)), 42)]); z = (b - b.mean(0)) / b.std(0)
    return np.array([z[k * 14:(k + 1) * 14].mean(0) for k in range(3)])


fig, axes = plt.subplots(3, 2, figsize=(7.6, 9.3), gridspec_kw=dict(wspace=0.10, hspace=0.16, left=0.01, right=0.99, top=0.985, bottom=0.06))
for ax, (lin, br), letter in zip(axes.ravel(), SEL, "ABCDEF"):
    t = T[(T.lineage == lin) & (T.branch == br)]; ru, rd, gu, gd = select(t); regs = ru + rd
    gu, gd = order_genes(gu, regs, t), order_genes(gd, regs, t); gens = gu + gd
    e = t[t.regulon.isin(regs) & t.target.isin(gens)]
    dz = t.drop_duplicates("regulon").set_index("regulon").regulon_delta_z; lf = t.drop_duplicates("target").set_index("target").target_log2FC
    assert (dz[ru] > 0).all() and (dz[rd] < 0).all() and (lf[gu] > 0).all() and (lf[gd] < 0).all(), (lin, br)
    assert set(regs) == set(e.regulon) and set(gens) == set(e.target), (br, set(regs) - set(e.regulon), set(gens) - set(e.target))
    a = AD[lin]; s = pt[(pt.lineage == lin) & (pt.branch == br) & pt.cell.isin(a.obs_names) & pt.cell.isin(AU[lin].index)].sort_values("pseudotime")
    X = a[a.obs_names.get_indexer(s.cell)][:, gens].X; X = np.asarray(X.todense() if hasattr(X, "todense") else X)
    zr, zg = thirds(AU[lin].loc[s.cell, regs].values), thirds(X)
    ax.set_xlim(0, 10); ax.set_ylim(-0.7, 14.6); ax.axis("off")
    ttl = t.label.iloc[0].replace("->", " → ")
    ax.text(0.0, 14.1, letter, fontweight="bold", fontsize=11, va="center")
    ax.text(0.55, 14.1, f"{lin}⁺ {ttl}", fontweight="bold", fontsize=8.5, va="center", color=INK)
    ax.text(10, 14.1, f"Branch {br}, {t.condition.iloc[0].upper()}-IT", fontsize=7, va="center", ha="right", color=INK2)
    ax.text(1.55, 12.95, "Regulators", ha="center", fontsize=7, color=INK2); ax.text(8.35, 12.95, "Target genes", ha="center", fontsize=7, color=INK2)
    pos = lambda u, d: dict(zip([(n, 1) for n in u] + [(n, -1) for n in d], np.r_[np.linspace(12.0, 6.9, len(u)) if len(u) > 1 else [9.45], np.linspace(5.4, 0, len(d))]))
    yr, yg = pos(ru, rd), pos(gu, gd)
    yr = {k[0]: v for k, v in yr.items()}; yg = {k[0]: v for k, v in yg.items()}
    S, H = 0.36, 0.66
    for r, g in zip(e.regulon, e.target):
        same = np.sign(dz[r]) == np.sign(lf[g])
        ax.plot([2.95, 7.05], [yr[r], yg[g]], color=RED if dz[r] > 0 else BLUE, lw=0.9 if same else 0.7, ls="-" if same else (0, (3, 2)),
                alpha=0.75 if same else 0.45, zorder=1)
    for j, r in enumerate(regs):
        ax.text(1.72, yr[r], r, ha="right", va="center", fontsize=7, fontweight="bold" if r in PAPER else "normal", color=INK if r in PAPER else "#8a8a8a")
        for k in range(3): ax.add_patch(Rectangle((1.82 + k * S, yr[r] - H / 2), S, H, fc=CM(NORM(zr[k, j])), ec="white", lw=0.7, zorder=3))
    for j, g in enumerate(gens):
        ax.text(8.28, yg[g], g, ha="left", va="center", fontsize=7, style="italic", fontweight="bold" if g in PAPER else "normal", color=INK if g in PAPER else "#8a8a8a")
        for k in range(3): ax.add_patch(Rectangle((7.12 + k * S, yg[g] - H / 2), S, H, fc=CM(NORM(zg[k, j])), ec="white", lw=0.7, zorder=3))
    print("  R", ru, rd, "| G", gu, gd)
    print(lin, br, ttl, len(s), "cells; links", len(e), "against", [(r, g) for r, g in zip(e.regulon, e.target) if np.sign(dz[r]) != np.sign(lf[g])])
# legend
lx = fig.add_axes([0.01, 0.0, 0.98, 0.042]); lx.set_xlim(0, 100); lx.set_ylim(0, 10); lx.axis("off")
for k, (v, n) in enumerate([(-1, "start"), (0, "middle"), (1, "end")]):
    lx.add_patch(Rectangle((1 + k * 5.2, 5), 5.2, 4.2, fc="#e4e4e4", ec="white", lw=1)); lx.text(3.6 + k * 5.2, 7, n, ha="center", va="center", fontsize=6.5, color=INK)
lx.text(8.8, 2.4, "squares, along pseudotime", ha="center", va="center", fontsize=6.5, color=INK2)
lx.imshow(np.linspace(-1.2, 1.2, 100)[None, :], extent=(22, 38, 5.4, 8.8), aspect="auto", cmap=CM, norm=NORM)
lx.set_xlim(0, 100); lx.set_ylim(0, 10)
lx.text(44, 2.4, "Bold", fontweight="bold", va="center", fontsize=6.8, color=INK); lx.text(48.4, 2.4, "named in the main text", va="center", fontsize=6.8, color=INK)
lx.text(67, 2.4, "Gray", va="center", fontsize=6.8, color="#8a8a8a"); lx.text(71, 2.4, "other regulator", va="center", fontsize=6.8, color=INK)
for x, n in [(22, "low"), (30, "average"), (38, "high")]: lx.text(x, 2.4, n, ha="center", va="center", fontsize=6.5, color=INK2)
for x, c, ls, n in [(44, RED, "-", "regulator switches on"), (63, BLUE, "-", "regulator switches off"), (82, INK2, (0, (3, 2)), "gene changes against")]:
    lx.plot([x, x + 3], [7, 7], color=c, ls=ls, lw=1.4); lx.text(x + 3.7, 7, n, va="center", fontsize=6.8, color=INK)
for ext in ["png", "pdf"]: fig.savefig(R + f"figures/SI_other_branch_networks.{ext}", dpi=300, facecolor="white")
