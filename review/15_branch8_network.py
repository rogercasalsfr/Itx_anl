"""Review, point 1: regulatory network of Branch 8 along pseudotime.
Core regulators = the 21 SCC Branch 8 DARs (same rescored regulon set used for BCC).
Targets = pySCENIC regulon targets that are differentially expressed between memory and exhausted cells of the
branch (Wilcoxon, BH < 0.05, |log2FC| > 0.25). For each regulon: share of its DE targets that move in the same
direction as the regulon activity (coherence), in SCC and in the BCC POST-IT memory->exhausted branch.
Network: regulators + their top DE targets + regulator->regulator edges. dcp env.
Outputs: results/branch8_network_targets.csv, results/branch8_regulon_coherence.csv, figures/SI_branch8_network.{png,pdf}
"""
import numpy as np, pandas as pd, scanpy as sc, scipy.io, matplotlib, networkx as nx
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
R = "/home/roger/Itx_anl/Itx_anl/revision2/"; B = R + "results/bcc/"
INK, INK2 = "#222222", "#777777"
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": INK2})
net = pd.read_csv(B + "scc_cd8_regulon_genes.csv", keep_default_na=False)   # gene "NAN" must not become NaN
scc_d = pd.read_csv(B + "branch_dars_SCC_B8_rescored.csv", index_col=0)
bcc_d = pd.read_csv(B + "branch_dars_BCC_B8_allcells.csv", index_col=0)   # all-cells BCC DARs (script 13, ALLCELLS=1)
core = scc_d.index[scc_d.DAR].tolist()
pt = pd.read_csv(R + "results/branch_pseudotime.csv", dtype={"branch": str})


def de(adata, cells, state):
    a = adata[adata.obs_names.get_indexer(cells)].copy(); a.obs["state"] = pd.Categorical(state.values)
    sc.tl.rank_genes_groups(a, "state", groups=["CD8_ex"], reference="CD8_mem", method="wilcoxon")
    d = sc.get.rank_genes_groups_df(a, "CD8_ex").set_index("names")
    return d[["logfoldchanges", "pvals_adj", "scores"]].rename(columns={"logfoldchanges": "lfc", "pvals_adj": "padj", "scores": "score"})


# SCC
a = sc.read_h5ad(R + "results/decoupler/counts_CD8.h5ad"); sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
s = pt[(pt.dataset == "SCC") & (pt.branch == "8") & pt.state.isin(["CD8_mem", "CD8_ex"]) & pt.cell.isin(a.obs_names)]
de_s = de(a, s.cell.values, s.state)
# BCC (all branch cells, GEO labels)
m = scipy.io.mmread(B + "bcc_cd8_counts.mtx").tocsr().T.tocsr()
bm = pd.read_csv(B + "bcc_cd8_meta.csv"); genes = open(B + "bcc_cd8_genes.txt").read().split()
ab = sc.AnnData(m, obs=pd.DataFrame(index=bm.cell.values), var=pd.DataFrame(index=genes)); ab.var_names_make_unique()
sc.pp.normalize_total(ab, target_sum=1e4); sc.pp.log1p(ab)
bb = pt[(pt.dataset == "BCC") & (pt.branch == "B8") & pt.state.isin(["CD8_mem", "CD8_ex"]) & pt.cell.isin(ab.obs_names)]
de_b = de(ab, bb.cell.values, bb.state)
print("cells: SCC", len(s), "BCC", len(bb))

LFC, PADJ = 0.25, 0.05
rows, coh = [], []
for r in core:
    tg = net[net.regulon == r].gene
    tf = r.replace("(+)", ""); sign = np.sign(scc_d.delta_z[r])
    for ds, d in [("SCC", de_s), ("BCC", de_b)]:
        t = d.reindex(tg).dropna(); sig = t[(t.padj < PADJ) & (t.lfc.abs() > LFC)]
        coh.append(dict(regulon=tf, dataset=ds, regulon_direction="up" if sign > 0 else "down", n_targets=len(tg),
                        n_DE_targets=len(sig), pct_coherent=100 * np.mean(np.sign(sig.lfc) == sign) if len(sig) else np.nan,
                        shared_DAR_with_BCC=bool(r in bcc_d.index[bcc_d.DAR])))
    t = de_s.reindex(tg).dropna(); t = t[(t.padj < PADJ) & (t.lfc.abs() > LFC)]
    for g, x in t.iterrows():
        rows.append(dict(regulon=tf, target=g, lfc_SCC=x.lfc, padj_SCC=x.padj, wilcoxon_score_SCC=x.score,
                         lfc_BCC=de_b.lfc.get(g, np.nan), padj_BCC=de_b.padj.get(g, np.nan)))
T = pd.DataFrame(rows); C = pd.DataFrame(coh)
T.to_csv(R + "results/branch8_network_targets.csv", index=False); C.to_csv(R + "results/branch8_regulon_coherence.csv", index=False)
print(C.pivot(index="regulon", columns="dataset", values=["n_DE_targets", "pct_coherent"]).round(0).to_string())
tt = T.dropna(subset=["lfc_BCC"]).drop_duplicates("target")
print("target genes DE in SCC:", T.target.nunique(), "| same sign in BCC: %.0f%%" % (100 * np.mean(np.sign(tt.lfc_SCC) == np.sign(tt.lfc_BCC))),
      "| r = %.2f" % np.corrcoef(tt.lfc_SCC, tt.lfc_BCC)[0, 1])

# ---------------- figure ----------------
fig = plt.figure(figsize=(7.4, 10))
gs = fig.add_gridspec(2, 2, height_ratios=[1.9, 1.0], width_ratios=[1.0, 1.0], hspace=0.12, wspace=0.45)
ax = fig.add_subplot(gs[0, :])
G = nx.DiGraph(); tfs = [r.replace("(+)", "") for r in core]
TOP = 5
for tf in tfs:
    t = T[T.regulon == tf]; sign = np.sign(scc_d.delta_z[tf + "(+)"])
    t = t[np.sign(t.lfc_SCC) == sign].reindex(t.lfc_SCC.abs().sort_values(ascending=False).index).head(TOP)
    for g in t.target:
        if isinstance(g, str) and g.lower() not in ("nan", ""): G.add_edge(tf, g, kind="target")
    for tf2 in tfs:
        if tf2 != tf and tf2 in set(net[net.regulon == tf + "(+)"].gene): G.add_edge(tf, tf2, kind="tf")
for tf in tfs: G.add_node(tf)
lfc = de_s.lfc.reindex(list(G.nodes)).fillna(0)
# layout: regulators on an inner ring (down-regulated left, up-regulated right, ordered by delta z);
# every target on an outer ring, at the circular mean angle of its regulators, pushed apart so labels never overlap
R_TF, R_TG = 1.15, 1.85
tf_sorted = sorted(tfs, key=lambda t: scc_d.delta_z[t + "(+)"])
ang = {t: np.pi / 2 + (i + 0.5) * 2 * np.pi / len(tf_sorted) for i, t in enumerate(tf_sorted)}
pos = {t: R_TF * np.array([np.cos(a_), np.sin(a_)]) for t, a_ in ang.items()}
tg_nodes = [n for n in G.nodes if n not in tfs]
want = {}
for n in tg_nodes:
    regs_n = [u for u, v in G.in_edges(n) if u in tfs]
    v = np.mean([pos[u] for u in regs_n], axis=0)
    want[n] = np.arctan2(v[1], v[0]) if np.linalg.norm(v) > 0.25 * R_TF else ang[regs_n[0]]
# unwrap angles starting at the empty top gap between the two halves of the ring
start = np.pi / 2
rel = sorted(((want[n] - start) % (2 * np.pi), n) for n in tg_nodes)
gap = min(np.radians(5.2), 2 * np.pi / (len(rel) + 1))
a_s = np.array([r for r, _ in rel], float)
for _ in range(300):
    for i in range(1, len(a_s)):
        a_s[i] = max(a_s[i], a_s[i - 1] + gap)
    a_s = np.clip(a_s, gap / 2, 2 * np.pi - gap / 2)
    for i in range(len(a_s) - 2, -1, -1):
        a_s[i] = min(a_s[i], a_s[i + 1] - gap)
    if a_s[0] >= gap / 2 - 1e-9:
        break
for (r, n), a_ in zip(rel, a_s):
    pos[n] = R_TG * np.array([np.cos(a_ + start), np.sin(a_ + start)])
norm = TwoSlopeNorm(vcenter=0, vmin=-max(1, lfc.abs().max()), vmax=max(1, lfc.abs().max()))
cm = plt.get_cmap("RdBu_r")
G.remove_edges_from(list(nx.selfloop_edges(G)))
et = [e for e in G.edges if G.edges[e]["kind"] == "target"]; ef = [e for e in G.edges if G.edges[e]["kind"] == "tf"]
nx.draw_networkx_edges(G, pos, edgelist=et, ax=ax, edge_color="#d4d4d4", width=0.5, arrows=False)
nx.draw_networkx_edges(G, pos, edgelist=ef, ax=ax, edge_color=INK, width=0.8, arrows=True, arrowsize=6,
                       connectionstyle="arc3,rad=0.15", node_size=900, alpha=0.75)
nx.draw_networkx_nodes(G, pos, nodelist=tg_nodes, ax=ax, node_size=22, node_color=[cm(norm(lfc[n])) for n in tg_nodes],
                       edgecolors="#777777", linewidths=0.3)
shared = {r.replace("(+)", "") for r in core if r in bcc_d.index[bcc_d.DAR]}
for t in tfs:
    up = scc_d.delta_z[t + "(+)"] > 0
    ax.text(*pos[t], t, fontsize=5.6, fontweight="bold", ha="center", va="center", zorder=5,
            bbox=dict(boxstyle="round,pad=0.3", fc="#f4a582" if up else "#92c5de",
                      ec=INK if t in shared else "#bbbbbb", lw=1.4 if t in shared else 0.5))
for n in tg_nodes:
    x, y = pos[n]; a_ = np.degrees(np.arctan2(y, x)); flip = 90 < a_ % 360 < 270
    ax.text(x * 1.035, y * 1.035, n, fontsize=4.8, color=INK2, rotation=a_ + (180 if flip else 0),
            rotation_mode="anchor", ha="right" if flip else "left", va="center")
ax.set_xlim(-2.45, 2.45); ax.set_ylim(-2.4, 2.4); ax.set_aspect("equal")
ax.axis("off")
sm_ = plt.cm.ScalarMappable(norm=norm, cmap=cm); cb = fig.colorbar(sm_, ax=ax, fraction=0.02, pad=-0.05, shrink=0.4)
cb.set_label("target log2FC, exhausted vs memory (SCC)", fontsize=7)
ax.text(0.0, 1.0, "boxes: Branch 8 regulators (red = activity up, blue = down along the branch; black outline = also DAR in BCC)\n"
        f"outer dots: top {TOP} DE targets per regulator moving with it (grey lines); black arrows: regulator is a target of another regulator",
        transform=ax.transAxes, fontsize=6.5, color=INK2, va="bottom")
ax.set_title("A", loc="left", fontweight="bold", x=-0.02, y=1.04)
# B: coherence
ax = fig.add_subplot(gs[1, 0])
order = C[C.dataset == "SCC"].sort_values("pct_coherent").regulon.tolist()
y = np.arange(len(order))
for k, (ds, col, off) in enumerate([("SCC", "#257de0", -0.2), ("BCC", "#f47230", 0.2)]):
    v = C[C.dataset == ds].set_index("regulon").reindex(order)
    ax.barh(y + off, v.pct_coherent, height=0.38, color=col, label=ds)
ax.axvline(50, color=INK2, ls=":", lw=0.8)
ax.set_yticks(y, [f"{r} ({'↑' if C[(C.regulon == r)].regulon_direction.iloc[0] == 'up' else '↓'})" for r in order], fontsize=6.5)
ax.set_xlabel("% of DE targets moving with the regulon"); ax.set_xlim(0, 100)
ax.legend(frameon=False, fontsize=7, loc="lower right"); ax.tick_params(axis="y", length=0)
ax.set_title("B", loc="left", fontweight="bold", x=-0.35)
# C: target lfc SCC vs BCC
ax = fig.add_subplot(gs[1, 1])
ax.scatter(tt.lfc_SCC, tt.lfc_BCC, s=5, color="#9a9a9a", lw=0)
placed = []  # label the largest changes, skipping any label that would land on one already placed
for g in tt.reindex(tt.lfc_SCC.abs().sort_values(ascending=False).index).head(25).itertuples():
    if len(placed) >= 12 or any(abs(g.lfc_SCC - x) < 0.9 and abs(g.lfc_BCC - y) < 0.45 for x, y in placed):
        continue
    placed.append((g.lfc_SCC, g.lfc_BCC))
    ax.annotate(g.target, (g.lfc_SCC, g.lfc_BCC), fontsize=5.5, color=INK, xytext=(2, 2), textcoords="offset points")
ax.axhline(0, color=INK2, lw=0.5); ax.axvline(0, color=INK2, lw=0.5)
ax.set_xlabel("log2FC exhausted vs memory, SCC Branch 8"); ax.set_ylabel("log2FC, BCC POST-IT memory → exhausted")
ax.text(0.03, 0.97, f"{len(tt)} DE target genes\nr = {np.corrcoef(tt.lfc_SCC, tt.lfc_BCC)[0, 1]:.2f}; "
        f"same sign {100 * np.mean(np.sign(tt.lfc_SCC) == np.sign(tt.lfc_BCC)):.0f}%", transform=ax.transAxes, va="top", fontsize=6.5)
ax.set_title("C", loc="left", fontweight="bold", x=-0.25)
for ext in ["png", "pdf"]:
    fig.savefig(R + f"figures/SI_branch8_network.{ext}", dpi=300, bbox_inches="tight")
print("saved")
