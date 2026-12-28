"""Review, point 2: patient contribution to trajectories, branches and regulon changes.

(a) Monocle 3 principal graphs fitted per patient (thin coloured) over the pooled graph (thick black),
    same UMAP as Fig. 2A/B  -> figures/SI_patient_trajectories_CD8.png
(b) cells per patient in each branch (pie charts, SCC CD8 + CD4) -> figures/SI_patient_pies.png,
    results/branch_cells_per_patient.csv
(c) per-patient reproducibility of branch DARs: for each branch and patient with >= 30 origin and
    >= 30 destination cells, recompute delta z of the pooled DARs and report sign agreement and
    Pearson r with the pooled delta z -> results/branch_dar_patient_consistency.csv,
    figures/SI_patient_dar_consistency.png
(d) per-patient condition DARs (POST vs PRE) for the regulons named in the text
    -> results/condition_dar_per_patient.csv
"""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import pearsonr

R = "/home/roger/Itx_anl/Itx_anl/revision2/"
AUC = {"CD8": "/home/roger/Github/Master_thesis/python/totscd8/auc_mtx.csv",
       "CD4": "/home/roger/Github/Master_thesis/python/totscd4/auc_mtx.csv"}
PAT_COL = {"su010": "#1b9e77", "su011": "#d95f02", "su013": "#7570b3", "su014": "#e7298a"}
STATE_COL = {"CD8_Naive": "#8dd3c7", "CD8_mem": "#4c72b0", "CD8_eff": "#55a868", "CD8_act": "#dd8452",
             "CD8_ex": "#c44e52", "CD8_ex_act": "#8172b3"}
ENDS = {("CD8", "1"): ("CD8_naive", "CD8_mem"), ("CD8", "2"): ("CD8_mem", "CD8_eff"),
        ("CD8", "3"): ("CD8_mem", "CD8_act"), ("CD8", "4"): ("CD8_act", "CD8_ex"),
        ("CD8", "5"): ("CD8_act", "CD8_ex"), ("CD8", "6"): ("CD8_ex", "CD8_ex_act"),
        ("CD8", "7"): ("CD8_ex", "CD8_ex"), ("CD8", "8"): ("CD8_mem", "CD8_ex"),
        ("CD8", "9"): ("CD8_mem", "CD8_act"), ("CD8", "10"): ("CD8_act", "CD8_ex"),
        ("CD4", "1"): ("Naive", "Treg"), ("CD4", "2"): ("Naive", "Th17"), ("CD4", "3"): ("Naive", "Tfh"),
        ("CD4", "4"): ("Naive", "Tfh"), ("CD4", "5"): ("Naive", "Treg")}
patient = lambda cells: cells.str.extract(r"\.(su\d+)\.")[0]

# ---------------- (a) per-patient trajectories ----------------
cells = pd.read_csv(R + "results/cd8_cells_umap_patient.csv")
edges = pd.read_csv(R + "results/per_patient_graph_edges.csv")
fig, axes = plt.subplots(2, 5, figsize=(25, 10))
for r, cnd in enumerate(["pre", "post"]):
    c = cells[cells.condition == cnd]
    ax = axes[r, 0]
    ax.scatter(c.UMAP1, c.UMAP2, s=1, c=c.state.map(STATE_COL).fillna("grey"), alpha=0.25, rasterized=True)
    for fit, e in edges[edges.condition == cnd].groupby("fit"):
        allfit = fit == "all"
        for x1, y1, x2, y2 in e[["x1", "y1", "x2", "y2"]].values:
            ax.plot([x1, x2], [y1, y2], c="black" if allfit else PAT_COL[fit],
                    lw=4 if allfit else 1.3, alpha=0.6 if allfit else 0.95, zorder=3 if allfit else 4)
    ax.set_title(f"{cnd.upper()}-IT: pooled graph (thick) + per-patient graphs (thin)", fontsize=10)
    hs = [plt.Line2D([], [], c="black", lw=4)] + [plt.Line2D([], [], c=v, lw=1.5) for v in PAT_COL.values()]
    ax.legend(hs, ["pooled"] + list(PAT_COL), fontsize=8, loc="best", frameon=False)
    for k, p in enumerate(PAT_COL, start=1):
        ax = axes[r, k]
        ax.scatter(c.UMAP1, c.UMAP2, s=1, c="#e6e6e6", rasterized=True)
        cp = c[c.patient == p]
        ax.scatter(cp.UMAP1, cp.UMAP2, s=2, c=cp.state.map(STATE_COL).fillna("grey"), alpha=0.6, rasterized=True)
        e = edges[(edges.condition == cnd) & (edges.fit == p)]
        for x1, y1, x2, y2 in e[["x1", "y1", "x2", "y2"]].values:
            ax.plot([x1, x2], [y1, y2], c=PAT_COL[p], lw=2)
        note = "" if len(e) else "\n(too few cells for a trajectory)"
        ax.set_title(f"{cnd.upper()}-IT {p}: {len(cp)} cells{note}", fontsize=10)
for ax in axes.ravel():
    ax.set_xticks([]); ax.set_yticks([])
hs = [plt.Rectangle((0, 0), 1, 1, color=v) for v in STATE_COL.values()]
fig.legend(hs, list(STATE_COL), loc="upper center", bbox_to_anchor=(0.5, 0.02), ncol=6)
fig.suptitle("CD8⁺ T cells (SCC): Monocle 3 trajectories fitted per patient on the UMAP of Fig. 2A/B "
             "(patients with ≥300 cells per condition)", fontsize=12)
fig.tight_layout()
for ext in ("png", "pdf"): fig.savefig(R + f"figures/SI_patient_trajectories_CD8.{ext}", dpi=170, bbox_inches="tight")

# ---------------- (b) pies ----------------
pt = pd.read_csv(R + "results/branch_pseudotime.csv", dtype={"branch": str})
pt = pt[pt.dataset == "SCC"].copy()
pt["patient"] = patient(pt.cell)
tab = pt.groupby(["lineage", "branch", "condition", "label", "patient"]).size().unstack(fill_value=0)
tab = tab.reindex(columns=list(PAT_COL), fill_value=0)
tab["n"] = tab.sum(1)
for p in PAT_COL: tab[p + "_pct"] = (100 * tab[p] / tab.n).round(1)
tab = tab.reset_index()
tab["order"] = tab.branch.astype(int) + np.where(tab.lineage == "CD4", 100, 0)
tab = tab.sort_values("order").drop(columns="order")
tab.to_csv(R + "results/branch_cells_per_patient.csv", index=False)
print(tab.to_string(index=False))
fig, axes = plt.subplots(3, 5, figsize=(17, 11))
for ax, (_, row) in zip(axes.ravel(), tab.iterrows()):
    v = row[list(PAT_COL)].astype(float).values
    ax.pie(v, colors=list(PAT_COL.values()), startangle=90, counterclock=False,
           wedgeprops=dict(edgecolor="white"),
           autopct=lambda x: f"{x:.0f}%" if x >= 5 else "", textprops=dict(fontsize=9, color="white"))
    ax.set_title(f"{row.lineage} branch {row.branch} ({row.condition.upper()}-IT)\n{row.label}\nn = {row.n} cells", fontsize=9)
fig.legend([plt.Rectangle((0, 0), 1, 1, color=v) for v in PAT_COL.values()], list(PAT_COL),
           loc="upper center", bbox_to_anchor=(0.5, 0.03), ncol=4)
fig.suptitle("Cells contributed by each patient to each trajectory branch (SCC)", fontsize=13)
fig.tight_layout()
for ext in ("png", "pdf"): fig.savefig(R + f"figures/SI_patient_pies.{ext}", dpi=170, bbox_inches="tight")

# ---------------- (c) per-patient branch DAR consistency ----------------
MIN = 30
rows = []
zs = {}
for lin in ["CD8", "CD4"]:
    auc = pd.read_csv(AUC[lin], index_col=0); auc = auc.loc[:, auc.std() > 0]
    zs[lin] = z = (auc - auc.mean()) / auc.std()
    d = pd.read_csv(R + f"results/branch_dars_{lin}.csv", dtype={"branch": str})
    for br in sorted(d.branch.unique(), key=int):
        dars = d[(d.branch == br) & d.DAR].set_index("regulon")
        sub = pt[(pt.lineage == lin) & (pt.branch == br)]
        o, dst = ENDS[(lin, br)]
        if o == dst:
            q1, q2 = sub.pseudotime.quantile([1 / 3, 2 / 3])
            sub = sub.assign(grp=np.where(sub.pseudotime <= q1, "o", np.where(sub.pseudotime >= q2, "d", "")))
        else:
            sub = sub.assign(grp=np.where(sub.state == o, "o", np.where(sub.state == dst, "d", "")))
        for p in PAT_COL:
            sp = sub[sub.patient == p]
            no, nd = (sp.grp == "o").sum(), (sp.grp == "d").sum()
            rec = dict(lineage=lin, branch=br, label=sub.label.iloc[0], condition=sub.condition.iloc[0],
                       patient=p, n_origin=no, n_dest=nd, n_DARs=len(dars))
            if no >= MIN and nd >= MIN and len(dars) >= 3:
                dz = z.loc[sp.cell[sp.grp == "d"], dars.index].mean() - z.loc[sp.cell[sp.grp == "o"], dars.index].mean()
                rec.update(sign_agreement=round(100 * (np.sign(dz) == np.sign(dars.delta_z)).mean(), 1),
                           pearson_r=round(pearsonr(dz, dars.delta_z)[0], 3))
            rows.append(rec)
cons = pd.DataFrame(rows)
cons.to_csv(R + "results/branch_dar_patient_consistency.csv", index=False)
piv = cons.pivot_table(index=["lineage", "branch", "condition", "label"], columns="patient",
                       values="sign_agreement").reindex(columns=list(PAT_COL))
piv = piv.reset_index(); piv["o"] = piv.branch.astype(int) + np.where(piv.lineage == "CD4", 100, 0)
piv = piv.sort_values("o")
print(piv.drop(columns="o").to_string(index=False))
fig, ax = plt.subplots(figsize=(7, 8))
m = piv[list(PAT_COL)].values.astype(float)
im = ax.imshow(m, cmap="RdYlGn", vmin=50, vmax=100)
for i in range(m.shape[0]):
    for j in range(m.shape[1]):
        ax.text(j, i, "n.a." if np.isnan(m[i, j]) else f"{m[i, j]:.0f}", ha="center", va="center", fontsize=8)
ax.set_xticks(range(4)); ax.set_xticklabels(list(PAT_COL))
ax.set_yticks(range(len(piv)))
ax.set_yticklabels([f"{r.lineage} B{r.branch} {r.condition.upper()}: {r.label}" for r in piv.itertuples()], fontsize=8)
plt.colorbar(im, label="% of pooled branch DARs changing in the same direction in the patient")
ax.set_title(f"Per-patient reproducibility of branch DARs\n(n.a.: patient has < {MIN} origin or destination cells)", fontsize=10)
fig.tight_layout()
for ext in ("png", "pdf"): fig.savefig(R + f"figures/SI_patient_dar_consistency.{ext}", dpi=170, bbox_inches="tight")

# ---------------- (d) condition DARs per patient for the regulons named in the text ----------------
meta = pd.read_csv(R + "results/cd8_cells_umap_patient.csv")
z = zs["CD8"]
meta = meta[meta.cell.isin(z.index)]
named = {"CD8_mem": ["EOMES(+)", "STAT5A(+)"], "CD8_act": ["JUN(+)", "FOS(+)"],
         "CD8_ex": ["TCF7(+)", "EOMES(+)", "NFATC2(+)", "PRDM1(+)", "IRF4(+)"]}
rows = []
for st, regs in named.items():
    for p in ["all"] + list(PAT_COL):
        mm = meta[(meta.state == st) & ((meta.patient == p) | (p == "all"))]
        pre, post = mm.cell[mm.condition == "pre"], mm.cell[mm.condition == "post"]
        for reg in regs:
            ok = len(pre) >= MIN and len(post) >= MIN and reg in z.columns
            rows.append(dict(state=st, regulon=reg, patient=p, n_pre=len(pre), n_post=len(post),
                             delta_z_post_minus_pre=round(z.loc[post, reg].mean() - z.loc[pre, reg].mean(), 3) if ok else np.nan))
dd = pd.DataFrame(rows)
dd.to_csv(R + "results/condition_dar_per_patient.csv", index=False)
print(dd.pivot_table(index=["state", "regulon"], columns="patient", values="delta_z_post_minus_pre").to_string())
