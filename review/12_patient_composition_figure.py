"""Review, point 2: replacement for the pies + per-patient trajectory graphs (SI Fig. 11).
A: share of each patient's cells in every branch (100% stacked bars), with the share of each patient among ALL
   cells of that lineage and condition as a reference row, so a branch dominated by one patient can be read
   against how much of the sample that patient is.
B: CD8 state composition of each patient x condition: shows which route each patient's cells can take
   (su010 POST-IT = memory + exhausted, few activated; su011 POST-IT = activated-rich).
"""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
R = "/home/roger/Itx_anl/Itx_anl/revision2/"
PAT = {"su010": "#1b9e77", "su011": "#d95f02", "su013": "#7570b3", "su014": "#e7298a"}   # as in SI Fig. 12
STATE = [("CD8_Naive", "naive", "#8dd3c7"), ("CD8_mem", "memory", "#4c72b0"), ("CD8_eff", "effector", "#55a868"),
         ("CD8_act", "activated", "#dd8452"), ("CD8_ex", "exhausted", "#c44e52"), ("CD8_ex_act", "exhausted/activated", "#8172b3")]
INK, INK2 = "#222222", "#777777"
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
                     "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK})

br = pd.read_csv(R + "results/branch_cells_per_patient.csv", dtype={"branch": str})
cd8 = pd.read_csv(R + "results/cd8_cells_umap_patient.csv")
geo = pd.read_csv("/home/roger/Github/Master_thesis/GSE123813_scc_metadata.txt.gz", sep="\t")
cd4 = geo[geo.cluster.isin(["Naive", "Treg", "Tfh", "Th17"])].rename(columns={"treatment": "condition"})

rows = []   # (label, counts per patient, is_reference)
for lin, allc in [("CD8", cd8), ("CD4", cd4)]:
    for cond in ["pre", "post"]:
        tot = allc[allc.condition == cond].patient.value_counts().reindex(list(PAT), fill_value=0)
        rows.append((f"All {lin}⁺ cells, {cond.upper()}-IT", tot.values, True))
        for _, r in br[(br.lineage == lin) & (br.condition == cond)].iterrows():
            rows.append((f"Branch {r.branch}: {r.label.replace('->', ' → ')}", r[list(PAT)].values.astype(int), False))

fig = plt.figure(figsize=(7.2, 11.0))
gs = fig.add_gridspec(3, 1, height_ratios=[2.6, 1.0, 1.0], hspace=0.25)
ax = fig.add_subplot(gs[0])
y, ys, gap = 0, [], []
for lab, v, ref in rows:
    if ref and ys: y += 0.7; gap.append(y - 0.85)
    ys.append(y); y += 1
ys = np.array(ys)
for (lab, v, ref), yy in zip(rows, ys):
    pct = 100 * v / v.sum(); left = 0
    for p, c, val in zip(PAT, PAT.values(), pct):
        ax.barh(yy, val, left=left, height=0.78, color=c, alpha=0.45 if ref else 1, edgecolor="white", lw=1)
        if val >= 9:
            ax.text(left + val / 2, yy, f"{val:.0f}", ha="center", va="center", fontsize=7, color=INK if ref else "white")
        left += val
    ax.text(101.5, yy, f"{v.sum():,}", va="center", fontsize=7, color=INK2)
ax.set_yticks(ys, [r[0] for r in rows])
for t, r in zip(ax.get_yticklabels(), rows):
    if r[2]: t.set_fontweight("bold")
ax.invert_yaxis(); ax.set_xlim(0, 100); ax.tick_params(axis="y", length=0)
ax.set_xlabel("% of cells from each patient"); ax.text(101.5, -1.0, "cells", fontsize=7, color=INK2)
ax.legend([plt.Rectangle((0, 0), 1, 1, color=c) for c in PAT.values()], list(PAT), ncol=4, frameon=False,
          loc="lower left", bbox_to_anchor=(0, 1.0))
ax.set_title("A", loc="left", fontweight="bold", x=-0.52, y=1.0)

# B, C: state composition per patient x condition (CD8 = B, CD4 = C)
STATE4 = [("Naive", "naive", "#8dd3c7"), ("Treg", "Treg", "#c44e52"), ("Tfh", "Tfh", "#8172b3"), ("Th17", "Th17", "#55a868")]


def composition(ax, cells, col_state, states, lin, letter):
    labs = []
    for i, (c, p) in enumerate([(c, p) for c in ["pre", "post"] for p in PAT]):
        s = cells[(cells.condition == c) & (cells.patient == p)][col_state].value_counts()
        n = s.sum(); left = 0; y0 = i + (0.6 if c == "post" else 0)
        for k, lab, col in states:
            val = 100 * s.get(k, 0) / n
            ax.barh(y0, val, left=left, height=0.78, color=col, edgecolor="white", lw=1)
            if val >= 9: ax.text(left + val / 2, y0, f"{val:.0f}", ha="center", va="center", fontsize=7, color="white")
            left += val
        ax.text(101.5, y0, f"{n:,}" + ("  (too few cells)" if n < (300 if lin == "CD8" else 30) else ""), va="center", fontsize=7, color=INK2)
        labs.append((y0, f"{p}, {c.upper()}-IT"))
    ax.set_yticks([l[0] for l in labs], [l[1] for l in labs]); ax.invert_yaxis(); ax.set_xlim(0, 100)
    ax.tick_params(axis="y", length=0); ax.set_xlabel(f"% of the patient's {lin}⁺ cells in each state")
    ax.legend([plt.Rectangle((0, 0), 1, 1, color=c) for _, _, c in states], [l for _, l, _ in states], ncol=6,
              frameon=False, loc="lower left", bbox_to_anchor=(-0.02, 1.0), fontsize=7, handlelength=1, columnspacing=0.8)
    ax.set_title(letter, loc="left", fontweight="bold", x=-0.52, y=1.0)


composition(fig.add_subplot(gs[1]), cd8, "state", STATE, "CD8", "B")
composition(fig.add_subplot(gs[2]), cd4, "cluster", STATE4, "CD4", "C")
for ext in ["png", "pdf"]:
    fig.savefig(R + f"figures/SI_patient_composition.{ext}", dpi=300, bbox_inches="tight")
print("saved")
