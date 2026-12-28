"""Review, point 3: detail of the SCC vs BCC branch comparison (complements the Venns of script 08).
BCC branches: hand-selected (choose_cells) on separate BCC PRE and POST Monocle 3 graphs
(Master_thesis/HeatmapsCD8BCC.Rmd), one per SCC transition, named after the SCC branch they match:
B2 = PRE memory->effector, B3 = PRE memory->activated, B8pre = PRE memory->exhausted,
B8 = POST memory->exhausted, B9 = POST memory->activated.
Same scores and DAR rule as script 08 (rescored AUCell, Wilcoxon origin vs destination, BH<0.05, |dz|>0.5).
Adds: patients per branch, leave-one-patient-out for BCC branches, per-regulon effect sizes, Fisher summary.
dcp env. Outputs: results/bcc/bcc_branch_patients.csv, bcc_leave_one_patient_out.csv,
figures/SI_bcc_branch8_detail.{png,pdf}
"""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu, fisher_exact, pearsonr
from statsmodels.stats.multitest import multipletests
R = "/home/roger/Itx_anl/Itx_anl/revision2/"; B = R + "results/bcc/"
INK, INK2, SCC_C, BCC_C = "#222222", "#777777", "#257de0", "#f47230"
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK})

import os
ALL = os.environ.get("ALLCELLS") == "1"   # sensitivity: also the BCC branch cells the Seurat ident calls non-CD8 (14a)
TAG = "_allcells" if ALL else ""
zs = lambda a: (lambda b: (b - b.mean()) / b.std())(a.loc[:, a.std() > 0])
auc_b = pd.read_csv(B + "auc_bcc.csv", index_col=0)
if ALL:
    auc_b = pd.concat([auc_b, pd.read_csv(B + "auc_bcc_extra_branch_cells.csv", index_col=0)[auc_b.columns]])
z = {"SCC": zs(pd.read_csv(B + "auc_scc_rescored.csv", index_col=0)), "BCC": zs(auc_b)}
U = z["SCC"].columns.intersection(z["BCC"].columns); z = {k: v[U] for k, v in z.items()}
pt = pd.read_csv(R + "results/branch_pseudotime.csv", dtype={"branch": str})
pt = pt[pt.lineage == "CD8"].copy(); pt["patient"] = pt.cell.str.extract(r"\.(su\d+)\.")[0]
END = {"2": ("CD8_mem", "CD8_eff"), "3": ("CD8_mem", "CD8_act"), "8": ("CD8_mem", "CD8_ex"), "9": ("CD8_mem", "CD8_act")}
END.update({"B" + k: v for k, v in END.items()}); END["B8pre"] = END["8"]
PAIRS = [("2", "B2", "memory → effector", "PRE vs PRE"), ("3", "B3", "memory → activated", "PRE vs PRE"),
         ("9", "B9", "memory → activated", "POST vs POST"), ("8", "B8pre", "memory → exhausted", "SCC POST vs BCC PRE"),
         ("8", "B8", "memory → exhausted", "POST vs POST")]


def cells(ds, br, drop=None):
    s = pt[(pt.dataset == ds) & (pt.branch == br) & pt.cell.isin(z[ds].index)]
    return s[s.patient != drop] if drop else s


def dars(ds, br, drop=None):
    s = cells(ds, br, drop); o, d = END[br]
    zo, zd = z[ds].loc[s.cell[s.state == o]], z[ds].loc[s.cell[s.state == d]]
    p = np.array([mannwhitneyu(zd[c], zo[c]).pvalue for c in U])
    df = pd.DataFrame({"delta_z": (zd.mean() - zo.mean()).values,
                       "padj": multipletests(np.nan_to_num(p, nan=1.0), method="fdr_bh")[1]}, index=U)
    df["DAR"] = (df.padj < 0.05) & (df.delta_z.abs() > 0.5)
    return df


def fisher(a, b):
    A, Bs = set(a.index[a.DAR]), set(b.index[b.DAR]); sh = A & Bs
    odds, p = fisher_exact([[len(sh), len(A - Bs)], [len(Bs - A), len(U) - len(A | Bs)]], alternative="greater")
    conc = 100 * np.mean([np.sign(a.delta_z[r]) == np.sign(b.delta_z[r]) for r in sh]) if sh else np.nan
    return dict(n_SCC=len(A), n_BCC=len(Bs), shared=len(sh), odds_ratio=odds, fisher_p=p, concordance_pct=conc)


# ---- patients per branch (both ends) ----
prow = []
for ds, br in [("SCC", s) for s, *_ in PAIRS[::2]] + [("SCC", "8")] + [("BCC", b) for _, b, *_ in PAIRS]:
    s = cells(ds, br); o, d = END[br]
    for p, g in s.groupby("patient"):
        prow.append(dict(dataset=ds, branch=br, patient=p, n=len(g), n_origin=(g.state == o).sum(), n_dest=(g.state == d).sum()))
pp = pd.DataFrame(prow).drop_duplicates()
pp["pct"] = 100 * pp.n / pp.groupby(["dataset", "branch"]).n.transform("sum")
pp.to_csv(B + f"bcc_branch_patients{TAG}.csv", index=False)
summ = pp.groupby(["dataset", "branch"]).agg(cells=("n", "sum"), patients=("patient", "size"),
        patients_ge5pct=("pct", lambda x: (x >= 5).sum()),
        patients_ge30_both_ends=("n_origin", lambda x: 0), top_patient_pct=("pct", "max"))
for (ds, br), g in pp.groupby(["dataset", "branch"]):
    summ.loc[(ds, br), "patients_ge30_both_ends"] = ((g.n_origin >= 30) & (g.n_dest >= 30)).sum()
    summ.loc[(ds, br), "top_patient"] = g.loc[g.pct.idxmax(), "patient"]
print(summ.round(1).to_string())

# ---- Fisher + leave-one-patient-out on the BCC side ----
D = {("SCC", s): dars("SCC", s) for s in ["2", "3", "8", "9"]}
lo = []
for s, b, lab, cmp in PAIRS:
    D[("BCC", b)] = dars("BCC", b); D[("BCC", b)].to_csv(B + f"branch_dars_BCC_{b}{TAG}.csv")
    lo.append(dict(SCC=s, BCC=b, label=lab, comparison=cmp, dropped="none", **fisher(D[("SCC", s)], D[("BCC", b)])))
    big = pp[(pp.dataset == "BCC") & (pp.branch == b) & (pp.pct >= 5)].patient
    for p in big:
        lo.append(dict(SCC=s, BCC=b, label=lab, comparison=cmp, dropped=p, **fisher(D[("SCC", s)], dars("BCC", b, p))))
lo = pd.DataFrame(lo); lo.to_csv(B + f"bcc_leave_one_patient_out{TAG}.csv", index=False)
print(lo.round(4).to_string(index=False))

# ---------------- figure ----------------
fig = plt.figure(figsize=(7.4, 8.8))
gs = fig.add_gridspec(3, 2, height_ratios=[1.0, 1.3, 0.55], hspace=0.65, wspace=0.95)
# A: patient composition
ax = fig.add_subplot(gs[0, :])
pats = sorted(pp[pp.dataset == "BCC"].patient.unique())
cmap = plt.get_cmap("tab20")(np.linspace(0, 1, 20))
PCOL = {p: cmap[i] for i, p in enumerate(pats)}
meta = pd.read_csv(B + "bcc_cd8_meta.csv"); meta = meta[meta.ident.str.startswith("CD8")]
bars = [("All BCC CD8⁺, PRE-IT", meta[meta.treatment == "pre"].patient.value_counts(), True),
        ("BCC B2  memory → effector (PRE)", None, False), ("BCC B3  memory → activated (PRE)", None, False),
        ("BCC B8pre  memory → exhausted (PRE)", None, False),
        ("All BCC CD8⁺, POST-IT", meta[meta.treatment == "post"].patient.value_counts(), True),
        ("BCC B9  memory → activated (POST)", None, False), ("BCC B8  memory → exhausted (POST)", None, False)]
keys = {1: "B2", 2: "B3", 3: "B8pre", 5: "B9", 6: "B8"}
yl = []
for i, (lab, v, ref) in enumerate(bars):
    if v is None:
        g = pp[(pp.dataset == "BCC") & (pp.branch == keys[i])].set_index("patient").n
        v = g
    v = v.reindex(pats, fill_value=0); pct = 100 * v / v.sum(); left = 0; y = i + (0.5 if i >= 4 else 0)
    for p in pats:
        ax.barh(y, pct[p], left=left, height=0.78, color=PCOL[p], alpha=0.45 if ref else 1, edgecolor="white", lw=0.8)
        if pct[p] >= 8: ax.text(left + pct[p] / 2, y, f"{pct[p]:.0f}", ha="center", va="center", fontsize=6.5, color=INK)
        left += pct[p]
    k = keys.get(i)
    extra = "" if ref else f"  ·  {int(summ.loc[('BCC', k), 'patients_ge5pct'])} patients ≥5%"
    ax.text(101.5, y, f"{int(v.sum()):,}{extra}", va="center", fontsize=6.5, color=INK2)
    yl.append((y, lab, ref))
ax.set_yticks([a for a, _, _ in yl], [b for _, b, _ in yl])
for t, (_, _, ref) in zip(ax.get_yticklabels(), yl):
    t.set_fontweight("bold" if ref else "normal")
ax.invert_yaxis(); ax.set_xlim(0, 100); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False)
ax.set_xlabel("% of cells from each BCC patient")
ax.legend([plt.Rectangle((0, 0), 1, 1, color=PCOL[p]) for p in pats], pats, ncol=11, frameon=False, fontsize=6.5,
          loc="lower left", bbox_to_anchor=(-0.02, 1.0), handlelength=1, columnspacing=0.7)
ax.set_title("A", loc="left", fontweight="bold", x=-0.42, y=1.05)
# B: of the SCC DARs, % that are also DARs in the matching BCC branch, vs chance; range = leave one BCC patient out
ax = fig.add_subplot(gs[1, 0])
ORDER = [4, 3, 2, 1, 0]   # memory->exhausted first, control (memory->effector) last
ROWLAB = {"B8": "memory → exhausted\nSCC POST vs BCC POST", "B8pre": "memory → exhausted\nSCC POST vs BCC PRE",
          "B9": "memory → activated\nSCC POST vs BCC POST", "B3": "memory → activated\nSCC PRE vs BCC PRE",
          "B2": "memory → effector (control)\nSCC PRE vs BCC PRE"}
ROWCOL = {"B8": SCC_C, "B8pre": SCC_C, "B9": "#555555", "B3": "#555555", "B2": "#bbbbbb"}
for y, k in enumerate(ORDER):
    sc_, b_, lab, cmp = PAIRS[k]
    g = lo[lo.BCC == b_]; full = g[g.dropped == "none"].iloc[0]; rest = g[g.dropped != "none"]
    obs = 100 * full.shared / full.n_SCC; chance = 100 * full.n_BCC / len(U)
    loo = 100 * rest.shared / rest.n_SCC
    ax.barh(y, obs, height=0.62, color=ROWCOL[b_], zorder=2)
    ax.plot([loo.min(), loo.max()], [y, y], color=INK, lw=1.0, zorder=3)
    ax.scatter(loo, [y] * len(loo), s=7, color=INK, zorder=4)
    ax.plot([chance, chance], [y - 0.38, y + 0.38], color=INK, lw=2.2, zorder=5, solid_capstyle="butt")
    pstr = f"{full.fisher_p:.1e}".replace("e-0", "e-") if full.fisher_p < 0.01 else f"{full.fisher_p:.2f}"
    ax.text(103, y - 0.13, f"{int(full.shared)} of {int(full.n_SCC)}  ·  P = {pstr}", va="center", fontsize=6.3, color=INK)
    ax.text(103, y + 0.22, f"same direction: {full.concordance_pct:.0f}%", va="center", fontsize=5.8, color=INK2)
ax.set_yticks(range(len(ORDER)), [ROWLAB[PAIRS[k][1]] for k in ORDER], fontsize=6.3)
ax.invert_yaxis(); ax.set_xlim(0, 100); ax.tick_params(axis="y", length=0)
ax.set_xlabel("% of SCC branch DARs that are also\nDARs in the matching BCC branch")
ax.plot([], [], color=INK, lw=2.2, label="expected by chance")
ax.plot([], [], color=INK, lw=1.0, marker="o", ms=2.5, label="leaving out one BCC patient")
ax.legend(frameon=False, fontsize=6, loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=2, handlelength=1.5)
ax.set_title("B", loc="left", fontweight="bold", x=-0.95, y=1.07)
# C: scatter dz SCC B8 vs BCC B8
ax = fig.add_subplot(gs[1, 1])
a, b = D[("SCC", "8")], D[("BCC", "B8")]
cat = np.where(a.DAR & b.DAR, "both", np.where(a.DAR, "SCC only", np.where(b.DAR, "BCC only", "neither")))
for c, col, s in [("neither", "#d0d0d0", 5), ("BCC only", BCC_C, 8), ("SCC only", SCC_C, 10), ("both", INK, 14)]:
    m = cat == c; ax.scatter(a.delta_z[m], b.delta_z[m], s=s, color=col, lw=0, label=f"DAR in {c} ({m.sum()})")
lab_r = [r for r in a.index[cat == "both"] if abs(b.delta_z[r]) > 1.15 or abs(a.delta_z[r]) > 0.8]
for r in lab_r:
    ax.annotate(r.replace("(+)", ""), (a.delta_z[r], b.delta_z[r]), fontsize=5.5, color=INK, xytext=(2, 2), textcoords="offset points")
ax.axhline(0, color=INK2, lw=0.5); ax.axvline(0, color=INK2, lw=0.5)
ax.text(0.03, 0.97, f"Pearson r = {pearsonr(a.delta_z, b.delta_z).statistic:.2f}\n(all {len(U)} regulons)",
        transform=ax.transAxes, va="top", fontsize=6.5)
ax.set_xlabel("Δz along SCC Branch 8 (POST)"); ax.set_ylabel("Δz along BCC memory → exhausted (POST)")
ax.legend(frameon=False, fontsize=6, loc="lower right", markerscale=1.3)
ax.set_title("C", loc="left", fontweight="bold", x=-0.42)
# D: the 21 SCC Branch 8 regulons, delta z in SCC and in the BCC memory->exhausted branches (frame = DAR there)
ax = fig.add_subplot(gs[2, :])
bp = D[("BCC", "B8pre")]
regs = sorted(a.index[a.DAR].tolist(), key=lambda r: a.delta_z[r])
rows = [("SCC Branch 8 (POST-IT)", a), ("BCC memory → exhausted (POST-IT)", b), ("BCC memory → exhausted (PRE-IT)", bp)]
M = np.array([[d.delta_z[r] for r in regs] for _, d in rows])
im = ax.imshow(M, aspect="auto", cmap="RdBu_r", vmin=-2, vmax=2)
for i, (_, d) in enumerate(rows):
    for j, r in enumerate(regs):
        v = M[i, j]
        ax.text(j, i, f"{v:+.1f}".replace("+", ""), ha="center", va="center", fontsize=5.6,
                color="white" if abs(v) > 1.2 else INK)
        if d.DAR[r]:
            ax.add_patch(plt.Rectangle((j - 0.46, i - 0.44), 0.92, 0.88, fill=False, ec=INK, lw=1.1))
nb = int(b.DAR[regs].sum()); nbs = int(sum(np.sign(b.delta_z[r]) == np.sign(a.delta_z[r]) for r in regs))
npp = int(bp.DAR[regs].sum()); nps = int(sum(np.sign(bp.delta_z[r]) == np.sign(a.delta_z[r]) for r in regs))
ax.set_yticks(range(3), [rows[0][0] + "\nall 21 are DARs (by definition)",
                         rows[1][0] + f"\nDAR {nb}/21 · same direction {nbs}/21",
                         rows[2][0] + f"\nDAR {npp}/21 · same direction {nps}/21"], fontsize=6.5)
ax.set_xticks(range(len(regs)), [r.replace("(+)", "") for r in regs], rotation=60, ha="right", fontsize=7)
ax.tick_params(length=0)
for sp in ax.spines.values(): sp.set_visible(False)
nd = int((a.delta_z[regs] < 0).sum())
ax.axvline(nd - 0.5, color="white", lw=3)
ax.text((nd - 1) / 2, -0.75, "activity decreases from memory to exhausted", ha="center", fontsize=6.5, color="#2c6fb7")
ax.text(nd + (len(regs) - nd - 1) / 2, -0.75, "activity increases", ha="center", fontsize=6.5, color="#c0392b")
cb = fig.colorbar(im, ax=ax, orientation="vertical", fraction=0.015, pad=0.02)
cb.set_label("Δz, exhausted − memory", fontsize=6.5); cb.ax.tick_params(labelsize=6)
ax.set_title("D", loc="left", fontweight="bold", x=-0.3, y=1.15)
ax.text(0, 1.22, "The 21 SCC Branch 8 regulons in BCC (number = Δz; black frame = DAR in that branch)",
        transform=ax.transAxes, fontsize=7.5, color=INK)
for ext in ["png", "pdf"]:
    fig.savefig(R + f"figures/SI_bcc_branch8_detail{TAG}.{ext}", dpi=300, bbox_inches="tight")
print("saved")
