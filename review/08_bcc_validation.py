"""Review, point 3: do the SCC branch regulatory programs reproduce in BCC (same cohort, Yost et al.)?

1. Score the SCC CD8 regulons (rebuilt from the pySCENIC motif table, identical gene sets) with AUCell in
   all SCC CD8 cells and all BCC CD8 cells; z-score per regulon within each dataset.
2. Branch DARs in each dataset with the rule of 02_branch_dars_heatmaps.py (origin vs destination state,
   Wilcoxon, BH < 0.05, |delta z| > 0.5).
3. For matched branches, Venn of DARs + one-sided Fisher exact test (universe = regulons scored in both)
   and direction concordance of shared DARs. Sensitivity: BCC without patient su010 (ID also in SCC).
4. Optional: treatment-responsive DARs (POST vs PRE within each CD8 state, rule of the manuscript:
   |median z difference| > 0.5, t-test BH < 0.05) compared between SCC and BCC the same way.
Outputs in results/bcc/ and figures/SI_bcc_*.png
"""
import pickle, numpy as np, pandas as pd, loompy, scipy.io, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib_venn import venn2
from scipy.stats import mannwhitneyu, ttest_ind, fisher_exact
from statsmodels.stats.multitest import multipletests
from pyscenic.aucell import aucell

R = "/home/roger/Itx_anl/Itx_anl/revision2/"
B = R + "results/bcc/"
regs = pickle.load(open(B + "scc_cd8_regulons.pkl", "rb"))


def score_scc():
    with loompy.connect("/home/roger/Github/Master_thesis/python/totscd8/filtered.loom", "r", validate=False) as ds:
        ex = pd.DataFrame(ds[:, :].T, index=ds.ca.CellID, columns=ds.ra.Gene)
    return aucell(ex, regs, num_workers=12, seed=0)


def score_bcc():
    m = scipy.io.mmread(B + "bcc_cd8_counts.mtx").tocsc()
    genes = open(B + "bcc_cd8_genes.txt").read().split()
    meta = pd.read_csv(B + "bcc_cd8_meta.csv")
    keep = meta.ident.str.startswith("CD8").values          # CD8 states only
    ex = pd.DataFrame(m[:, keep].T.toarray(), index=meta.cell[keep], columns=genes)
    return aucell(ex, regs, num_workers=12, seed=0)


def zscore(a):
    a = a.loc[:, a.std() > 0]
    return (a - a.mean()) / a.std()


try:
    auc_scc = pd.read_csv(B + "auc_scc_rescored.csv", index_col=0)
    auc_bcc = pd.read_csv(B + "auc_bcc.csv", index_col=0)
except FileNotFoundError:
    auc_scc = score_scc(); auc_scc.to_csv(B + "auc_scc_rescored.csv")
    auc_bcc = score_bcc(); auc_bcc.to_csv(B + "auc_bcc.csv")
z = {"SCC": zscore(auc_scc), "BCC": zscore(auc_bcc)}
universe = z["SCC"].columns.intersection(z["BCC"].columns)
z = {k: v[universe] for k, v in z.items()}
print("regulons scored in both datasets:", len(universe))

pt = pd.read_csv(R + "results/branch_pseudotime.csv", dtype={"branch": str})
pt = pt[pt.lineage == "CD8"].copy()
pt["patient"] = pt.cell.str.extract(r"\.(su\d+)\.")[0]
ENDS = {"2": ("CD8_mem", "CD8_eff"), "3": ("CD8_mem", "CD8_act"), "8": ("CD8_mem", "CD8_ex"),
        "9": ("CD8_mem", "CD8_act"), "B2": ("CD8_mem", "CD8_eff"), "B3": ("CD8_mem", "CD8_act"),
        "B8": ("CD8_mem", "CD8_ex"), "B8pre": ("CD8_mem", "CD8_ex"), "B9": ("CD8_mem", "CD8_act")}


def branch_dars(ds, br, drop_patient=None):
    sub = pt[(pt.dataset == ds) & (pt.branch == br) & pt.cell.isin(z[ds].index)]
    if drop_patient:
        sub = sub[sub.patient != drop_patient]
    o, d = ENDS[br]
    zo, zd = z[ds].loc[sub.cell[sub.state == o]], z[ds].loc[sub.cell[sub.state == d]]
    p = np.array([mannwhitneyu(zd[c], zo[c]).pvalue for c in universe])
    df = pd.DataFrame({"regulon": universe, "delta_z": (zd.mean() - zo.mean()).values,
                       "padj": multipletests(np.nan_to_num(p, nan=1.0), method="fdr_bh")[1]})
    df["DAR"] = (df.padj < 0.05) & (df.delta_z.abs() > 0.5)
    df.attrs["n"] = (len(zo), len(zd))
    return df.set_index("regulon")


def compare(a, b):
    A, Bs = set(a.index[a.DAR]), set(b.index[b.DAR])
    sh = A & Bs
    tab = [[len(sh), len(A - Bs)], [len(Bs - A), len(universe) - len(A | Bs)]]
    odds, p = fisher_exact(tab, alternative="greater")
    conc = np.mean(np.sign(a.loc[list(sh), "delta_z"]) == np.sign(b.loc[list(sh), "delta_z"])) if sh else np.nan
    return dict(n_SCC=len(A), n_BCC=len(Bs), shared=len(sh),
                pct_SCC_shared=round(100 * len(sh) / max(len(A), 1), 1), odds_ratio=round(odds, 2),
                fisher_p=p, direction_concordance_pct=round(100 * conc, 1) if sh else np.nan,
                shared_regulons=", ".join(sorted(r.replace("(+)", "") for r in sh))), (A, Bs)


# ---------------- branch comparisons ----------------
PAIRS = [("2", "B2", "memory→effector", "PRE vs PRE"), ("3", "B3", "memory→activated", "PRE vs PRE"),
         ("8", "B8", "memory→exhausted (Branch 8)", "POST vs POST"),
         ("8", "B8pre", "memory→exhausted (Branch 8)", "SCC POST vs BCC PRE"),
         ("9", "B9", "memory→activated", "POST vs POST")]
rows, venns = [], []
for s, b, lab, cmp in PAIRS:
    ds, db = branch_dars("SCC", s), branch_dars("BCC", b)
    res, sets = compare(ds, db)
    rows.append(dict(SCC_branch=s, BCC_branch=b, transition=lab, comparison=cmp,
                     SCC_cells=ds.attrs["n"], BCC_cells=db.attrs["n"], **res))
    venns.append((f"SCC B{s} vs BCC {b.replace('B8pre','B8 (PRE)')}\n{lab}, {cmp}", sets, res))
    # sensitivity: drop su010 (patient ID present in both cohorts)
    res2, _ = compare(ds, branch_dars("BCC", b, drop_patient="su010"))
    rows.append(dict(SCC_branch=s, BCC_branch=b + " (no su010)", transition=lab, comparison=cmp,
                     SCC_cells=ds.attrs["n"], BCC_cells=None, **res2))
    ds.to_csv(B + f"branch_dars_SCC_B{s}_rescored.csv"); db.to_csv(B + f"branch_dars_BCC_{b}.csv")
out = pd.DataFrame(rows)
out.to_csv(B + "bcc_vs_scc_branch_dar_overlap.csv", index=False)
print(out.drop(columns="shared_regulons").to_string(index=False))
print(out[["SCC_branch", "BCC_branch", "shared_regulons"]].to_string(index=False))

# consistency of rescored SCC DARs with the stored-AUC DARs used in point 1
old = pd.read_csv(R + "results/branch_dars_CD8.csv", dtype={"branch": str})
for s in ["2", "3", "8", "9"]:
    o = set(old[(old.branch == s) & old.DAR].regulon); n = set(pd.read_csv(B + f"branch_dars_SCC_B{s}_rescored.csv").query("DAR").regulon)
    print(f"SCC B{s}: stored-AUC DARs {len(o)}, rescored DARs {len(n)}, shared {len(o & n)} (Jaccard {len(o & n) / max(len(o | n), 1):.2f})")


def draw(venns, fname, title):
    fig, axes = plt.subplots(1, len(venns), figsize=(4.4 * len(venns), 4.6))
    for ax, (t, (A, Bs), res) in zip(np.atleast_1d(axes), venns):
        v = venn2([A, Bs], set_labels=("SCC", "BCC"), ax=ax, set_colors=("#4c72b0", "#dd8452"))
        p = res["fisher_p"]
        ax.set_title(t + f"\none-sided Fisher P = {p:.1e}, OR = {res['odds_ratio']}\n"
                     f"{res['pct_SCC_shared']}% of SCC DARs shared; same direction {res['direction_concordance_pct']}%",
                     fontsize=9)
    fig.tight_layout(); fig.suptitle(title, fontsize=11, y=1.12)
    for ext in ("png", "pdf"): fig.savefig(R + f"figures/{fname}.{ext}", dpi=170, bbox_inches="tight")


draw(venns, "SI_bcc_branch_dar_venn", f"Branch DARs shared between SCC and BCC CD8⁺ T cells "
     f"(same {len(universe)} SCC regulons scored in both; universe = {len(universe)})")

# ---------------- optional: treatment-responsive DARs ----------------
scc_meta = pd.read_csv(R + "results/cd8_cells_umap_patient.csv").set_index("cell")
bcc_meta = pd.read_csv(B + "bcc_cd8_meta.csv").set_index("cell")
state = {"SCC": scc_meta.state.str.replace("CD8_Naive", "CD8_naive"), "BCC": bcc_meta.ident}
cond = {"SCC": scc_meta.condition, "BCC": bcc_meta.treatment}


def cond_dars(ds, st):
    cells = z[ds].index.intersection(state[ds].index)
    s, c = state[ds].loc[cells], cond[ds].loc[cells]
    pre, post = z[ds].loc[cells[(s == st) & (c == "pre")]], z[ds].loc[cells[(s == st) & (c == "post")]]
    p = np.array([ttest_ind(post[r], pre[r]).pvalue for r in universe])
    df = pd.DataFrame({"regulon": universe, "delta_z": (post.median() - pre.median()).values,
                       "padj": multipletests(np.nan_to_num(p, nan=1.0), method="fdr_bh")[1]})
    df["DAR"] = (df.padj < 0.05) & (df.delta_z.abs() > 0.5)
    df.attrs["n"] = (len(pre), len(post))
    return df.set_index("regulon")


rows, venns = [], []
for st in ["CD8_mem", "CD8_act", "CD8_ex", "CD8_eff"]:
    a, b = cond_dars("SCC", st), cond_dars("BCC", st)
    if min(a.attrs["n"] + b.attrs["n"]) < 30:
        continue
    res, sets = compare(a, b)
    rows.append(dict(state=st, SCC_pre_post=a.attrs["n"], BCC_pre_post=b.attrs["n"], **res))
    venns.append((f"{st}: POST vs PRE", sets, res))
oc = pd.DataFrame(rows)
oc.to_csv(B + "bcc_vs_scc_treatment_dar_overlap.csv", index=False)
print(oc.drop(columns="shared_regulons").to_string(index=False))
draw(venns, "SI_bcc_treatment_dar_venn", "Treatment-responsive DARs (POST vs PRE within each CD8⁺ state) shared between SCC and BCC")
