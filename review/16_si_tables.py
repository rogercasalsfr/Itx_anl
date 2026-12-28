"""Assemble SI Tables 12-14 as Excel workbooks (one workbook per table, a README sheet first).
Run in the dcp env. Reads only result files written by scripts 02, 05, 11b, 13, 14c, 15, 17 and 18."""
import pandas as pd
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter

R = "/home/roger/Itx_anl/Itx_anl/revision2/"
OUT = R + "tables/"
# BCC branches are our own labels: branches selected by hand on the BCC PRE/POST Monocle graphs, named after the
# matching SCC branch. In the tables they are called by their transition.
BCC_NAME = {"B2": "memory → effector (PRE-IT)", "B3": "memory → activated (PRE-IT)",
            "B8": "memory → exhausted (POST-IT)", "B8pre": "memory → exhausted (PRE-IT)",
            "B9": "memory → activated (POST-IT)"}


def clean(df):
    df = df.copy()
    for c in df.columns:
        if df[c].dtype.kind == "f":
            small = c.lower().endswith(("p", "padj", "_p")) or "fisher_p" in c.lower() or c.lower().startswith(("p_", "padj"))
            df[c] = df[c].map(lambda v: float(f"{v:.3g}") if pd.notna(v) else v) if small else df[c].round(3)
    if "regulon" in df.columns:
        df["regulon"] = df["regulon"].astype(str).str.replace("(+)", "", regex=False)
    return df


def write(path, readme, sheets):
    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        pd.DataFrame({"": readme}).to_excel(xw, sheet_name="README", index=False, header=False)
        for name, df in sheets.items():
            clean(df).to_excel(xw, sheet_name=name, index=False, freeze_panes=(1, 0))
        for ws in xw.book.worksheets:
            if ws.title == "README":
                ws.column_dimensions["A"].width = 140
                ws["A1"].font = Font(bold=True, size=12)
                for row in ws.iter_rows():
                    row[0].alignment = Alignment(wrap_text=True, vertical="top")
                continue
            for cell in ws[1]:
                cell.font = Font(bold=True); cell.fill = PatternFill("solid", fgColor="E8EEF7")
            for i, col in enumerate(ws.columns, 1):
                w = max(len(str(c.value)) if c.value is not None else 0 for c in list(col)[:200])
                ws.column_dimensions[get_column_letter(i)].width = min(max(9, w + 2), 45)
            ws.auto_filter.ref = ws.dimensions
    print("wrote", path)


import os
os.makedirs(OUT, exist_ok=True)

# ---------------- SI Table 12: branch DARs + decoupler agreement ----------------
d8 = pd.read_csv(R + "results/branch_dars_CD8.csv"); d4 = pd.read_csv(R + "results/branch_dars_CD4.csv")
ren = {"n_origin": "n_cells_origin", "n_dest": "n_cells_destination", "p": "p_wilcoxon", "padj": "padj_BH",
       "rho_pseudotime": "spearman_rho_pseudotime", "delta_z": "delta_z_dest_minus_origin"}
summ = (pd.concat([d.groupby(["branch", "condition", "label"]).agg(n_cells=("n_origin", "first"), n_dest=("n_dest", "first"),
                                                                    regulons_tested=("regulon", "size"), DARs=("DAR", "sum"),
                                                                    DARs_up=("direction", lambda s: 0)).reset_index().assign(lineage=lin)
                   for lin, d in [("CD8", d8), ("CD4", d4)]]))
for lin, d in [("CD8", d8), ("CD4", d4)]:
    up = d[d.DAR & (d.direction == "up")].groupby("branch").size()
    m = summ.lineage == lin
    summ.loc[m, "DARs_up"] = summ.loc[m, "branch"].map(up).fillna(0).astype(int).values
summ["n_cells_origin_plus_destination"] = summ.n_cells + summ.n_dest  # cells used in the test
tot = pd.read_csv(R + "results/branch_cells_per_patient.csv").set_index(["lineage", "branch"]).n
summ["n_cells_branch"] = [tot[(l, b)] for l, b in zip(summ.lineage, summ.branch)]  # all cells of the branch (as in SI Figs. 8-9)
summ = summ[["lineage", "branch", "condition", "label", "n_cells_branch", "n_cells_origin_plus_destination",
             "regulons_tested", "DARs", "DARs_up"]]
summ["DARs_down"] = summ.DARs - summ.DARs_up
dec = pd.read_csv(R + "results/decoupler/decoupler_agreement_summary.csv")
dec["comparison"] = dec.comparison.map({"A_ULM_wilcoxon": "A: ULM score + Wilcoxon (same test, other score)",
                                        "B_AUCell_dcor": "B: AUCell + distance correlation (same score, other test)",
                                        "C_ULM_dcor": "C: ULM + distance correlation (both different)"}).fillna(dec.comparison)
dec = dec.rename(columns={"n_ref": "n_AUCell_DARs", "n_alt": "n_alternative_hits", "pct_ref_recovered": "pct_AUCell_DARs_recovered",
                          "direction_concordance_pct": "pct_same_direction", "spearman_effect": "spearman_effect_sizes"})
per = pd.read_csv(R + "results/decoupler/decoupler_per_regulon.csv")
nl = pd.read_csv(R + "results/other_branch_network_targets.csv"); nc = pd.read_csv(R + "results/other_branch_network_coherence.csv")   # script 19
write(OUT + "SI_Table_12_branch_DARs.xlsx", [
    "SI Table 12. Differentially activated regulons (DARs) along each Monocle3 branch, and agreement with decoupler",
    "Cells: SCC CD8+ and CD4+ T cells of each branch (branches as in SI Figs. 8-9). Regulon activity: pySCENIC AUCell, z-scored per regulon.",
    "Test: destination vs origin cell state of the branch, two-sided Wilcoxon rank-sum; BH correction within branch. "
    "DAR = padj_BH < 0.05 and |delta_z| > 0.5. delta_z > 0: activity higher in the destination state (direction 'up').",
    "spearman_rho_pseudotime: correlation of activity with Monocle3 pseudotime within the branch (descriptive).",
    "Sheets: summary = DARs per branch; DARs_CD8 / DARs_CD4 = every regulon tested (filter DAR = TRUE for the DAR list);",
    "decoupler_agreement = independent check with decoupler 2.1.4: regulon scores by univariate linear model (ULM, tmin = 5) on the same cells and regulons; "
    "alternative test = distance correlation with pseudotime (top-N by distance correlation among padj < 0.05, N = number of AUCell DARs). "
    "fisher_p: one-sided Fisher exact test of the overlap, universe = all regulons tested in the branch;",
    "decoupler_per_regulon = per-regulon values behind the agreement table.",
    "networks_summary / networks_links = regulatory networks of six major branches (SI Fig. 16): branch DARs and their pySCENIC targets that are differentially expressed between "
    "origin and destination cells (Wilcoxon, BH < 0.05, |log2FC| > 0.25); pct_same_direction = % of those targets that change in the direction of the regulon. Branch 8 is in SI Table 14.",
], {"summary": summ, "DARs_CD8": d8.rename(columns=ren), "DARs_CD4": d4.rename(columns=ren),
    "decoupler_agreement": dec, "decoupler_per_regulon": per, "networks_summary": nc, "networks_links": nl})

# ---------------- SI Table 13: cells per patient per branch ----------------
cp = pd.read_csv(R + "results/branch_cells_per_patient.csv")
write(OUT + "SI_Table_13_cells_per_patient.xlsx", [
    "SI Table 13. Number and percentage of cells contributed by each patient to each Monocle3 branch (SCC)",
    "Branches as in SI Figs. 8-9 and SI Fig. 13A. n = total cells in the branch; *_pct = percentage of the branch's cells from that patient.",
    "Patients su010, su011, su013, su014 (Yost et al. 2019, SCC cohort).",
    "CD4_state_composition: cells and % of each CD4+ state per patient and condition (GEO labels; SI Fig. 13C).",
    "CD8_treatment_effects: the same for the CD8+ regulons named in the text. States are the Seurat labels used for the trajectories; SI Table 6 uses the GEO labels, so pooled values differ slightly.",
    "CD4_treatment_effects: change in mean z-scored activity, POST-IT minus PRE-IT, for the CD4+ regulons named in the text; "
    "'all' = pooled cells, then within each patient (empty = fewer than 30 cells in one condition).",
], {"cells_per_patient": cp, "CD4_state_composition": pd.read_csv(R + "results/cd4_composition_per_patient.csv"),
    "CD8_treatment_effects": pd.read_csv(R + "results/condition_dar_per_patient.csv"),
    "CD4_treatment_effects": pd.read_csv(R + "results/cd4_treatment_per_patient.csv")})

# ---------------- Corrected values for the manuscript's SI Tables 6 (CD8) and 11 (CD4) ----------------
td = pd.read_csv(R + "results/treatment_dars_corrected.csv")
write(OUT + "SI_Tables_6_and_11_corrected.xlsx", [
    "Corrected POST-IT vs PRE-IT regulon statistics for SI Table 6 (CD8+) and SI Table 11 (CD4+)",
    "delta_z_POST_minus_PRE > 0: higher after therapy. Welch t-test, BH over all regulons of the state; DAR = padj_BH < 0.05 and |delta_z| > 0.5.",
    "Every P value is matched to its own regulon (see review/17_treatment_check.py).",
], {st: td[td.state == st].drop(columns=["lineage"]) for st in td.state.unique()})

# ---------------- SI Table 14: SCC-BCC comparisons + Branch 8 coherence ----------------
lo = pd.read_csv(R + "results/bcc/bcc_leave_one_patient_out_allcells.csv")
lo.insert(2, "BCC_branch", lo.BCC.map(BCC_NAME)); lo = lo.drop(columns="BCC")
lo = lo.rename(columns={"SCC": "SCC_branch", "label": "transition", "dropped": "BCC_patient_left_out",
                        "n_SCC": "n_SCC_DARs", "n_BCC": "n_BCC_DARs", "shared": "shared_DARs",
                        "concordance_pct": "pct_shared_same_direction"})
main = lo[lo.BCC_patient_left_out == "none"].drop(columns="BCC_patient_left_out")
loo = lo[lo.BCC_patient_left_out != "none"]
bp = pd.read_csv(R + "results/bcc/bcc_branch_patients_allcells.csv")
bp["branch"] = [BCC_NAME.get(b, b) if ds == "BCC" else f"SCC Branch {b}" for ds, b in zip(bp.dataset, bp.branch)]
bp = bp.rename(columns={"n": "n_cells", "n_origin": "n_cells_origin_state", "n_dest": "n_cells_destination_state",
                        "pct": "pct_of_branch"})
bd = []
for k, nm in BCC_NAME.items():
    t = pd.read_csv(R + f"results/bcc/branch_dars_BCC_{k}_allcells.csv", index_col=0)
    bd.append(t.rename_axis("regulon").reset_index().assign(BCC_branch=nm))
bd = pd.concat(bd)[["BCC_branch", "regulon", "delta_z", "padj", "DAR"]].rename(
    columns={"delta_z": "delta_z_dest_minus_origin", "padj": "padj_BH"})
orig = pd.read_csv(R + "results/bcc/bcc_overlap_original_branch8_list.csv"); orig.insert(1, "BCC_branch", orig.BCC.map(BCC_NAME)); orig = orig.drop(columns="BCC")
no10 = pd.read_csv(R + "results/bcc/bcc_overlap_without_su010.csv"); no10.insert(1, "BCC_branch", no10.BCC.map(BCC_NAME)); no10 = no10.drop(columns="BCC")
tr = pd.read_csv(R + "results/bcc/bcc_vs_scc_treatment_dar_overlap_geo.csv").rename(columns={
    "SCC_pre_post": "SCC_cells_PRE_POST", "BCC_pre_post": "BCC_cells_PRE_POST", "n_SCC": "n_SCC_DARs_POST_vs_PRE",
    "n_BCC": "n_BCC_DARs_POST_vs_PRE", "shared": "shared_DARs", "concordance_pct": "pct_shared_same_direction",
    "EOMES_SCC": "EOMES_delta_z_SCC", "EOMES_BCC": "EOMES_delta_z_BCC"})
coh = pd.read_csv(R + "results/branch8_regulon_coherence.csv").rename(columns={
    "n_targets": "n_regulon_targets", "n_DE_targets": "n_targets_DE", "pct_coherent": "pct_DE_targets_moving_with_regulon",
    "shared_DAR_with_BCC": "also_DAR_in_BCC"})
tg = pd.read_csv(R + "results/branch8_network_targets.csv")
write(OUT + "SI_Table_14_SCC_BCC_comparisons.xlsx", [
    "SI Table 14. Comparison of SCC branch DARs with the BCC cohort, and target coherence of the Branch 8 (memory → exhausted) regulons",
    "BCC branches: selected on the BCC PRE-IT and POST-IT Monocle3 graphs (SI Fig. 6) as the branch with the same origin and destination "
    "state as the SCC branch; all cells of the branch are used. Regulon activity in BCC: AUCell with the SCC CD8+ regulons (328), so the "
    "regulon sets are identical. DARs defined as in SI Table 12.",
    "branch_overlap: overlap between SCC and BCC branch DARs; one-sided Fisher exact test, universe = 328 regulons. "
    "The memory → effector comparison is a negative control (programme not expected to match).",
    "leave_one_patient_out: the same test repeated leaving out in turn each BCC patient with at least 5% of the branch cells.",
    "without_su010: the same test without the BCC cells of su010, the patient present in both cohorts.",
    "original_B8_list: the same test using the 20 Branch 8 DARs of SI Fig. 8 (original activity matrix) instead of the 21 DARs after common scoring.",
    "BCC_patients_per_branch: cells per patient in each branch (SCC rows for reference).",
    "BCC_branch_DARs: every regulon tested in each BCC branch.",
    "treatment_overlap: POST-IT vs PRE-IT DARs within each CD8+ state (GEO state labels in both cohorts), SCC vs BCC overlap; EOMES delta_z shown.",
    "branch8_coherence: for each Branch 8 regulon, % of its differentially expressed targets (exhausted vs memory, Wilcoxon) that change in the "
    "same direction as the regulon activity, in SCC and BCC.",
    "branch8_targets: per target gene, log2 fold change exhausted vs memory in SCC Branch 8 and in the BCC POST-IT memory → exhausted branch.",
], {"branch_overlap": main, "leave_one_patient_out": loo, "without_su010": no10, "original_B8_list": orig, "BCC_patients_per_branch": bp, "BCC_branch_DARs": bd,
    "treatment_overlap": tr, "branch8_coherence": coh, "branch8_targets": tg})
