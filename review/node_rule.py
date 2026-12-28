"""One selection rule for the nodes of the network figures (SI Figs. 12A and 16). No hand-picked names.
1. Target genes: genes named in the main text of the manuscript (PAPER, below) that are differentially
   expressed along the branch (Wilcoxon, BH < 0.05, |log2FC| > 0.25) and are a pySCENIC target of at least one branch DAR.
   At most the 8 with the largest |Wilcoxon score| in each direction.
2. Regulators: among the branch DARs that target at least one of these genes, the 5 with the largest |delta z| in each direction
   (SI Fig. 16). For Branch 8 (SI Fig. 12A) all its DARs that target at least one of these genes are shown.
3. Links: every pySCENIC link between the nodes shown, also when gene and regulator change in opposite directions.
Why genes are restricted to the manuscript: ranking all genes by significance returns mostly housekeeping genes (ribosomal, heat shock)."""
PAPER = set("""BACH2 BCL6 CCL3 CCL3L3 CD27 CD28 CD69 CTLA4 CXCL13 CXCL16 CXCR3 CXCR4 EGR1 ENTPD1 EOMES ETS1 FOS FOSL2 FOXO1
FOXP3 GZMK HAVCR2 IKZF2 IL10RA IL21 IL7R IL9R IRF4 IRF7 IRF9 JUN KLF2 KLRG1 NFATC1 NFATC2 PDCD1 PRDM1 RORC
SMAD3 SOX4 STAT5A TCF7 TSC22D3 YY1""".split())


def _top(s, n):
    return s.abs().sort_values(ascending=False, kind="mergesort").index.tolist()[:n]


def select(links, n_reg=5, n_gene=8):
    """links: regulon, target, regulon_delta_z, target_score -> regulators up, down, genes up, down (strongest first).
    Genes left without a shown regulator are dropped."""
    x = links[links.target.isin(PAPER)]
    sc = x.drop_duplicates("target").set_index("target").target_score
    g = _top(sc[sc > 0], n_gene) + _top(sc[sc < 0], n_gene)
    y = x[x.target.isin(g)]; dz = y.drop_duplicates("regulon").set_index("regulon").regulon_delta_z
    ru, rd = _top(dz[dz > 0], n_reg), _top(dz[dz < 0], n_reg)
    left = set(y[y.regulon.isin(ru + rd)].target)
    return ru, rd, [i for i in g if sc[i] > 0 and i in left], [i for i in g if sc[i] < 0 and i in left]


def order_genes(genes, regs, links):
    """Genes ordered by the mean position of their shown regulators (fewer crossing lines); drawing order only."""
    pos = {r: i for i, r in enumerate(regs)}
    e = links[links.regulon.isin(regs) & links.target.isin(genes)]
    m = e.assign(p=e.regulon.map(pos)).groupby("target").p.mean()
    return sorted(genes, key=lambda g: (m[g], g))
