"""Export regulon -> target gene lists (pySCENIC regulons.csv) for decoupler. Run in the pyscenic env."""
import pandas as pd
from pyscenic.transform import df2regulons
from pyscenic.utils import load_motifs
D = "/home/roger/Github/Master_thesis/python/"
O = "/home/roger/Itx_anl/Itx_anl/revision2/results/decoupler/"
for lin, d in [("CD8", "totscd8"), ("CD4", "totscd4")]:
    regs = df2regulons(load_motifs(D + d + "/regulons.csv"))
    net = pd.DataFrame([(r.name, g, 1.0) for r in regs for g in r.gene2weight], columns=["source", "target", "weight"])
    net.to_csv(O + f"regulon_net_{lin}.csv", index=False)
    print(lin, len(regs), "regulons,", len(net), "edges")
