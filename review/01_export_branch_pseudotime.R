# Export cell-level Monocle 3 pseudotime and cell state for every branch object
# used in Fig. 2C / 4C (SCC) and SI Fig. 6 (BCC).
.libPaths(c("~/R/x86_64-pc-linux-gnu-library/4.4", .libPaths()))
suppressMessages(library(monocle3))
src <- "/home/roger/Github/Master_thesis/heatmaps"
out <- "/home/roger/Itx_anl/Itx_anl/revision2/results/branch_pseudotime.csv"
branches <- read.csv(text = "
file,dataset,lineage,condition,branch,label
naivememprecd8.rds,SCC,CD8,pre,1,naive->memory
memeffprecd8.rds,SCC,CD8,pre,2,memory->effector
memactprecd8.rds,SCC,CD8,pre,3,memory->activated
actex1precd8.rds,SCC,CD8,pre,4,activated->exhausted (1)
actex2precd8.rds,SCC,CD8,pre,5,activated->exhausted (2)
exex_actprecd8.rds,SCC,CD8,pre,6,exhausted->exhausted/activated
extoexprecd8.rds,SCC,CD8,pre,7,exhausted->exhausted
memexpostcd8.rds,SCC,CD8,post,8,memory->exhausted
memactpostcd8.rds,SCC,CD8,post,9,memory->activated
actexpostcd8.rds,SCC,CD8,post,10,activated->exhausted
naivetregprecd4.rds,SCC,CD4,pre,1,naive->Treg
naiveth17precd4.rds,SCC,CD4,pre,2,naive->Th17
naivetfhprecd4.rds,SCC,CD4,pre,3,naive->Tfh
naivetfhpostcd4.rds,SCC,CD4,post,4,naive->Tfh
naivetregpostcd4.rds,SCC,CD4,post,5,naive->Treg
bcc/memeffprecd8.rds,BCC,CD8,pre,B2,memory->effector
bcc/memactprecd8.rds,BCC,CD8,pre,B3,memory->activated
bcc/memexprecd8.rds,BCC,CD8,pre,B8pre,memory->exhausted
bcc/memexpostcd8.rds,BCC,CD8,post,B8,memory->exhausted
bcc/memactpostcd8.rds,BCC,CD8,post,B9,memory->activated
", strip.white = TRUE)
res <- list()
for (i in seq_len(nrow(branches))) {
  b <- branches[i, ]
  x <- readRDS(file.path(src, b$file))
  pt <- pseudotime(x)
  cd <- as.data.frame(colData(x))
  state <- if ("cluster" %in% names(cd)) cd$cluster else cd$celltype.cnd
  res[[i]] <- data.frame(cell = names(pt), pseudotime = as.numeric(pt), state = state,
                         b[rep(1, length(pt)), c("dataset","lineage","condition","branch","label")])
  cat(b$file, length(pt), "cells; states:", paste(names(table(state)), table(state), collapse=" "), "\n")
}
write.csv(do.call(rbind, res), out, row.names = FALSE)
