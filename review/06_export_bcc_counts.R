# Export BCC CD8 counts + metadata (Seurat object used for SI Fig. 6) for AUCell scoring.
.libPaths(c("~/R/x86_64-pc-linux-gnu-library/4.4", .libPaths()))
suppressMessages({library(Seurat); library(Matrix)})
o <- readRDS("/home/roger/Github/Master_thesis/totscd8bcc.rds")
print(o); print(table(Idents(o)))
out <- "/home/roger/Itx_anl/Itx_anl/revision2/results/bcc/"
cnt <- LayerData(o, assay = "RNA", layer = "counts")
writeMM(cnt, paste0(out, "bcc_cd8_counts.mtx"))
writeLines(rownames(cnt), paste0(out, "bcc_cd8_genes.txt"))
md <- o@meta.data; md$cell <- colnames(o); md$ident <- as.character(Idents(o))
write.csv(md, paste0(out, "bcc_cd8_meta.csv"), row.names = FALSE)
