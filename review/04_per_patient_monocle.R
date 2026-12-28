# Review, point 2: Monocle 3 principal graph per patient on the same UMAP as Fig. 2A/B
# (same learn_graph settings as trajectory_inference/TI_anl_CD8.Rmd).
.libPaths(c("~/R/x86_64-pc-linux-gnu-library/4.4", .libPaths()))
suppressMessages({library(Seurat); library(SeuratDisk); library(SeuratWrappers); library(monocle3); library(igraph)})
out <- "/home/roger/Itx_anl/Itx_anl/revision2/results/"
files <- c(pre = "/home/roger/Baixades/CD8pre.rds", post = "/home/roger/Baixades/CD8post.rds")
MIN_CELLS <- 300
edges_all <- list(); cells_all <- list()
fit_graph <- function(obj) {
  set.seed(123)
  cds <- as.cell_data_set(obj)
  cds <- cluster_cells(cds, reduction_method = "UMAP")
  cds <- learn_graph(cds, use_partition = FALSE,
                     learn_graph_control = list(euclidean_distance_ratio = 2, minimal_branch_len = 5, prune_graph = TRUE))
  g <- principal_graph(cds)$UMAP
  xy <- t(cds@principal_graph_aux$UMAP$dp_mst)
  el <- as_edgelist(g, names = TRUE)
  data.frame(x1 = xy[el[, 1], 1], y1 = xy[el[, 1], 2], x2 = xy[el[, 2], 1], y2 = xy[el[, 2], 2])
}
for (cnd in names(files)) {
  obj <- readRDS(files[[cnd]])
  obj$patient <- sub("^scc\\.(su[0-9]+)\\..*", "\\1", colnames(obj))
  um <- Embeddings(obj, "umap")
  cells_all[[cnd]] <- data.frame(cell = colnames(obj), condition = cnd, patient = obj$patient,
                                 state = as.character(Idents(obj)), UMAP1 = um[, 1], UMAP2 = um[, 2])
  e <- fit_graph(obj); e$condition <- cnd; e$fit <- "all"; edges_all[[paste(cnd, "all")]] <- e
  for (p in sort(unique(obj$patient))) {
    n <- sum(obj$patient == p)
    cat(cnd, p, n, "cells\n")
    if (n < MIN_CELLS) next
    e <- fit_graph(subset(obj, cells = colnames(obj)[obj$patient == p]))
    e$condition <- cnd; e$fit <- p; edges_all[[paste(cnd, p)]] <- e
  }
}
write.csv(do.call(rbind, edges_all), paste0(out, "per_patient_graph_edges.csv"), row.names = FALSE)
write.csv(do.call(rbind, cells_all), paste0(out, "cd8_cells_umap_patient.csv"), row.names = FALSE)
