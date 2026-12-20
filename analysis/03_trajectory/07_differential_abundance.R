#!/usr/bin/env Rscript
# Differential abundance of cardiomyocyte neighbourhoods between donor groups on the program-free manifold (miloR):
# neighbourhoods on the graph of the integrated components, nuclei counted per donor, donors as replicates,
# graph-overlap weighting of the spatial false discovery rate. The nuclei are those used for the lineage.
#
# Requires: trajectory/cm_manifold_cells.tsv.gz, slingshot_pseudotime.tsv.gz (05_slingshot_tradeseq.R)
# Outputs (trajectory/): milo_da.tsv, milo_object.rds, milo_nhood_graph_edges.tsv
#
# Run from the repository root:  Rscript analysis/03_trajectory/07_differential_abundance.R

source("R/setup.R")
source("R/sparse_io.R")
source("R/trajectory.R")
suppressPackageStartupMessages({
  library(miloR)
  library(SingleCellExperiment)
  library(Matrix)
  library(data.table)
})

rules <- param("trajectory.abundance")
groups <- param("groups")
set.seed(SEED)
cells <- merge(
  read_manifold(), read_pseudotime()[, .(cell, pseudotime, weight_main, used_for_lineage)],
  by = "cell", sort = FALSE
)
cat("nuclei of the clusters used for the lineage:", sum(cells$used_for_lineage), "of", nrow(cells), "\n")
cells <- cells[used_for_lineage == TRUE]

components <- as.matrix(cells[, paste0("hPC", seq_len(rules$n_components)), with = FALSE])
rownames(components) <- cells$cell
umap <- as.matrix(cells[, .(mUMAP1, mUMAP2)])
rownames(umap) <- cells$cell
# miloR needs an expression assay; only the embedding is used here
placeholder <- sparseMatrix(
  i = integer(0), j = integer(0), x = numeric(0),
  dims = c(1, nrow(cells)), dimnames = list("placeholder", cells$cell)
)
nucleus_table <- cells[, .(donor, group, state, leiden = as.character(leiden), stress, homeostatic, pseudotime)]
sce <- SingleCellExperiment(
  assays = list(counts = placeholder),
  colData = DataFrame(nucleus_table, row.names = cells$cell),
  reducedDims = list(PCA = components, UMAP = umap)
)

milo <- Milo(sce)
milo <- buildGraph(milo, k = rules$k, d = rules$n_components, reduced.dim = "PCA")
stamp("graph built")
milo <- makeNhoods(
  milo,
  prop = rules$sampled_fraction, k = rules$k, d = rules$n_components, refined = TRUE,
  reduced_dims = "PCA", refinement_scheme = "graph"
)
stamp("neighbourhoods", ncol(nhoods(milo)))
milo <- countCells(milo, meta.data = as.data.frame(colData(milo)), sample = "donor")
design <- unique(as.data.frame(cells[, .(donor, group)]))
rownames(design) <- design$donor
design$group <- factor(design$group, levels = c(groups$reference, unlist(groups$disease)))
design <- design[colnames(nhoodCounts(milo)), ]
milo <- buildNhoodGraph(milo)

# mean of a per-nucleus value over the nuclei of every neighbourhood
membership <- nhoods(milo)
size <- colSums(membership)
neighbourhood_mean <- function(v) {
  known <- as.numeric(!is.na(v))
  as.numeric(crossprod(membership, ifelse(is.na(v), 0, v)) / crossprod(membership, known))
}
index_cell <- colnames(milo)[unlist(nhoodIndex(milo))]
info <- data.table(
  Nhood = seq_len(ncol(membership)), index_cell = index_cell, n_cells = as.numeric(size),
  mean_pseudotime = neighbourhood_mean(cells$pseudotime), mean_stress = neighbourhood_mean(cells$stress),
  mean_homeostatic = neighbourhood_mean(cells$homeostatic),
  frac_stressed_state = neighbourhood_mean(as.numeric(cells$state == param("states.stressed")))
)
has_phate <- "PHATE1" %in% names(cells)
info <- cbind(info, cells[match(info$index_cell, cell), .(
  mUMAP1, mUMAP2,
  PHATE1 = if (has_phate) PHATE1 else NA_real_, PHATE2 = if (has_phate) PHATE2 else NA_real_
)])

tests <- rbindlist(lapply(unlist(groups$disease), function(g) {
  da <- testNhoods(
    milo,
    design = ~ 0 + group, design.df = design,
    model.contrasts = paste0("group", g, " - group", groups$reference),
    fdr.weighting = "graph-overlap", reduced.dim = "PCA"
  )
  da <- as.data.table(annotateNhoods(milo, da, coldata_col = "state"))
  da[, contrast := paste(g, "versus non-failing")]
  da
}))
tests <- merge(tests, info, by = "Nhood")
fwrite(tests, trajectory_path("milo_da.tsv"), sep = "\t")
saveRDS(milo, trajectory_path("milo_object.rds"))
print(tests[, .(
  n = .N, sig_up = sum(SpatialFDR < 0.1 & logFC > 0), sig_down = sum(SpatialFDR < 0.1 & logFC < 0),
  rho_logFC_pseudotime = cor(logFC, mean_pseudotime, method = "spearman", use = "complete.obs"),
  rho_logFC_stress = cor(logFC, mean_stress, method = "spearman")
), by = contrast])
edges <- igraph::as_data_frame(nhoodGraph(milo), what = "edges")
fwrite(as.data.table(edges), trajectory_path("milo_nhood_graph_edges.tsv"), sep = "\t")
stamp("done; miloR", as.character(packageVersion("miloR")))
