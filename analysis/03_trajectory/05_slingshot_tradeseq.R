#!/usr/bin/env Rscript
# Principal curve through the program-free cardiomyocyte manifold (slingshot) and the gene cascade along it
# (tradeSeq).
#
# The manifold was built without program genes, so program members can be tested along the path. The path runs
# from the cluster with the lowest to the cluster with the highest expression of the natriuretic peptide genes,
# which are neither program members nor features of the manifold.
#
# Two kinds of clusters are not used for lineage inference, and their nuclei get no pseudotime:
#   - clusters in which more than 15% of the nuclei are unassigned by the state annotation: they form separate arms
#     of the manifold, and the spanning tree would otherwise route the path through them;
#   - clusters whose mean library size is more than 1.5-fold below that of the median cluster: their nuclei project
#     onto both ends of the principal curve and blur the two poles.
#
# Requires: trajectory/cm_manifold_cells.tsv.gz (04_cluster_resolutions.py), ts_counts_*.bin, ts_genes.tsv,
#           ts_cells.tsv
# Outputs (trajectory/): lineage_cluster_qc.tsv, slingshot_pseudotime.tsv.gz, slingshot_curves.tsv,
#   slingshot_lineages.tsv, tradeseq_association.tsv, tradeseq_smoothers_log1p.tsv.gz, session_info.txt
#
# Run from the repository root:  Rscript analysis/03_trajectory/05_slingshot_tradeseq.R
# The models are fitted in parallel worker processes: start R with one linear-algebra thread per process
# (OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1), as workflow/run_pipeline.sh does.

source("R/setup.R")
source("R/sparse_io.R")
source("R/trajectory.R")
suppressPackageStartupMessages({
  library(slingshot)
  library(tradeSeq)
  library(SingleCellExperiment)
  library(Matrix)
  library(data.table)
  library(BiocParallel)
})

lineage_rules <- param("trajectory.lineage")
tradeseq_rules <- param("trajectory.tradeseq")
cells <- read_manifold()
stamp("nuclei", nrow(cells))
set.seed(SEED)

# ---- clusters used for the lineage -------------------------------------------------------------------------------
components <- as.matrix(cells[, paste0("hPC", seq_len(lineage_rules$n_components)), with = FALSE])
rownames(components) <- cells$cell
cluster <- as.character(cells[[lineage_rules$cluster_column]])
cluster_size <- table(cluster)
share_unassigned <- tapply(cells$state == param("states.unassigned"), cluster, mean)
library_size <- tapply(cells$log10_umi, cluster, mean)
unassigned_enriched <- share_unassigned > lineage_rules$max_unassigned_share
low_library <- library_size < median(library_size) - log10(lineage_rules$max_library_fold_below_median)
excluded <- names(share_unassigned)[unassigned_enriched | low_library]
used <- !cluster %in% excluded
cluster_qc <- data.table(
  cluster = names(share_unassigned), n = as.integer(cluster_size[names(share_unassigned)]),
  share_unassigned = as.numeric(share_unassigned), mean_log10_umi = as.numeric(library_size),
  unassigned_enriched = as.logical(unassigned_enriched), low_library_size = as.logical(low_library),
  used = !names(share_unassigned) %in% excluded
)
fwrite(cluster_qc, trajectory_path("lineage_cluster_qc.tsv"), sep = "\t")
print(cluster_qc)
stamp("excluded from lineage inference:", paste(excluded, collapse = ", "), "| nuclei kept", sum(used))

# ---- principal curve ---------------------------------------------------------------------------------------------
natriuretic <- tapply(cells$natriuretic[used], cluster[used], mean)
root <- names(natriuretic)[which.min(natriuretic)]
terminal <- names(natriuretic)[which.max(natriuretic)]
stamp("root cluster", root, "| end cluster", terminal)
fit <- slingshot(
  components[used, ],
  clusterLabels = cluster[used], start.clus = root, end.clus = terminal,
  approx_points = lineage_rules$approx_points, stretch = 0
)
curves <- as.SlingshotDataSet(fit)
lineages <- slingLineages(curves)
stamp("lineages:", paste(sapply(lineages, paste, collapse = ">"), collapse = " | "))
pseudotime <- matrix(NA_real_, nrow(cells), length(lineages))
weight <- matrix(0, nrow(cells), length(lineages))
pseudotime[used, ] <- slingPseudotime(curves)
weight[used, ] <- slingCurveWeights(curves)
# main lineage: from the cluster with the lowest to the cluster with the highest natriuretic peptide expression
main <- which(sapply(lineages, function(l) tail(l, 1) == terminal))[1]
end_natriuretic <- sapply(lineages, function(l) natriuretic[tail(l, 1)])

result <- data.table(
  cell = cells$cell, cluster_merged = cluster, used_for_lineage = used,
  pseudotime_raw = pseudotime[, main], weight_main = weight[, main]
)
for (k in seq_along(lineages)) {
  set(result, j = paste0("pt_lineage", k), value = pseudotime[, k])
  set(result, j = paste0("w_lineage", k), value = weight[, k])
}
# pseudotime: rank along the main lineage scaled to (0, 1], for nuclei that belong to it
on_path <- !is.na(result$pseudotime_raw) & result$weight_main > lineage_rules$min_curve_weight
result[, pseudotime := NA_real_]
result[on_path, pseudotime := frank(pseudotime_raw) / .N]
fwrite(result, trajectory_path("slingshot_pseudotime.tsv.gz"), sep = "\t")

# the curves in the display embeddings
EMBEDDINGS <- list(UMAP = c("mUMAP1", "mUMAP2"), DC = c("DC1", "DC2"), PHATE = c("PHATE1", "PHATE2"))
embedded <- rbindlist(lapply(names(EMBEDDINGS), function(name) {
  columns <- EMBEDDINGS[[name]]
  if (!all(columns %in% names(cells))) {
    return(NULL)
  }
  coordinates <- as.matrix(cells[used, columns, with = FALSE])
  rownames(coordinates) <- cells$cell[used]
  in_embedding <- embedCurves(fit, coordinates, approx_points = lineage_rules$approx_points)
  projected <- slingCurves(as.SlingshotDataSet(in_embedding))
  rbindlist(lapply(seq_along(projected), function(k) {
    path <- projected[[k]]$s[projected[[k]]$ord, ]
    data.table(
      embedding = name, lineage = k, main = k == main, order = seq_len(nrow(path)), x = path[, 1], y = path[, 2]
    )
  }))
}))
fwrite(embedded, trajectory_path("slingshot_curves.tsv"), sep = "\t")
fwrite(
  data.table(
    lineage = seq_along(lineages), path = sapply(lineages, paste, collapse = ">"),
    main = seq_along(lineages) == main, end_natriuretic = end_natriuretic
  ),
  trajectory_path("slingshot_lineages.tsv"),
  sep = "\t"
)

# ---- genes along pseudotime (tradeSeq on the balanced subsample) -------------------------------------------------
panel <- read_panel_counts()
row_of <- match(panel$nuclei$cell, cells$cell)
stopifnot(!anyNA(row_of))
on_path_panel <- which(on_path[row_of])
counts <- panel$counts[, on_path_panel]
row_of <- row_of[on_path_panel]
panel_pseudotime <- result$pseudotime[row_of]
stamp("tradeSeq nuclei", ncol(counts), "genes", nrow(counts))
gam <- fitGAM(
  counts = counts, pseudotime = matrix(panel_pseudotime, ncol = 1),
  cellWeights = matrix(1, nrow = length(panel_pseudotime), ncol = 1),
  nknots = tradeseq_rules$n_knots, offset = log(cells$total_umi[row_of]), parallel = TRUE,
  BPPARAM = MulticoreParam(workers = tradeseq_rules$workers, RNGseed = SEED), verbose = FALSE
)
stamp("fitGAM done; converged", sum(rowData(gam)$tradeSeq$converged, na.rm = TRUE))

association <- as.data.table(
  associationTest(gam, l2fc = log2(tradeseq_rules$min_fold_change)),
  keep.rownames = "ensembl_id"
)
start_end <- as.data.table(startVsEndTest(gam), keep.rownames = "ensembl_id")
association[, padj := p.adjust(pvalue, "BH")]
start_end[, padj_sve := p.adjust(pvalue, "BH")]
tests <- merge(
  merge(panel$genes, association[, .(ensembl_id, waldStat, df, pvalue, padj, meanLogFC)], by = "ensembl_id"),
  start_end[, .(ensembl_id, sve_wald = waldStat, sve_p = pvalue, padj_sve, logFC_end_vs_start = logFClineage1)],
  by = "ensembl_id"
)

# fitted curves on the log scale, standardised per gene
smoothers <- log1p(predictSmooth(gam, gene = rownames(gam), nPoints = tradeseq_rules$n_points, tidy = FALSE))
z <- t(scale(t(smoothers)))
z[!is.finite(z)] <- 0
tests[, peak_point := max.col(z[match(ensembl_id, rownames(z)), ], ties.method = "first")]

# cascade: the associated genes with the largest statistics, grouped into modules ordered by the position of
# their peak
associated <- tests[padj < tradeseq_rules$max_q & !is.na(waldStat)][order(-waldStat)]
cascade <- head(associated$ensembl_id, tradeseq_rules$n_cascade_genes)
tree <- hclust(as.dist(1 - cor(t(z[cascade, ]))), method = "ward.D2")
group <- cutree(tree, k = tradeseq_rules$n_modules)
peak <- tapply(max.col(z[cascade, ], ties.method = "first"), group, median)
module_of <- rank(peak, ties.method = "first")[as.character(group)]
names(module_of) <- cascade
tests[, module := module_of[ensembl_id]]
fwrite(tests, trajectory_path("tradeseq_association.tsv"), sep = "\t")
fwrite(
  data.table(ensembl_id = rownames(smoothers), smoothers),
  trajectory_path("tradeseq_smoothers_log1p.tsv.gz"),
  sep = "\t"
)
stamp("associated genes:", nrow(associated), "| cascade genes", length(cascade))
print(table(module = tests$module, class = tests$class, useNA = "no"))
writeLines(capture.output(sessionInfo()), trajectory_path("session_info.txt"))
