#!/usr/bin/env Rscript
# Do genes follow different curves along the same pseudotime in non-failing, hypertrophic and dilated hearts?
#
# tradeSeq with donor group as condition on the main lineage: one smoother per group for the program members, a set
# of regulators and receptors, and the strongest cascade genes; the condition test compares the smoothers.
#
# Requires: trajectory/slingshot_pseudotime.tsv.gz, tradeseq_association.tsv (05_slingshot_tradeseq.R)
# Outputs (trajectory/): tradeseq_condition_test.tsv, tradeseq_condition_smoothers.tsv.gz,
#                        tradeseq_conditions_fit.rds
#
# Run from the repository root:  Rscript analysis/03_trajectory/06_tradeseq_conditions.R
# The models are fitted in parallel worker processes: start R with one linear-algebra thread per process
# (OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1), as workflow/run_pipeline.sh does.

source("R/setup.R")
source("R/sparse_io.R")
source("R/trajectory.R")
suppressPackageStartupMessages({
  library(tradeSeq)
  library(SingleCellExperiment)
  library(Matrix)
  library(data.table)
  library(BiocParallel)
})

rules <- param("trajectory.conditions")
groups <- param("groups")
set.seed(SEED)
cells <- read_manifold()
pseudotime <- read_pseudotime()
stopifnot(identical(cells$cell, pseudotime$cell))
panel <- read_panel_counts()
association <- fread(trajectory_path("tradeseq_association.tsv"))

row_of <- match(panel$nuclei$cell, cells$cell)
on_path <- which(!is.na(pseudotime$pseudotime[row_of]))
row_of <- row_of[on_path]
group <- factor(cells$group[row_of], levels = c(groups$reference, unlist(groups$disease)))

# genes: members of the two programs, the strongest cascade genes, and the listed regulators and receptors
associated <- association[padj < param("trajectory.tradeseq.max_q") & !is.na(waldStat)][order(-waldStat)]
selected <- unique(c(
  association[class %in% c("mechano-stress", "homeostatic")]$ensembl_id,
  head(associated$ensembl_id, rules$n_cascade_genes),
  association[symbol %in% unlist(rules$genes)]$ensembl_id
))
counts <- as.matrix(panel$counts[selected, on_path])
stamp("conditions fit: nuclei", ncol(counts), "genes", nrow(counts))

gam <- fitGAM(
  counts = counts, pseudotime = matrix(pseudotime$pseudotime[row_of], ncol = 1),
  cellWeights = matrix(1, nrow = length(row_of), ncol = 1), conditions = group,
  nknots = rules$n_knots, offset = log(cells$total_umi[row_of]), parallel = TRUE,
  BPPARAM = MulticoreParam(workers = rules$workers, RNGseed = SEED), verbose = FALSE
)
test <- as.data.table(
  conditionTest(gam, l2fc = log2(param("trajectory.tradeseq.min_fold_change")), pairwise = TRUE),
  keep.rownames = "ensembl_id"
)
test[, padj := p.adjust(pvalue, "BH")]
gene_names <- panel$genes[, .(ensembl_id, symbol, class)]
test <- merge(gene_names, test, by = "ensembl_id")
fwrite(test, trajectory_path("tradeseq_condition_test.tsv"), sep = "\t")

smoothers <- as.data.table(predictSmooth(gam, gene = selected, nPoints = rules$n_points, tidy = TRUE))
smoothers <- merge(smoothers, panel$genes[, .(gene = ensembl_id, symbol, class)], by = "gene")
fwrite(smoothers, trajectory_path("tradeseq_condition_smoothers.tsv.gz"), sep = "\t")
saveRDS(
  list(sce_conditions = gam, genes = panel$genes, cells = cells$cell[row_of], counts = counts),
  trajectory_path("tradeseq_conditions_fit.rds")
)
stamp("done; condition test q < 0.05:", sum(test$padj < 0.05, na.rm = TRUE), "of", nrow(test))
print(test[
  class %in% c("mechano-stress", "homeostatic"),
  .(n = .N, differ_q05 = sum(padj < 0.05, na.rm = TRUE)),
  by = class
])
