#!/usr/bin/env Rscript
# Gene-set tests on the pooled tissue estimate (genes tested in all cohorts): the rank-based test of limma and the
# running-score statistic of fgsea, written to a table so that figures only read them.
#
# Requires: disease_shift/tissue_meta_gene_level.tsv.gz (03_geneset_tests.R)
# Output:   disease_shift/tissue_pooled_set_tests.tsv
#
# Run from the repository root:  Rscript analysis/04_disease_shift/04_tissue_pooled_sets.R

source("R/setup.R")
source("R/genesets.R")
suppressPackageStartupMessages({
  library(limma)
  library(fgsea)
  library(data.table)
})

sets <- focus_sets(load_program_sets())
pooled <- fread(result_path("disease_shift", "tissue_meta_gene_level.tsv.gz"))
pooled <- pooled[n_cohorts == max(n_cohorts) & is.finite(z)]
ranking <- setNames(pooled$z, pooled$ensembl_id)

set.seed(SEED)
enrichment <- as.data.table(
  fgsea(sets, ranking, minSize = param("tissue.min_set_size"), maxSize = 500, eps = 0, nproc = 1)
)
tests <- rbindlist(lapply(names(sets), function(key) {
  rows <- which(pooled$ensembl_id %in% sets[[key]])
  running <- enrichment[pathway == key]
  data.table(
    gene_set = key, n_genes = length(rows), n_ranked = nrow(pooled), mean_z = mean(pooled$z[rows]),
    p_up = geneSetTest(rows, pooled$z, alternative = "up"),
    p_down = geneSetTest(rows, pooled$z, alternative = "down"),
    fgsea_ES = running$ES, fgsea_NES = running$NES, fgsea_p = running$pval
  )
}))
fwrite(tests, result_path("disease_shift", "tissue_pooled_set_tests.tsv"), sep = "\t")
print(tests)
