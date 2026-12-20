#!/usr/bin/env Rscript
# Does the program score of a myocardial sample track the expression of the load markers NPPB and NPPA?
#
# Four tissue cohorts (sample filters of 03_geneset_tests.R), voom log-CPM. The program score is the mean z of the
# 34 new members of the mechano-stress program (NPPB and NPPA are not members). Scores and marker expression are
# standardised inside cohort and group before pooling, so that differences between cohorts or groups cannot create
# the relation. Spearman correlations are reported per cohort and pooled, for patients.
#
# Outputs (load_marker/): sample_table.tsv, correlations.tsv
#
# Run from the repository root:  Rscript analysis/04_disease_shift/06_load_marker.R

source("R/setup.R")
source("R/genesets.R")
source("R/cohorts.R")
source("R/voom_sets.R")
suppressPackageStartupMessages({
  library(limma)
  library(edgeR)
  library(data.table)
})

sets <- load_program_sets()
markers <- unlist(param("load_marker.genes")) # symbol -> Ensembl identifier
cohorts <- tissue_cohorts()

# Expression of a gene in every sample; missing if the gene did not pass the expression filter.
expression_of <- function(E, ensembl_id) if (ensembl_id %in% rownames(E)) E[ensembl_id, ] else NA_real_

per_cohort <- lapply(names(cohorts), function(key) {
  cohort <- read_patient_control_cohort(key)
  group <- ifelse(cohort$samples$group == "HCM", "HCM", "Control")
  E <- voom_normalise(cohort$counts, model.matrix(~group))$E
  z <- row_z(E)
  set_score <- function(genes) colMeans(z[intersect(genes, rownames(z)), , drop = FALSE])
  data.table(
    cohort = cohorts[[key]], sample = colnames(E), group = group, sex = cohort$samples$molecular_sex_call,
    new_member_score = set_score(sets[[STRESS_NEW]]), homeostatic_score = set_score(sets[[HOMEOSTATIC]]),
    NPPB = expression_of(E, markers[["NPPB"]]), NPPA = expression_of(E, markers[["NPPA"]])
  )
})
samples <- rbindlist(per_cohort)
standardise <- function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
samples[, `:=`(
  score_z = standardise(new_member_score), homeo_z = standardise(homeostatic_score),
  NPPB_z = standardise(NPPB), NPPA_z = standardise(NPPA)
), by = .(cohort, group)]
fwrite(samples, result_path("load_marker", "sample_table.tsv"), sep = "\t")

# Spearman correlation with the P value of the t approximation.
spearman <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  n <- sum(ok)
  rho <- cor(x[ok], y[ok], method = "spearman")
  t <- rho * sqrt((n - 2) / (1 - rho^2))
  list(rho = rho, p = 2 * pt(-abs(t), n - 2), n = n)
}

PAIRS <- list(
  list(pair = "NPPB vs new-member score", marker = "NPPB", score = "new_member_score", score_z = "score_z"),
  list(pair = "NPPB vs homeostatic score", marker = "NPPB", score = "homeostatic_score", score_z = "homeo_z"),
  list(pair = "NPPA vs new-member score", marker = "NPPA", score = "new_member_score", score_z = "score_z")
)
patients <- samples[group == "HCM"]
by_cohort <- rbindlist(lapply(PAIRS, function(spec) {
  r <- patients[, spearman(get(spec$marker), get(spec$score)), by = cohort]
  r[, `:=`(pair = spec$pair, level = "cohort")]
}))
pooled <- rbindlist(lapply(PAIRS, function(spec) {
  r <- spearman(patients[[paste0(spec$marker, "_z")]], patients[[spec$score_z]])
  data.table(
    cohort = "pooled, standardised inside cohort", rho = r$rho, p = r$p, n = r$n,
    pair = spec$pair, level = "pooled"
  )
}))
correlations <- rbind(by_cohort[, .(cohort, rho, p, n, pair, level)], pooled)
fwrite(correlations, result_path("load_marker", "correlations.tsv"), sep = "\t")
print(correlations)
