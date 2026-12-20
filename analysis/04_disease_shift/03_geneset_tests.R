#!/usr/bin/env Rscript
# Gene-set tests of the programs on the donor pseudobulk of the discovery atlas and on four tissue cohorts.
#
# edgeR expression filter and TMM normalisation, limma voom; for every contrast camera (competitive, with the
# estimated inter-gene correlation) and fry (self-contained, directional).
#   discovery pseudobulk  strata: all cardiomyocyte nuclei, main state only, stressed state only;
#                         contrasts HCM - NF, DCM - NF, HCM - DCM; unadjusted and adjusted for sex and age
#   tissue cohorts        patients against controls with molecular sex as covariate; donors shared with the
#                         discovery atlas are excluded
# Gene-level results of the tissue cohorts are pooled by a random-effects model.
#
# Requires: disease_shift/pseudobulk_*.tsv.gz, pseudobulk_donors.tsv (02_pseudobulk_export.py)
# Outputs (disease_shift/): geneset_tests.tsv, member_gene_level.tsv, gene_level_all.tsv.gz, sample_scores.tsv,
#                           member_logcpm.tsv.gz, tissue_meta_gene_level.tsv.gz
#
# Run from the repository root:  Rscript analysis/04_disease_shift/03_geneset_tests.R

source("R/setup.R")
source("R/genesets.R")
source("R/cohorts.R")
source("R/voom_sets.R")
suppressPackageStartupMessages({
  library(limma)
  library(edgeR)
  library(data.table)
})

programs <- load_program_table()
sets <- c(load_program_sets(programs), load_modules())
member_ids <- c(sets[[STRESS]], sets[[HOMEOSTATIC]])
groups <- param("groups")
group_levels <- c(groups$reference, unlist(groups$disease))

# Tests of one data set. `gene_tables`: also return the statistics of every gene and the per-sample values.
run_tests <- function(counts, design, contrasts, label, gene_tables) {
  v <- voom_normalise(counts, design)
  index <- set_indices(sets, v)
  is_member <- rownames(v) %in% member_ids
  out <- list(sets = list(), members = list(), genes = list())
  for (name in colnames(contrasts)) {
    test <- test_contrast(v, design, contrasts[, name], index)
    fit <- test$fit
    t <- fit$t[, 1]
    tested <- rownames(test$camera)
    out$sets[[name]] <- data.table(
      analysis = label, contrast = name, gene_set = tested,
      n_genes = test$camera$NGenes, camera_direction = test$camera$Direction, camera_p = test$camera$PValue,
      camera_correlation = test$camera$Correlation,
      fry_direction = test$fry[tested, "Direction"], fry_p = test$fry[tested, "PValue"],
      fry_p_mixed = test$fry[tested, "PValue.Mixed"],
      mean_t = vapply(index[tested], function(i) mean(t[i]), 0),
      n_genes_tested = nrow(v), n_samples = ncol(v)
    )
    out$members[[name]] <- data.table(
      analysis = label, contrast = name, ensembl_id = rownames(v)[is_member],
      logFC = fit$coefficients[is_member, 1], t = t[is_member], P.Value = fit$p.value[is_member, 1],
      adj.P.Val = p.adjust(fit$p.value[, 1], "BH")[is_member], AveExpr = fit$Amean[is_member]
    )
    # every gene, for ranked-list displays and the pooled tissue estimate
    if (gene_tables && name != "HCM_vs_DCM") {
      out$genes[[name]] <- data.table(
        analysis = label, contrast = name, ensembl_id = rownames(v),
        logFC = fit$coefficients[, 1], t = t, P.Value = fit$p.value[, 1], AveExpr = fit$Amean,
        se = sqrt(fit$s2.post) * fit$stdev.unscaled[, 1]
      )
    }
  }
  if (gene_tables) {
    # per-sample program scores (mean z of voom log-CPM) and expression of the members
    E <- v$E
    z <- row_z(E)
    out$scores <- rbindlist(lapply(names(focus_sets(sets)), function(key) {
      data.table(
        analysis = label, sample = colnames(E), gene_set = key, n_genes = length(index[[key]]),
        score = colMeans(z[index[[key]], , drop = FALSE])
      )
    }))
    out$expression <- data.table(
      analysis = label, ensembl_id = rep(rownames(E)[is_member], ncol(E)),
      sample = rep(colnames(E), each = sum(is_member)), logcpm = as.vector(E[is_member, ])
    )
  }
  out
}

runs <- list()

# ---- discovery pseudobulk ----------------------------------------------------------------------------------------
donors <- fread(result_path("disease_shift", "pseudobulk_donors.tsv"))
for (spec in param("within_state.strata")) {
  counts <- fread(result_path("disease_shift", paste0("pseudobulk_", spec$name, ".tsv.gz")))
  m <- as.matrix(counts[, -1])
  rownames(m) <- counts$ensembl_id
  d <- donors[stratum == spec$name][match(colnames(m), donor)]
  grp <- factor(d$group, levels = group_levels)
  male <- as.numeric(tolower(d$sex) == "male")
  age <- as.numeric(d$age)
  for (adjustment in c("unadjusted", "sex_age")) {
    design <- if (adjustment == "unadjusted") model.matrix(~ 0 + grp) else model.matrix(~ 0 + grp + male + age)
    colnames(design)[seq_along(group_levels)] <- group_levels
    contrasts <- makeContrasts(HCM_vs_NF = HCM - NF, DCM_vs_NF = DCM - NF, HCM_vs_DCM = HCM - DCM, levels = design)
    label <- paste0("discovery pseudobulk, ", spec$name, " nuclei, ", adjustment)
    gene_tables <- isTRUE(spec$gene_tables) && adjustment == "unadjusted"
    runs[[label]] <- run_tests(m, design, contrasts, label, gene_tables)
  }
}

# ---- tissue cohorts ----------------------------------------------------------------------------------------------
cohorts <- tissue_cohorts()
for (key in names(cohorts)) {
  cohort <- read_patient_control_cohort(key)
  hcm <- as.numeric(cohort$samples$group == "HCM")
  male <- as.numeric(cohort$samples$molecular_sex_call == "M")
  design <- cbind(Intercept = 1, HCM = hcm)
  if (length(unique(male)) > 1) design <- cbind(design, male = male)
  contrasts <- matrix(
    as.numeric(colnames(design) == "HCM"),
    ncol = 1, dimnames = list(colnames(design), "HCM_vs_control")
  )
  label <- paste0("tissue, ", cohorts[[key]], " (HCM ", sum(hcm), " vs ", sum(1 - hcm), ")")
  runs[[label]] <- run_tests(cohort$counts, design, contrasts, label, gene_tables = TRUE)
}

# ---- tables ------------------------------------------------------------------------------------------------------
collect <- function(part) rbindlist(lapply(runs, function(run) rbindlist(run[[part]])))
set_tests <- collect("sets")
fwrite(set_tests, result_path("disease_shift", "geneset_tests.tsv"), sep = "\t")

member_stats <- merge(collect("members"), unique(programs[, .(ensembl_id, symbol)]), by = "ensembl_id")
member_stats[, program := fifelse(ensembl_id %in% sets[[STRESS]], STRESS, HOMEOSTATIC)]
fwrite(member_stats, result_path("disease_shift", "member_gene_level.tsv"), sep = "\t")

gene_stats <- collect("genes")
fwrite(gene_stats, result_path("disease_shift", "gene_level_all.tsv.gz"), sep = "\t")
fwrite(rbindlist(lapply(runs, `[[`, "scores")), result_path("disease_shift", "sample_scores.tsv"), sep = "\t")
member_expression <- rbindlist(lapply(runs, `[[`, "expression"))
fwrite(member_expression, result_path("disease_shift", "member_logcpm.tsv.gz"), sep = "\t")

# pooled tissue estimate per gene over the cohorts in which the gene was tested
pooled <- gene_stats[grepl("^tissue", analysis), random_effects(logFC, se), by = ensembl_id]
pooled[, program := fifelse(
  ensembl_id %in% sets[[STRESS]], STRESS,
  fifelse(ensembl_id %in% sets[[HOMEOSTATIC]], HOMEOSTATIC, "")
)]
fwrite(pooled, result_path("disease_shift", "tissue_meta_gene_level.tsv.gz"), sep = "\t")

# ---- console summary ---------------------------------------------------------------------------------------------
options(width = 220)
shown <- c(names(focus_sets(sets)), "MP_3", "MP_8")
print(
  set_tests[
    gene_set %in% shown & grepl("unadjusted|tissue", analysis),
    .(analysis, contrast, gene_set, n_genes, camera_direction,
      camera_p = signif(camera_p, 2), fry_direction, fry_p = signif(fry_p, 2), mean_t = round(mean_t, 2)
    )
  ][order(analysis, contrast, match(gene_set, shown))],
  nrows = 400
)
cat("limma", as.character(packageVersion("limma")), "edgeR", as.character(packageVersion("edgeR")), "\n")
