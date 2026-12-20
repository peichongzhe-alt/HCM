#!/usr/bin/env Rscript
# Is the mechano-stress program also raised when load is imposed without a sarcomere variant?
#
# Myocardium of donor hearts, of patients with aortic stenosis and of patients with hypertrophic cardiomyopathy from
# one cohort: limma voom with molecular sex as covariate, camera and fry for the programs (same procedure as
# 03_geneset_tests.R). Functional modules are tested without program genes.
#
# Outputs (pressure_overload/): geneset_tests.tsv, sample_scores.tsv, member_logcpm.tsv.gz, gene_level_all.tsv.gz
#
# Run from the repository root:  Rscript analysis/04_disease_shift/05_pressure_overload.R

source("R/setup.R")
source("R/genesets.R")
source("R/cohorts.R")
source("R/voom_sets.R")
suppressPackageStartupMessages({
  library(limma)
  library(edgeR)
  library(data.table)
})

CONTROL_LABELS <- c("Donor", "Control", "NF")
GROUP_LEVELS <- c("Donor", "AS", "HCM") # AS: aortic stenosis
CONTRASTS <- c(HCM_vs_donor = "HCM - Donor", AS_vs_donor = "AS - Donor", HCM_vs_AS = "HCM - AS")

programs <- load_program_table()
sets <- load_program_sets(programs)
program_genes <- unlist(sets[grep("^MP_", names(sets))])
sets <- c(sets, lapply(load_modules(), setdiff, program_genes))
member_ids <- c(sets[[STRESS]], sets[[HOMEOSTATIC]])

key <- param("tissue.pressure_overload_cohort")
counts <- read_cohort_counts(key)
samples <- read_cohort_samples(key)
samples <- samples[sample_id %in% names(counts) & molecular_sex_call %in% c("M", "F")]
samples[, g := fifelse(group %in% CONTROL_LABELS, "Donor", group)]
m <- cohort_count_matrix(counts, samples$sample_id)

levels_present <- intersect(GROUP_LEVELS, unique(samples$g))
g <- factor(samples$g, levels = levels_present)
male <- as.numeric(samples$molecular_sex_call == "M")
design <- model.matrix(~ 0 + g + male)
colnames(design) <- c(levels_present, "male")
used <- if ("Donor" %in% levels_present) CONTRASTS else CONTRASTS["HCM_vs_AS"]
contrasts <- makeContrasts(contrasts = used, levels = design)
colnames(contrasts) <- names(used)

v <- voom_normalise(m, design)
index <- set_indices(sets, v)
label <- paste0(key, " (", paste(names(table(g)), table(g), collapse = ", "), ")")

set_tests <- list()
gene_stats <- list()
for (name in colnames(contrasts)) {
  test <- test_contrast(v, design, contrasts[, name], index)
  t <- test$fit$t[, 1]
  tested <- rownames(test$camera)
  set_tests[[name]] <- data.table(
    cohort = label, dataset = key, contrast = name, gene_set = tested,
    n_genes = test$camera$NGenes, camera_direction = test$camera$Direction, camera_p = test$camera$PValue,
    fry_direction = test$fry[tested, "Direction"], fry_p = test$fry[tested, "PValue"],
    mean_t = vapply(index[tested], function(i) mean(t[i]), 0), n_samples = ncol(v)
  )
  gene_stats[[name]] <- data.table(
    dataset = key, contrast = name, ensembl_id = rownames(v),
    logFC = test$fit$coefficients[, 1], t = t, P.Value = test$fit$p.value[, 1]
  )
}
set_tests <- rbindlist(set_tests)

# per-sample program scores (mean z of voom log-CPM) and expression of the members
E <- v$E
z <- row_z(E)
scores <- rbindlist(lapply(names(focus_sets(sets)), function(set) {
  data.table(
    dataset = key, sample = colnames(E), group = as.character(g), sex = samples$molecular_sex_call,
    age = samples$age, genotype = samples$genotype, gene_set = set, n_genes = length(index[[set]]),
    score = colMeans(z[index[[set]], , drop = FALSE])
  )
}))
is_member <- rownames(E) %in% member_ids
expression <- data.table(
  dataset = key, ensembl_id = rep(rownames(E)[is_member], ncol(E)),
  sample = rep(colnames(E), each = sum(is_member)), group = rep(as.character(g), each = sum(is_member)),
  logcpm = as.vector(E[is_member, ])
)
member_names <- unique(programs[MP %in% c(STRESS, HOMEOSTATIC), .(ensembl_id, symbol, MP)])
expression <- merge(expression, member_names, by = "ensembl_id", allow.cartesian = TRUE)

fwrite(set_tests, result_path("pressure_overload", "geneset_tests.tsv"), sep = "\t")
fwrite(scores, result_path("pressure_overload", "sample_scores.tsv"), sep = "\t")
fwrite(expression, result_path("pressure_overload", "member_logcpm.tsv.gz"), sep = "\t")
fwrite(rbindlist(gene_stats), result_path("pressure_overload", "gene_level_all.tsv.gz"), sep = "\t")

shown <- c(names(focus_sets(sets)), "MP_8", "M1_sarcomere_contraction", "M7_oxidative_phosphorylation")
print(set_tests[
  gene_set %in% shown,
  .(contrast, gene_set, n_genes, camera_direction,
    camera_p = signif(camera_p, 3), fry_p = signif(fry_p, 3), mean_t = round(mean_t, 2)
  )
])
