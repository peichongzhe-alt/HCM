#!/usr/bin/env Rscript
# Gene-level effects of the perturbation series (limma with a mean-variance trend).
#
#   knock-in, two ages   cMyBP-C R502W knock-in against wild-type mice at 18 and at 3 weeks; the deposited table is
#                        already normalised and is analysed as log2(x + 1)
#   knock-in, 24 weeks   knock-in against wild type, mavacamten-treated against untreated knock-in, and treated
#                        knock-in against wild type; deposited as expected counts
#   organoids            human cardiac organoids, 8 h of mavacamten or nifedipine against vehicle (one experiment
#                        deposited as two series); expected counts
#
# Series deposited as counts are converted to log2(CPM + 1) with library sizes scaled by TMM factors computed once
# over all samples of the series. This matters in heart tissue: the most abundant, largely mitochondrial
# transcripts take a third or more of the counts of a heart and differ between hearts, which shifts every other
# gene if library sizes are not scaled. A gene is tested if its mean level is at least 1 in either group.
# Mouse genes are mapped to their best human orthologue with babelgene.
#
# Outputs (perturbation/): effects.tsv.gz, samples.tsv, orthologues.tsv, expression_<series>.tsv.gz,
#                          samples_knockin_mavacamten.tsv, samples_organoid.tsv
#
# Run from the repository root:  Rscript analysis/05_perturbation/01_contrast_effects.R

source("R/setup.R")
suppressPackageStartupMessages({
  library(limma)
  library(edgeR)
  library(data.table)
  library(babelgene)
})

rules <- param("perturbation")
SERIES <- rules$series
N_ORGANOIDS <- 5 # organoids per treatment

# Moderated statistics of one two-group contrast.
#   log_expr  genes x samples, log scale (tested);  level  the same on the linear scale (expression filter)
fit_contrast <- function(dataset, contrast, ids, symbols, group, reference, log_expr, level) {
  stopifnot(length(unique(group)) == 2, reference %in% group)
  is_reference <- group == reference
  keep <- rowMeans(level[, is_reference, drop = FALSE]) >= rules$min_mean_level |
    rowMeans(level[, !is_reference, drop = FALSE]) >= rules$min_mean_level
  g <- relevel(factor(group), ref = reference)
  fit <- eBayes(lmFit(log_expr[keep, ], model.matrix(~g)), trend = TRUE)
  top <- as.data.table(topTable(fit, coef = 2, number = Inf, sort.by = "none"))
  cbind(
    data.table(
      dataset = dataset, contrast = contrast, gene_id = ids[keep], symbol = symbols[keep],
      n_test = sum(!is_reference), n_ref = sum(is_reference)
    ),
    top[, .(logFC, AveExpr, t, P.Value, adj.P.Val)]
  )
}

# Counts per million with TMM-scaled library sizes, all samples of one series together.
tmm_cpm <- function(counts) {
  counts <- round(counts)
  library_size <- colSums(counts)
  cpm_unscaled <- t(t(counts) / library_size) * 1e6
  expressed <- rowSums(cpm_unscaled >= rules$tmm_filter$min_cpm) >= rules$tmm_filter$min_samples
  y <- DGEList(counts[expressed, , drop = FALSE], lib.size = library_size)
  factors <- calcNormFactors(y, method = "TMM")$samples$norm.factors
  cpm <- t(t(counts) / (library_size * factors)) * 1e6
  list(level = cpm, log = log2(cpm + 1), lib = library_size, norm_factor = factors)
}

effects <- list()
samples <- list()
add_contrast <- function(name, effect_table, sample_names, group) {
  effects[[name]] <<- effect_table
  samples[[name]] <<- data.table(contrast = name, sample = sample_names, group = group)
}

# ---- knock-in series with two ages (columns KI<animal><age>, WT<animal><age>) ------------------------------------
two_ages <- fread(input_path("perturbation.knockin_two_ages"))
symbol_of <- setNames(two_ages$Name, two_ages$ID)
for (age in SERIES$knockin_two_ages$ages_weeks) {
  columns <- grep(paste0("^(KI|WT)[0-9]", age, "$"), names(two_ages), value = TRUE)
  stopifnot(length(columns) == 8)
  x <- as.matrix(two_ages[, ..columns])
  group <- sub("[0-9]+$", "", columns)
  name <- paste0("knockin_vs_wildtype_", age, "wk")
  result <- fit_contrast(
    SERIES$knockin_two_ages$accession, name, two_ages$ID, two_ages$Name, group, "WT", log2(x + 1), x
  )
  add_contrast(name, result, columns, group)
}

# ---- 24-week cohort: wild type, untreated knock-in, mavacamten-treated knock-in ----------------------------------
drug <- fread(input_path("perturbation.knockin_mavacamten"))
setnames(drug, 1, "gene_id")
drug_symbol <- unname(symbol_of[drug$gene_id])
drug_samples <- names(drug)[-1]
drug_group <- ifelse(
  grepl("^WT_", drug_samples), "WT",
  ifelse(grepl("_MAVA$", drug_samples), "KI_mavacamten", "KI_untreated")
)
names(drug_group) <- drug_samples
print(table(drug_group))
drug_cpm <- tmm_cpm(as.matrix(drug[, -1]))
cat(
  "TMM factors, mavacamten series:",
  paste(sprintf("%s %.3f", drug_samples, drug_cpm$norm_factor), collapse = "; "), "\n"
)
DRUG_CONTRASTS <- list(
  c(name = "knockin_vs_wildtype_24wk", test = "KI_untreated", reference = "WT"),
  c(name = "mavacamten_vs_untreated_knockin", test = "KI_mavacamten", reference = "KI_untreated"),
  c(name = "mavacamten_knockin_vs_wildtype", test = "KI_mavacamten", reference = "WT")
)
for (contrast in DRUG_CONTRASTS) {
  columns <- drug_samples[drug_group %in% contrast[c("test", "reference")]]
  group <- unname(drug_group[columns])
  result <- fit_contrast(
    SERIES$knockin_mavacamten$accession, contrast[["name"]], drug$gene_id, drug_symbol, group,
    contrast[["reference"]], drug_cpm$log[, columns], drug_cpm$level[, columns]
  )
  add_contrast(contrast[["name"]], result, columns, group)
}

# ---- organoids: vehicle, mavacamten, nifedipine ------------------------------------------------------------------
mavacamten <- fread(input_path("perturbation.organoid_mavacamten"))[, -1]
others <- fread(input_path("perturbation.organoid_vehicle_nifedipine"))
mavacamten_columns <- grep("^Mavacamten", names(mavacamten), value = TRUE)
vehicle_columns <- grep("^DMSO", names(others), value = TRUE)
nifedipine_columns <- grep("^Nifedipine", names(others), value = TRUE)
stopifnot(
  length(mavacamten_columns) == N_ORGANOIDS, length(vehicle_columns) == N_ORGANOIDS,
  length(nifedipine_columns) == N_ORGANOIDS
)
organoid <- merge(
  mavacamten[, c("gene_id", "gene_symbol", mavacamten_columns), with = FALSE],
  others[, c("gene_id", vehicle_columns, nifedipine_columns), with = FALSE],
  by = "gene_id"
)
organoid_samples <- c(vehicle_columns, mavacamten_columns, nifedipine_columns)
organoid_cpm <- tmm_cpm(as.matrix(organoid[, ..organoid_samples]))
cat(
  "TMM factors, organoids:",
  paste(sprintf("%s %.3f", organoid_samples, organoid_cpm$norm_factor), collapse = "; "), "\n"
)
ORGANOID_CONTRASTS <- list(
  organoid_mavacamten_vs_DMSO = mavacamten_columns,
  organoid_nifedipine_vs_DMSO = nifedipine_columns
)
for (name in names(ORGANOID_CONTRASTS)) {
  columns <- c(ORGANOID_CONTRASTS[[name]], vehicle_columns)
  group <- c(rep("drug", N_ORGANOIDS), rep("DMSO", N_ORGANOIDS))
  result <- fit_contrast(
    SERIES$organoid$accession, name, organoid$gene_id, organoid$gene_symbol, group, "DMSO",
    organoid_cpm$log[, columns], organoid_cpm$level[, columns]
  )
  add_contrast(name, result, columns, group)
}

# ---- per-sample log expression of every gene (for heat maps of individual animals and organoids) -----------------
write_expression <- function(ids, symbols, log_expr, file) {
  fwrite(
    cbind(data.table(gene_id = ids, symbol = symbols), round(log_expr, 4)),
    result_path("perturbation", file),
    sep = "\t"
  )
}
age_columns <- grep("^(KI|WT)[0-9](18|3)$", names(two_ages), value = TRUE)
write_expression(
  two_ages$ID, two_ages$Name, log2(as.matrix(two_ages[, ..age_columns]) + 1), "expression_knockin_two_ages.tsv.gz"
)
write_expression(drug$gene_id, drug_symbol, drug_cpm$log[, drug_samples], "expression_knockin_mavacamten.tsv.gz")
write_expression(
  organoid$gene_id, organoid$gene_symbol, organoid_cpm$log[, organoid_samples], "expression_organoid.tsv.gz"
)
fwrite(
  data.table(
    sample = drug_samples, group = unname(drug_group), library_size = drug_cpm$lib,
    tmm_factor = round(drug_cpm$norm_factor, 4)
  ),
  result_path("perturbation", "samples_knockin_mavacamten.tsv"),
  sep = "\t"
)
fwrite(
  data.table(
    sample = organoid_samples, group = rep(c("DMSO", "mavacamten", "nifedipine"), each = N_ORGANOIDS),
    library_size = organoid_cpm$lib, tmm_factor = round(organoid_cpm$norm_factor, 4)
  ),
  result_path("perturbation", "samples_organoid.tsv"),
  sep = "\t"
)

effects <- rbindlist(effects)
fwrite(effects, result_path("perturbation", "effects.tsv.gz"), sep = "\t")
fwrite(rbindlist(samples), result_path("perturbation", "samples.tsv"), sep = "\t")
print(effects[, .(
  genes = .N, up_fdr05 = sum(adj.P.Val < 0.05 & logFC > 0), down_fdr05 = sum(adj.P.Val < 0.05 & logFC < 0)
), by = .(dataset, contrast)])

# ---- orthologues of every mouse symbol measured (one best human orthologue per mouse gene) -----------------------
mouse_symbols <- unique(na.omit(c(two_ages$Name)))
orthologues <- as.data.table(
  babelgene::orthologs(genes = mouse_symbols, species = "mouse", human = FALSE, top = TRUE)
)
fwrite(
  orthologues[, .(mouse = symbol, human = human_symbol, human_ensembl, support_n)],
  result_path("perturbation", "orthologues.tsv"),
  sep = "\t"
)
cat(
  "orthologue pairs:", nrow(orthologues), " babelgene", as.character(packageVersion("babelgene")),
  " limma", as.character(packageVersion("limma")), "\n"
)
