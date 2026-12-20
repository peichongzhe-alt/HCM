#!/usr/bin/env Rscript
# Ligand-receptor communication with cardiomyocytes split into thirds of the mechano-stress score (CellChat).
#
#   donor   one model per donor; all inference is taken from these models
#   pooled  one model per disease group on the pooled nuclei, used only for the comparison displays of the package
#
# Settings: secreted, matrix and contact interactions without non-protein signalling; truncated mean of every
# group; raw (log-normalised) data; no weighting by group size; label permutations; groups of at least 30 nuclei.
#
# Requires: communication/input/ (02_export_reference.py)
# Outputs:  communication/per_donor/<donor>/ and communication/pooled/<group>/ with cellchat.rds,
#           lr_probabilities.tsv.gz, pathway_probabilities.tsv.gz, groups.tsv
#
# Run from the repository root:  Rscript analysis/07_communication/03_cellchat.R donor|pooled

source("R/setup.R")
source("R/sparse_io.R")
source("R/communication.R")
suppressPackageStartupMessages({
  library(CellChat)
  library(Matrix)
  library(data.table)
  library(parallel)
})

mode <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(mode %in% c("donor", "pooled"))
rules <- param("communication")
genes <- communication_genes()
donors <- communication_donors()
database <- subsetDB(CellChatDB.human)

# Fit one model, write its tables to `out` and return a one-line summary.
fit_model <- function(x, meta, unit, seed, out) {
  min_nuclei <- rules$min_nuclei_per_group
  group_size <- table(meta$group)
  keep <- meta$group %in% names(group_size)[group_size >= min_nuclei]
  x <- x[, keep]
  meta <- meta[keep]
  labels <- data.frame(labels = meta$group, samples = factor(meta$donor_id), row.names = meta$cell_id)
  future::plan("sequential")
  set.seed(seed)

  cc <- createCellChat(object = x, meta = labels, group.by = "labels")
  cc@DB <- database
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(
    cc,
    thresh.pc = 0, thresh.fc = 0, thresh.p = 0.05, only.pos = TRUE, min.cells = min_nuclei
  )
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(
    cc,
    type = "triMean", raw.use = TRUE, population.size = FALSE, distance.use = FALSE,
    nboot = rules$n_permutations, seed.use = seed, Kh = 0.5, n = 1
  )
  cc <- filterCommunication(cc, min.cells = min_nuclei)
  cc <- computeCommunProbPathway(cc, thresh = 0.05)
  cc <- aggregateNet(cc, thresh = 0.05)
  cc <- netAnalysis_computeCentrality(cc, slot.name = "netP")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  saveRDS(cc, file.path(out, "cellchat.rds"))

  pairs <- as.data.table(as.table(cc@net$prob))
  setnames(pairs, c("source", "target", "interaction_name", "probability"))
  p_values <- as.data.table(as.table(cc@net$pval))
  setnames(p_values, c("source", "target", "interaction_name", "p_label_shuffle"))
  pairs <- merge(pairs, p_values, by = c("source", "target", "interaction_name"))
  pairs[, supported := probability > 0 & p_label_shuffle < 0.05]
  annotation <- as.data.table(cc@DB$interaction)[, .(interaction_name, pathway_name, ligand, receptor, annotation)]
  pairs <- merge(pairs, annotation, by = "interaction_name", all.x = TRUE, sort = FALSE)
  pairs[, unit := unit]
  fwrite(pairs[probability > 0], file.path(out, "lr_probabilities.tsv.gz"), sep = "\t")

  pathways <- as.data.table(as.table(cc@netP$prob))
  setnames(pathways, c("source", "target", "pathway_name", "probability"))
  pathways[, unit := unit]
  fwrite(pathways[probability > 0], file.path(out, "pathway_probabilities.tsv.gz"), sep = "\t")
  fwrite(
    data.table(
      unit = unit, group = names(group_size), n_nuclei = as.integer(group_size),
      used = as.integer(group_size) >= min_nuclei
    ),
    file.path(out, "groups.tsv"),
    sep = "\t"
  )
  c(
    unit = unit, nuclei = ncol(x), groups = sum(group_size >= min_nuclei), lr_tested = dim(cc@net$prob)[3],
    lr_supported = sum(pairs$supported), pathways = length(cc@netP$pathways)
  )
}

if (mode == "donor") {
  summaries <- mclapply(seq_len(nrow(donors)), function(k) {
    donor <- donors$donor_id[k]
    out <- communication_dir("per_donor", donor)
    if (file.exists(file.path(out, "groups.tsv"))) {
      return(c(unit = donor, note = "done already"))
    }
    nuclei <- read_donor_nuclei(donor, genes)
    tryCatch(
      fit_model(nuclei$x, nuclei$meta, donor, SEED + k, out),
      error = function(e) c(unit = donor, error = conditionMessage(e))
    )
  }, mc.cores = rules$workers, mc.preschedule = FALSE)
} else {
  pooled_groups <- unlist(rules$pooled_groups)
  summaries <- mclapply(seq_along(pooled_groups), function(k) {
    group <- pooled_groups[k]
    nuclei <- lapply(donors[disease == group]$donor_id, read_donor_nuclei, genes = genes)
    x <- do.call(cbind, lapply(nuclei, `[[`, "x"))
    meta <- rbindlist(lapply(nuclei, `[[`, "meta"))
    fit_model(x, meta, group, SEED + rules$pooled_seed_offset + k, communication_dir("pooled", group))
  }, mc.cores = length(pooled_groups))
}
print(rbindlist(lapply(summaries, function(s) as.data.table(as.list(s))), fill = TRUE))
cat("CellChat", as.character(packageVersion("CellChat")), "\n")
