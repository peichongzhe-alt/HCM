#!/usr/bin/env Rscript
# Which ligands of the niche are predicted to regulate the mechano-stress program (NicheNet, human prior v2)?
#
# One context per donor of the discovery atlas: the receiver is the donor's cardiomyocytes; the background is the
# genes detected in at least 10% of them that the prior holds; potential ligands are detected in at least 10% of a
# non-cardiomyocyte lineage with at least 30 nuclei and have a receptor detected in at least 10% of the
# cardiomyocytes. Gene sets: all members of the mechano-stress program, its new members, the homeostatic program.
#
# Calibration: a ligand with many general targets scores high for any gene set. The activity of every ligand (the
# Pearson correlation between set membership and the regulatory potential of the ligand over the background) is
# therefore also computed for 200 random gene sets matched to the members on chromosome and on the tenth of
# detection in the donor's cardiomyocytes; z = (observed - mean of the random sets) / their standard deviation.
#
# Outputs (ligand_activity/): ligand_activities.tsv.gz, sender_receptor_evidence.tsv.gz, ligand_summary.tsv,
#                             run.json
#
# Run from the repository root:  Rscript analysis/07_communication/06_ligand_activity.R

source("R/setup.R")
source("R/genesets.R")
source("R/annotation.R")
suppressPackageStartupMessages({
  library(nichenetr)
  library(data.table)
  library(jsonlite)
})

rules <- param("ligand_activity")
n_random <- param("null_sets.ligand_activity")
workers <- max(1L, parallel::detectCores() - 2L)

ligand_target <- readRDS(input_path("priors.nichenet_ligand_target"))
ligand_receptor <- unique(as.data.table(readRDS(input_path("priors.nichenet_ligand_receptor")))[, .(from, to)])
expression <- fread(input_path("discovery.lineage_expression"))
program_sets <- load_program_sets()
SETS <- list(
  MP5 = program_sets[[STRESS]], MP5_offlist = program_sets[[STRESS_NEW]], MP4 = program_sets[[HOMEOSTATIC]]
)
program_genes <- unique(load_program_table()$ensembl_id)
chromosome_of <- gene_chromosomes()

contexts <- unique(expression[group == "CM", .(donor_id, disease, n_cells)])
setorder(contexts, disease, donor_id)

# Indices of non-program genes of the same chromosome and detection tenth as a member; the window of tenths is
# widened while fewer than `min_pool` genes qualify.
matched_pool <- function(member, eligible, chromosome, decile) {
  pool <- which(eligible & chromosome == chromosome[member] & decile == decile[member])
  width <- 1
  while (length(pool) < rules$min_pool && width < 10) {
    pool <- which(eligible & chromosome == chromosome[member] & abs(decile - decile[member]) <= width)
    width <- width + 1
  }
  pool
}

analyse_context <- function(i) {
  set.seed(SEED + i)
  donor_i <- contexts$donor_id[i]
  disease_i <- contexts$disease[i]
  receiver <- expression[donor_id == donor_i & group == "CM" & detection >= rules$min_detection]
  receiver <- unique(receiver, by = "symbol")
  receiver <- receiver[symbol %in% rownames(ligand_target)]
  background <- receiver$symbol

  senders <- expression[
    donor_id == donor_i & !grepl("^CM", group) & n_cells >= rules$min_nuclei & detection >= rules$min_detection
  ]
  evidence <- merge(
    unique(senders[, .(sender = group, ligand = symbol, ligand_detection = detection)]), ligand_receptor,
    by.x = "ligand", by.y = "from", allow.cartesian = TRUE
  )
  evidence <- merge(
    evidence, unique(receiver[, .(to = symbol, receptor_detection = detection)], by = "to"),
    by = "to"
  )
  ligands <- colnames(ligand_target)[colnames(ligand_target) %in% unique(evidence$ligand)]
  if (contexts$n_cells[i] < rules$min_nuclei || !length(ligands)) {
    return(NULL)
  }

  # background genes x ligands, columns standardised
  potential <- scale(ligand_target[background, ligands, drop = FALSE])
  pearson_of <- function(rows) {
    membership <- numeric(length(background))
    membership[rows] <- 1
    as.vector(crossprod(potential, scale(membership)) / (length(background) - 1))
  }
  decile <- cut(rank(receiver$detection, ties.method = "first"), 10, labels = FALSE)
  chromosome <- chromosome_of[receiver$ensembl_id]
  eligible <- !(receiver$ensembl_id %in% program_genes)

  activities <- list()
  for (set_name in names(SETS)) {
    members <- which(receiver$ensembl_id %in% SETS[[set_name]])
    if (length(members) < rules$min_set_size) next
    activity <- as.data.table(predict_ligand_activities(
      geneset = background[members], background_expressed_genes = background,
      ligand_target_matrix = ligand_target, potential_ligands = ligands, single = TRUE
    ))
    observed <- pearson_of(members)
    stopifnot(max(abs(observed - activity$pearson[match(ligands, activity$test_ligand)]), na.rm = TRUE) < 1e-6)
    pools <- lapply(members, matched_pool, eligible = eligible, chromosome = chromosome, decile = decile)
    null <- vapply(seq_len(n_random), function(k) {
      pearson_of(unique(vapply(pools, function(pool) pool[sample.int(length(pool), 1)], 1L)))
    }, numeric(length(ligands)))
    activity <- activity[match(ligands, test_ligand)]
    activity[, `:=`(
      null_mean = rowMeans(null), null_sd = apply(null, 1, sd), donor_id = donor_i, disease = disease_i,
      gene_set = set_name, n_set = length(members), n_background = length(background)
    )]
    activity[, z := (pearson - null_mean) / null_sd]
    activity[, rank_pearson := frank(-pearson)]
    activity[, rank_z := frank(-z)]
    activities[[set_name]] <- activity
  }
  list(
    activity = rbindlist(activities),
    evidence = evidence[, .(
      donor_id = donor_i, disease = disease_i, sender, ligand,
      receptor = to, ligand_detection, receptor_detection
    )]
  )
}

results <- parallel::mclapply(seq_len(nrow(contexts)), analyse_context, mc.cores = workers)
failed <- vapply(results, inherits, logical(1), "try-error")
if (any(failed)) {
  print(results[failed][[1]])
  stop("a context failed")
}
activity <- rbindlist(lapply(results, function(r) r$activity))
evidence <- rbindlist(lapply(results, function(r) r$evidence))
fwrite(activity, result_path("ligand_activity", "ligand_activities.tsv.gz"), sep = "\t")
fwrite(evidence, result_path("ligand_activity", "sender_receptor_evidence.tsv.gz"), sep = "\t")

# ---- summary per gene set, disease group and ligand --------------------------------------------------------------
summary <- activity[, .(
  median_pearson = median(pearson), median_z = median(z), n_z_gt2 = sum(z > 2), n_contexts = .N,
  median_rank_pearson = as.numeric(median(rank_pearson)), median_rank_z = as.numeric(median(rank_z))
), by = .(gene_set, disease, ligand = test_ligand)]
# the four sending lineages and the four receptors seen in most donors
by_sender <- evidence[, .(n_donors = uniqueN(donor_id)), by = .(disease, ligand, sender)][order(-n_donors)]
senders <- by_sender[,
  .(senders = paste(head(paste0(sender, "(", n_donors, ")"), 4), collapse = " ")),
  by = .(disease, ligand)
]
by_receptor <- evidence[, .(n_donors = uniqueN(donor_id)), by = .(disease, ligand, receptor)][order(-n_donors)]
receptors <- by_receptor[, .(receptors = paste(head(receptor, 4), collapse = " ")), by = .(disease, ligand)]
summary <- merge(summary, senders, by = c("disease", "ligand"), all.x = TRUE)
summary <- merge(summary, receptors, by = c("disease", "ligand"), all.x = TRUE)
summary <- summary[order(gene_set, disease, -median_z)]
fwrite(summary, result_path("ligand_activity", "ligand_summary.tsv"), sep = "\t")

write_json(
  list(
    nichenetr = as.character(packageVersion("nichenetr")), contexts = contexts[, .N, by = disease],
    n_null = n_random, sets = lapply(SETS, length)
  ),
  result_path("ligand_activity", "run.json"),
  pretty = TRUE, auto_unbox = TRUE
)
options(width = 230)
for (set_name in names(SETS)) {
  rows <- summary[gene_set == set_name & disease == "HCM" & n_contexts >= 8][order(-median_z)]
  cat("\n==", set_name, "HCM: ligands", nrow(rows), "; highest calibrated z\n")
  print(rows[1:10, .(
    ligand,
    median_z = round(median_z, 2), n_z_gt2, n_contexts, median_pearson = round(median_pearson, 3)
  )])
}
cat("nichenetr", as.character(packageVersion("nichenetr")), "\n")
