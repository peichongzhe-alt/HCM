#!/usr/bin/env Rscript
# Donor-level inference on the per-donor communication models: which ligand-receptor pairs and pathways reach
# cardiomyocytes of the top third of the mechano-stress score more or less strongly than cardiomyocytes of the
# bottom third of the same donor (signed-rank test over donors, Benjamini-Hochberg).
#
# The thirds of one donor share all sending cells, so a difference reflects the receptors of the cardiomyocytes.
#
# Requires: communication/per_donor/ (03_cellchat.R donor)
# Outputs (communication/): incoming_lr_high_vs_low.tsv, incoming_lr_by_donor.tsv.gz,
#   incoming_pathway_high_vs_low.tsv, incoming_pathway_by_donor.tsv.gz,
#   incoming_pathway_total_high_vs_low.tsv, incoming_pathway_total_by_donor.tsv
#
# Run from the repository root:  Rscript analysis/07_communication/04_cellchat_summary.R

source("R/setup.R")
source("R/sparse_io.R")
source("R/communication.R")
suppressPackageStartupMessages(library(data.table))

rules <- param("communication")
donors <- communication_donors()
genes <- communication_genes()
modelled <- donors$donor_id[file.exists(communication_dir("per_donor", donors$donor_id, "groups.tsv"))]
cat("donors with a model:", length(modelled), "of", nrow(donors), "\n")

read_all <- function(file) {
  rbindlist(lapply(modelled, function(d) fread(communication_dir("per_donor", d, file))[, donor_id := d]))
}
pairs <- read_all("lr_probabilities.tsv.gz")
pathways <- read_all("pathway_probabilities.tsv.gz")
groups <- read_all("groups.tsv")
disease_of <- setNames(donors$disease, donors$donor_id)

# pairs whose ligand or receptor is a member of either program
member_symbols <- toupper(c(genes[mechano_stress_member == TRUE]$symbol, genes[homeostatic_member == TRUE]$symbol))
subunits <- function(x) strsplit(toupper(x), "_", fixed = TRUE)[[1]]
pairs[, involves_member := vapply(
  seq_len(.N), function(i) any(c(subunits(ligand[i]), subunits(receptor[i])) %in% member_symbols), logical(1)
)]
senders <- setdiff(unique(groups$group), CM_THIRDS)

# Probability towards the top and the bottom third of every donor, side by side. A missing value counts as zero
# only if the sending group was modelled in that donor.
top_against_bottom <- function(probabilities, keys) {
  received <- probabilities[target %in% c(CM_TOP, CM_BOTTOM) & source %in% senders]
  received[, `:=`(cm = target, partner = source)]
  formula <- as.formula(paste("donor_id + partner +", paste(keys, collapse = " + "), "~ cm"))
  wide <- dcast(received, formula, value.var = "probability", fill = 0)
  for (third in c(CM_TOP, CM_BOTTOM)) if (!third %in% names(wide)) wide[[third]] <- 0
  used_groups <- groups[used == TRUE, .(donor_id, group)]
  wide <- wide[paste(donor_id, partner) %in% paste(used_groups$donor_id, used_groups$group)]
  wide[, `:=`(delta = CM_high - CM_low, disease = disease_of[donor_id])]
  wide
}

signed_rank_p <- function(delta) {
  if (sum(delta != 0) < rules$min_nonzero_differences) {
    return(NA_real_)
  }
  suppressWarnings(wilcox.test(delta)$p.value)
}

# Top third in patients against top third in non-failing donors.
group_difference_p <- function(high, disease) {
  enough <- sum(high > 0) >= rules$min_donors_present &&
    sum(disease == "HCM") >= rules$min_donors_per_group && sum(disease == "NF") >= rules$min_donors_per_group
  if (!enough) {
    return(NA_real_)
  }
  suppressWarnings(wilcox.test(high[disease == "HCM"], high[disease == "NF"])$p.value)
}

paired_tests <- function(wide, keys) {
  tests <- wide[, .(
    n_donors = .N,
    n_donors_present = sum(CM_high > 0 | CM_low > 0),
    median_high = median(CM_high),
    median_low = median(CM_low),
    median_delta = median(delta),
    mean_delta = mean(delta),
    frac_donors_higher = mean(delta > 0),
    frac_donors_lower = mean(delta < 0),
    p_signed_rank = signed_rank_p(delta),
    delta_HCM = mean(delta[disease == "HCM"]),
    delta_NF = mean(delta[disease == "NF"]),
    p_HCM_vs_NF_high = group_difference_p(CM_high, disease),
    high_HCM = mean(CM_high[disease == "HCM"]),
    high_NF = mean(CM_high[disease == "NF"])
  ), by = c("partner", keys)]
  tests <- tests[n_donors_present >= rules$min_donors_present]
  tests[, q_signed_rank := p.adjust(p_signed_rank, "BH")]
  tests[, q_HCM_vs_NF_high := p.adjust(p_HCM_vs_NF_high, "BH")]
  tests[order(p_signed_rank)]
}

write <- function(table, file) fwrite(table, communication_dir(file), sep = "\t")

# ---- ligand-receptor pairs by sending group ----------------------------------------------------------------------
PAIR_KEYS <- c("interaction_name", "pathway_name", "ligand", "receptor", "annotation", "involves_member")
pair_wide <- top_against_bottom(pairs, PAIR_KEYS)
pair_tests <- paired_tests(pair_wide, PAIR_KEYS)
write(pair_tests, "incoming_lr_high_vs_low.tsv")
write(pair_wide, "incoming_lr_by_donor.tsv.gz")

# ---- pathways by sending group -----------------------------------------------------------------------------------
pathway_wide <- top_against_bottom(pathways, "pathway_name")
write(paired_tests(pathway_wide, "pathway_name"), "incoming_pathway_high_vs_low.tsv")
write(pathway_wide, "incoming_pathway_by_donor.tsv.gz")

# ---- pathways, all senders summed: total incoming strength of each third -----------------------------------------
strength <- pathways[
  target %in% CM_THIRDS & source %in% senders,
  .(strength = sum(probability)),
  by = .(donor_id, pathway_name, target)
]
total_wide <- dcast(strength, donor_id + pathway_name ~ target, value.var = "strength", fill = 0)
total_wide[, `:=`(delta = CM_high - CM_low, disease = disease_of[donor_id])]
total_tests <- total_wide[, .(
  n_donors = .N,
  median_delta = median(delta),
  frac_higher = mean(delta > 0),
  p = signed_rank_p(delta),
  mean_high = mean(CM_high),
  mean_low = mean(CM_low)
), by = pathway_name][n_donors >= rules$min_donors_present]
total_tests[, q := p.adjust(p, "BH")]
write(total_tests[order(p)], "incoming_pathway_total_high_vs_low.tsv")
write(total_wide, "incoming_pathway_total_by_donor.tsv")

# ---- console summary ---------------------------------------------------------------------------------------------
cat(
  "\nincoming pairs, top against bottom third (BH q < 0.05):", sum(pair_tests$q_signed_rank < 0.05, na.rm = TRUE),
  "of", nrow(pair_tests), "\n"
)
cat("\npathways, total incoming strength:\n")
print(head(total_tests[order(p), .(
  pathway_name, n_donors,
  frac_higher = round(frac_higher, 2), median_delta = signif(median_delta, 3), q = signif(q, 3)
)], 25))
