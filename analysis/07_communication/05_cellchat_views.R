#!/usr/bin/env Rscript
# Two views of a pooled communication model for the comparison displays of the package: the same model with either
# the stress-low or the stress-high third as the only cardiomyocyte group, merged so that the information flow
# towards the two thirds can be contrasted. Inference stays with the donor-level tests of 04_cellchat_summary.R;
# this step only prepares objects and tables for display.
#
# Requires: communication/pooled/<group>/cellchat.rds (03_cellchat.R pooled)
# Outputs (communication/): views_<group>.rds, information_flow_to_cardiomyocyte_thirds_<group>.tsv,
#                           signalling_role_<group>.tsv
#
# Run from the repository root:  Rscript analysis/07_communication/05_cellchat_views.R

source("R/setup.R")
source("R/sparse_io.R")
source("R/communication.R")
suppressPackageStartupMessages({
  library(CellChat)
  library(data.table)
})

VIEW_NAMES <- c("Stress-low third", "Stress-high third")

for (disease_group in unlist(param("communication.pooled_groups"))) {
  model <- readRDS(communication_dir("pooled", disease_group, "cellchat.rds"))
  cell_groups <- levels(model@idents)
  cat(disease_group, "groups:", paste(cell_groups, collapse = ", "), "\n")

  # the model with one third as the only cardiomyocyte group, named "Cardiomyocyte"
  single_third <- function(third) {
    view <- subsetCellChat(model, idents.use = setdiff(cell_groups, setdiff(CM_THIRDS, third)))
    view <- updateClusterLabels(view, old.cluster.name = third, new.cluster.name = "Cardiomyocyte")
    netAnalysis_computeCentrality(view, slot.name = "netP")
  }
  low <- single_third(CM_BOTTOM)
  high <- single_third(CM_TOP)
  merged <- mergeCellChat(list(low = low, high = high), add.names = VIEW_NAMES, cell.prefix = TRUE)
  saveRDS(list(low = low, high = high, merged = merged), communication_dir(paste0("views_", disease_group, ".rds")))

  flow <- rankNet(
    merged,
    mode = "comparison", measure = "weight", targets.use = "Cardiomyocyte", stacked = TRUE, do.stat = FALSE,
    return.data = TRUE
  )
  flow <- as.data.table(flow$signaling.contribution)
  fwrite(
    flow[, disease := disease_group],
    communication_dir(paste0("information_flow_to_cardiomyocyte_thirds_", disease_group, ".tsv")),
    sep = "\t"
  )
  print(head(flow[order(-contribution)], 12))

  # outgoing and incoming strength of every group of the full model
  model <- netAnalysis_computeCentrality(model, slot.name = "netP")
  roles <- as.data.table(netAnalysis_signalingRole_scatter(model)$data)
  fwrite(
    roles[, disease := disease_group],
    communication_dir(paste0("signalling_role_", disease_group, ".tsv")),
    sep = "\t"
  )
}
cat("CellChat", as.character(packageVersion("CellChat")), "\n")
