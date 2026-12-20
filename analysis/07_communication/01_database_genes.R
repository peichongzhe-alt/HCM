#!/usr/bin/env Rscript
# Gene symbols of the ligand-receptor database used for the communication analysis (CellChat, human, without
# non-protein signalling), so that the export step writes only the genes that can enter the model.
#
# Output: communication/input/db_genes.txt
#
# Run from the repository root:  Rscript analysis/07_communication/01_database_genes.R

source("R/setup.R")
suppressPackageStartupMessages(library(CellChat))

input_dir <- file.path(result_dir("communication"), "input")
dir.create(input_dir, recursive = TRUE, showWarnings = FALSE)
genes <- unique(extractGene(subsetDB(CellChatDB.human)))
writeLines(genes, file.path(input_dir, "db_genes.txt"))
cat("database genes:", length(genes), "| CellChat", as.character(packageVersion("CellChat")), "\n")
