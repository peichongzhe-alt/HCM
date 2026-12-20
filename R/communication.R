# Inputs and vocabulary of the communication analysis (CellChat models of the reference nuclei).

CM_THIRDS <- c("CM_low", "CM_mid", "CM_high") # cardiomyocytes by third of the mechano-stress score
CM_TOP <- "CM_high"
CM_BOTTOM <- "CM_low"

communication_dir <- function(...) file.path(result_dir("communication"), ...)
communication_genes <- function() data.table::fread(communication_dir("input", "genes.tsv"))
communication_donors <- function() data.table::fread(communication_dir("input", "donors.tsv"))

# Expression (genes x nuclei, ln(1 + CP10k)) and nucleus table of one donor.
read_donor_nuclei <- function(donor, genes = communication_genes()) {
  meta <- data.table::fread(communication_dir("input", paste0(donor, "_cells.tsv")))
  x <- read_genes_by_nuclei(communication_dir("input", donor), genes$symbol, meta$cell_id)
  list(x = x, meta = meta)
}
