# Inputs shared by the trajectory steps: the manifold table and the raw counts of the tradeSeq gene panel.

trajectory_path <- function(...) result_path("trajectory", ...)
read_manifold <- function() data.table::fread(trajectory_path("cm_manifold_cells.tsv.gz"))
read_pseudotime <- function() data.table::fread(trajectory_path("slingshot_pseudotime.tsv.gz"))

# Raw counts (genes x nuclei) of the balanced subsample, with the gene and nucleus tables that describe them.
read_panel_counts <- function() {
  genes <- data.table::fread(trajectory_path("ts_genes.tsv"))
  nuclei <- data.table::fread(trajectory_path("ts_cells.tsv"))
  counts <- read_genes_by_nuclei(trajectory_path("ts_counts"), genes$ensembl_id, nuclei$cell)
  list(counts = counts, genes = genes, nuclei = nuclei)
}
