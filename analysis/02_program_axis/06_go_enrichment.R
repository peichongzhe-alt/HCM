#!/usr/bin/env Rscript
# Gene Ontology terms over-represented among the members of the two programs, against the genes expressed in
# cardiomyocytes (clusterProfiler::enrichGO: hypergeometric test, Benjamini-Hochberg over the three ontologies).
#
# Requires: program_axis/discovery_gene_association.tsv (01_axis_structure.py)
# Outputs:  program_tables/go_enrichment_<program>.tsv, go_enrichment_objects.rds
#
# Run from the repository root:  Rscript analysis/02_program_axis/06_go_enrichment.R

source("R/setup.R")
source("R/genesets.R")
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(data.table)
})

rules <- param("go_enrichment")
programs <- load_program_table()
expressed <- fread(result_path("program_axis", "discovery_gene_association.tsv"))$ensembl_id
set.seed(SEED)

results <- list()
for (program_id in c(STRESS, HOMEOSTATIC)) {
  members <- programs[MP == program_id]$ensembl_id
  universe <- union(expressed, members)
  enrichment <- enrichGO(
    gene = members, universe = universe, OrgDb = org.Hs.eg.db, keyType = "ENSEMBL", ont = "ALL",
    pAdjustMethod = "BH", pvalueCutoff = rules$p_cutoff, qvalueCutoff = rules$q_cutoff,
    minGSSize = rules$min_term_size, maxGSSize = rules$max_term_size, readable = TRUE
  )
  n_terms <- if (is.null(enrichment)) 0 else nrow(as.data.frame(enrichment))
  cat(program_id, "genes", length(members), "| universe", length(universe), "| terms BH < 0.05:", n_terms, "\n")
  if (n_terms > 0) {
    terms <- as.data.frame(enrichment)
    print(head(terms[, c("ONTOLOGY", "Description", "GeneRatio", "BgRatio", "p.adjust", "Count")], 15))
    results[[program_id]] <- enrichment
    fwrite(
      as.data.table(terms)[, program := program_id],
      result_path("program_tables", paste0("go_enrichment_", program_id, ".tsv")),
      sep = "\t"
    )
  }
}
saveRDS(results, result_path("program_tables", "go_enrichment_objects.rds"))
cat("clusterProfiler", as.character(packageVersion("clusterProfiler")), "\n")
