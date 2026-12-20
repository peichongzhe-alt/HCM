#!/usr/bin/env Rscript
# Install the R packages used by the analysis and figure scripts (R 4.5).
#   Rscript environment/install_r_packages.R
# The versions used for the paper are listed in docs/environment.md.

cran <- c(
  # configuration and tables
  "yaml", "jsonlite", "data.table", "dplyr", "stringr", "Matrix", "mgcv", "future", "igraph", "babelgene",
  # figures
  "ggplot2", "patchwork", "cowplot", "ggtext", "ggrepel", "ggforce", "ggalluvial", "ggbeeswarm", "ggdensity",
  "ggdist", "ggridges", "ggnewscale", "ggside", "ggtern", "ggcorrplot", "ggraph", "circlize", "gridGraphics",
  "scales", "ragg", "svglite", "systemfonts", "topr",
  # installers of the packages below
  "remotes", "BiocManager"
)
bioconductor <- c(
  "limma", "edgeR", "fgsea", "clusterProfiler", "enrichplot", "org.Hs.eg.db", "ComplexHeatmap", "BiocParallel",
  "SingleCellExperiment", "slingshot", "tradeSeq", "miloR", "mistyR"
)
github <- c("jinworks/CellChat", "saeyslab/nichenetr", "alserglab/mascarade", "ricardo-bion/ggradar")

not_installed <- function(packages) packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
install.packages(not_installed(cran))
BiocManager::install(not_installed(bioconductor), update = FALSE, ask = FALSE)
for (repository in github) {
  if (!requireNamespace(basename(repository), quietly = TRUE)) {
    remotes::install_github(repository, upgrade = "never")
  }
}
