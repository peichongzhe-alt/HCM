# Locations and parameters of the analysis for the R scripts (counterpart of src/hcmprog/config.py).
#
# Every R script of the repository starts with `source("R/setup.R")` and is run from the repository root:
#   Rscript analysis/04_disease_shift/03_geneset_tests.R
#
# Environment variables (all optional):
#   HCMPROG_ROOT     repository root (default: the working directory)
#   HCMPROG_PATHS    another copy of config/paths.yaml
#   HCMPROG_PARAMS   another copy of config/analysis.yaml
#   HCMPROG_DATA     root of the inputs (overrides roots$data)
#   HCMPROG_RESULTS  root of the outputs (overrides roots$results)

REPO_ROOT <- normalizePath(Sys.getenv("HCMPROG_ROOT", "."), mustWork = TRUE)
if (!file.exists(file.path(REPO_ROOT, "config", "paths.yaml"))) {
  stop("config/paths.yaml not found: run the script from the repository root or set HCMPROG_ROOT")
}

.env_or <- function(variable, default) {
  value <- Sys.getenv(variable, "")
  if (nzchar(value)) value else default
}

.is_absolute <- function(path) grepl("^(/|[A-Za-z]:)", path)

PATHS <- yaml::read_yaml(.env_or("HCMPROG_PATHS", file.path(REPO_ROOT, "config", "paths.yaml")))
PARAMS <- yaml::read_yaml(.env_or("HCMPROG_PARAMS", file.path(REPO_ROOT, "config", "analysis.yaml")))
SEED <- as.integer(PARAMS$seed)

.root <- function(name, variable) {
  path <- .env_or(variable, PATHS$roots[[name]])
  if (.is_absolute(path)) path else file.path(REPO_ROOT, path)
}

.lookup <- function(tree, dotted_key, what) {
  node <- tree
  for (part in strsplit(dotted_key, ".", fixed = TRUE)[[1]]) {
    if (!is.list(node) || is.null(node[[part]])) {
      stop(sprintf("%s '%s' is not defined in the configuration", what, dotted_key))
    }
    node <- node[[part]]
  }
  node
}

# A value of config/analysis.yaml, for example param("tissue.min_set_size").
param <- function(dotted_key) .lookup(PARAMS, dotted_key, "parameter")

# Location of an input, for example input_path("discovery.lineage_expression").
input_path <- function(dotted_key) {
  path <- .lookup(PATHS$inputs, dotted_key, "input")
  if (.is_absolute(path)) path else file.path(.root("data", "HCMPROG_DATA"), path)
}

# Directory of one group of result tables (created if missing), and a file inside it.
result_dir <- function(key) {
  path <- .lookup(PATHS$results, key, "result directory")
  path <- if (.is_absolute(path)) path else file.path(.root("results", "HCMPROG_RESULTS"), path)
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  path
}
result_path <- function(key, ...) file.path(result_dir(key), ...)

# A gene list or table shipped with the repository (resources/).
resource_path <- function(name) file.path(.root("resources", "HCMPROG_RESOURCES"), name)

# Console message behind the seconds elapsed since the script started.
.T0 <- Sys.time()
stamp <- function(...) {
  cat(sprintf("[%6.1f s]", as.numeric(difftime(Sys.time(), .T0, units = "secs"))), ..., "\n")
}
