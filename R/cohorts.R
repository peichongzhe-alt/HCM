# Tissue cohorts (bulk RNA sequencing of myocardium): keys, labels, sample tables and count matrices.

# Cohorts of the pooled analysis in the order of config/analysis.yaml: key -> label.
tissue_cohorts <- function() {
  cohorts <- param("tissue.cohorts")
  stats::setNames(vapply(cohorts, function(x) x$label, ""), vapply(cohorts, function(x) x$key, ""))
}

read_cohort_samples <- function(key) data.table::fread(input_path(sprintf("tissue.%s.samples", key)))
read_cohort_counts <- function(key) data.table::fread(input_path(sprintf("tissue.%s.counts", key)))

# Integer count matrix (genes x samples) of the given samples.
cohort_count_matrix <- function(counts, sample_ids) {
  m <- round(as.matrix(counts[, sample_ids, with = FALSE]))
  rownames(m) <- counts$ensembl_id
  m
}

# Patients and controls of a cohort of the pooled analysis: samples with an unambiguous molecular sex that are
# not donors of the discovery atlas, and their count matrix.
read_patient_control_cohort <- function(key) {
  samples <- read_cohort_samples(key)
  not_in_atlas <- is.na(samples$chaffin_overlap) |
    tolower(as.character(samples$chaffin_overlap)) %in% c("0", "false", "none", "")
  samples <- samples[
    group %in% c("HCM", "Control", "NF", "Donor") & not_in_atlas & molecular_sex_call %in% c("M", "F")
  ]
  counts <- read_cohort_counts(key)
  samples <- samples[sample_id %in% names(counts)]
  list(samples = samples, counts = cohort_count_matrix(counts, samples$sample_id))
}
