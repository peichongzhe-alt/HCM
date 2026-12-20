#!/usr/bin/env Rscript
# Which lineages predict the program score of a myocardial spot: those in the same spot (intra view) or those in the
# wider neighbourhood (para view, radial kernel of five array units)? Multi-view model of MISTy, one model per
# section, with the pipeline that Kuppe et al. 2022 used for cardiomyocyte states; the target is the program score
# of the spot (cardiomyocyte-restricted members, residual of library size and cardiomyocyte abundance).
#
# Requires: spatial/spot_scores.tsv.gz (01_program_scores.py)
# Outputs (spatial_multiview/): improvements.tsv, importances.tsv, contributions.tsv, <target>/<section>/ (MISTy)
#
# Run from the repository root:  Rscript analysis/08_spatial/06_multiview.R

source("R/setup.R")
suppressPackageStartupMessages({
  library(mistyR)
  library(data.table)
  library(dplyr)
})

rules <- param("multiview")
out <- result_dir("spatial_multiview")
scores <- fread(result_path("spatial", "spot_scores.tsv.gz"))
spots <- fread(input_path("second_cohort.visium_spots"))

# predictors: abundances of every lineage except cardiomyocytes, if present in the data
predictors <- setdiff(grep("^abundance_", names(spots), value = TRUE), unlist(rules$excluded_predictors))
predictors <- predictors[vapply(predictors, function(p) sum(spots[[p]]) > 0, logical(1))]

set.seed(SEED)
folders <- character()
for (target in unlist(rules$targets)) {
  for (section_id in sort(unique(spots$section))) {
    target_score <- scores[section == section_id, .(spot_id, score = get(target))]
    d <- merge(spots[section == section_id], target_score, by = "spot_id", all.x = TRUE)
    geometry <- data.frame(row = d$array_row, col = d$array_col, row.names = d$spot_id)
    region <- d$spot_id[d$share_CM >= rules$min_cardiomyocyte_share & is.finite(d$score)]
    if (length(region) < rules$min_spots) next
    abundance <- as.data.frame(d[, ..predictors])
    names(abundance) <- make.names(sub("^abundance_", "", names(abundance)))
    rownames(abundance) <- d$spot_id
    main <- data.frame(program_score = d$score, row.names = d$spot_id)[region, , drop = FALSE]

    clear_cache()
    # the para view is computed over all spots of the section and then restricted to the myocardial region
    para <- create_initial_view(abundance) %>% add_paraview(geometry, l = rules$neighbourhood_radius)
    para_name <- grep("^paraview", names(para), value = TRUE)
    stopifnot(length(para_name) == 1)
    para_data <- as.data.frame(para[[para_name]]$data)
    rownames(para_data) <- d$spot_id
    views <- create_initial_view(main) %>%
      add_views(create_view("intra_pred", abundance[region, , drop = FALSE])) %>%
      add_views(create_view("para_pred_5", para_data[region, , drop = FALSE]))
    folder <- file.path(out, target, section_id)
    run_misty(views, results.folder = folder, cached = FALSE)
    folders <- c(folders, folder)
    cat(target, section_id, "region", length(region), "of", nrow(d), "spots\n")
  }
}

results <- collect_results(folders)
# section and target of every row, from the result folder <target>/<section>
label <- function(x) {
  x <- as.data.table(x)
  x[, `:=`(section = basename(sample), target_set = basename(dirname(sample)))]
  x[, sample := NULL]
  x
}
improvements <- label(results$improvements)
importances <- label(results$importances)
fwrite(improvements, file.path(out, "improvements.tsv"), sep = "\t")
fwrite(importances, file.path(out, "importances.tsv"), sep = "\t")
fwrite(label(results$contributions), file.path(out, "contributions.tsv"), sep = "\t")

print(dcast(
  improvements[measure %in% c("intra.R2", "multi.R2", "gain.R2")],
  target_set + section ~ measure,
  value.var = "value"
))
cat("mistyR", as.character(packageVersion("mistyR")), "\n")
