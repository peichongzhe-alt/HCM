# Gene-set tests on RNA-sequencing counts: voom-normalised expression, competitive and self-contained tests,
# random-effects pooling over cohorts. Used by the donor pseudobulk and by the tissue cohorts.

# Default expression filter of edgeR, normalisation by the trimmed mean of M values, voom weights.
voom_normalise <- function(counts, design) {
  y <- edgeR::DGEList(counts)
  keep <- edgeR::filterByExpr(y, design)
  y <- edgeR::calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  limma::voom(y, design)
}

# Gene sets as row indices of an expression object; sets with too few genes after filtering are dropped.
set_indices <- function(sets, v, min_size = param("tissue.min_set_size")) {
  index <- limma::ids2indices(sets, rownames(v))
  index[lengths(index) >= min_size]
}

# One contrast: camera (competitive, accounts for inter-gene correlation), fry (self-contained, directional)
# and the moderated gene-level statistics.
test_contrast <- function(v, design, contrast, index) {
  list(
    camera = limma::camera(v, index, design, contrast = contrast),
    fry = limma::fry(v, index, design, contrast = contrast),
    fit = limma::eBayes(limma::contrasts.fit(limma::lmFit(v, design), contrast))
  )
}

# Expression of every gene standardised over the samples (rows of a log-expression matrix).
row_z <- function(E) (E - rowMeans(E)) / pmax(apply(E, 1, sd), 1e-8)

# Random-effects estimate of one gene over cohorts (DerSimonian-Laird): log fold changes and their standard errors.
random_effects <- function(logFC, se) {
  w <- 1 / se^2
  k <- length(logFC)
  fixed <- sum(w * logFC) / sum(w)
  Q <- sum(w * (logFC - fixed)^2)
  tau2 <- if (k > 1) max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w))) else 0
  w_star <- 1 / (se^2 + tau2)
  estimate <- sum(w_star * logFC) / sum(w_star)
  se_estimate <- sqrt(1 / sum(w_star))
  list(
    n_cohorts = k, logFC = estimate, se = se_estimate, z = estimate / se_estimate,
    p = 2 * pnorm(-abs(estimate / se_estimate)), tau2 = tau2,
    n_same_sign = sum(sign(logFC) == sign(estimate))
  )
}
