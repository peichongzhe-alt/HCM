"""Within-donor expression residuals and program scores (equations 1 to 3 of the Methods)."""

from __future__ import annotations

import numpy as np
import pandas as pd

from hcmprog.config import param


def zscore(values: np.ndarray) -> np.ndarray:
    """Standardise a vector (population standard deviation)."""
    return (values - values.mean()) / values.std()


def residual_z(counts, total, usable, min_detection: float | None = None, covariates=None):
    """Depth-adjusted, standardised expression of the nuclei of one donor.

    Counts are scaled to 10,000 per nucleus and log-transformed; every gene is regressed on the log10 total count
    of the nucleus (and on optional covariates) and the residual is divided by its standard deviation.

    Parameters
    ----------
    counts         nuclei x genes sparse count matrix of one donor
    total          total count of every nucleus over all genes
    usable         boolean mask of genes that may be used (chromosomes 1 to 22 and X)
    min_detection  a gene is kept if detected in at least this fraction of the nuclei
    covariates     optional per-nucleus vectors that are regressed out as well

    Returns
    -------
    kept       indices of the genes that are kept
    residuals  nuclei x kept genes, unit variance per gene (float32)
    detection  detection rate of every gene of the matrix
    """
    if min_detection is None:
        min_detection = param("scoring.min_detection")
    detection = np.asarray((counts > 0).mean(0)).ravel()
    kept = np.flatnonzero((detection >= min_detection) & usable)
    dense = counts[:, kept].toarray().astype(np.float32)
    expression = np.log1p(dense / total[:, None].astype(np.float32) * 1e4)
    log_depth = np.log10(total)
    design = [np.ones(len(log_depth)), log_depth - log_depth.mean()]
    if covariates is not None:
        for covariate in covariates:
            covariate = np.asarray(covariate, float)
            covariate = np.where(np.isfinite(covariate), covariate, np.nanmean(covariate))
            if np.nanstd(covariate) > 0:
                design.append(covariate - covariate.mean())
    design = np.column_stack(design).astype(np.float32)
    expression -= design @ np.linalg.lstsq(design, expression, rcond=None)[0]
    spread = expression.std(0)
    varying = spread > 0
    return kept[varying], expression[:, varying] / spread[varying], detection


def mean_pairwise_r(residuals: np.ndarray, columns: np.ndarray) -> float:
    """Mean pairwise Pearson correlation among unit-variance columns, from the variance of their mean."""
    k = len(columns)
    if k < 3:
        return np.nan
    mean_of_columns = residuals[:, columns].mean(1)
    return (k * mean_of_columns.var() - 1.0) / (k - 1.0)


def rank_deciles(score: np.ndarray, n_bins: int = 10) -> np.ndarray:
    """Equal-sized bins (0 to ``n_bins`` - 1) of the nuclei by rank of a score; ties are broken by order."""
    return pd.qcut(pd.Series(score).rank(method="first"), n_bins, labels=False).values


def program_class(stress: pd.Series, homeostatic: pd.Series) -> np.ndarray:
    """Dominant program of every nucleus.

    Mechano-stress dominant: positive mechano-stress score above the homeostatic score. Homeostatic dominant:
    positive homeostatic score at least as large as the mechano-stress score. Otherwise neither.
    """
    return np.where(
        (stress > 0) & (stress > homeostatic),
        "Mechano-stress dominant",
        np.where((homeostatic > 0) & (homeostatic >= stress), "Homeostatic dominant", "Neither program"),
    )
