"""Small statistical helpers shared by the analysis steps."""

from __future__ import annotations

import numpy as np
from scipy.stats import rankdata


def cohen_d(x: np.ndarray, y: np.ndarray) -> float:
    """Standardised difference of two group means with the pooled standard deviation."""
    pooled = np.sqrt(((len(x) - 1) * np.var(x, ddof=1) + (len(y) - 1) * np.var(y, ddof=1)) / (len(x) + len(y) - 2))
    return (np.mean(x) - np.mean(y)) / pooled if pooled > 0 else np.nan


def empirical_p(observed: float, null) -> float:
    """Two-sided empirical P value against a null sample (equation 4); never below 1 / len(null)."""
    null = np.asarray(null)
    tail = min((null >= observed).mean(), (null <= observed).mean())
    return float(min(1.0, 2 * tail + 1.0 / len(null)))


def null_z(observed: float, null) -> float:
    """Standardised excess of a statistic over its null sample."""
    null = np.asarray(null)
    return (observed - null.mean()) / null.std()


def benjamini_hochberg(p_values) -> np.ndarray:
    """Benjamini-Hochberg adjusted P values; missing values stay missing and do not count as tests."""
    p_values = np.asarray(p_values, float)
    adjusted = np.full(len(p_values), np.nan)
    tested = ~np.isnan(p_values)
    order = np.argsort(p_values[tested])
    n_tests = tested.sum()
    ranked = p_values[tested][order] * n_tests / (np.arange(n_tests) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    adjusted[np.flatnonzero(tested)[order]] = np.minimum(ranked, 1)
    return adjusted


def residualise(values: np.ndarray, design: np.ndarray) -> np.ndarray:
    """Residual of ``values`` (vector or matrix) after least-squares regression on the columns of ``design``."""
    return values - design @ np.linalg.lstsq(design, values, rcond=None)[0]


def spearman_columns(matrix: np.ndarray, vector: np.ndarray) -> np.ndarray:
    """Spearman correlation of every column of ``matrix`` with ``vector``."""
    ranks = np.apply_along_axis(rankdata, 0, matrix).astype(np.float32)
    ranks -= ranks.mean(0)
    vector_ranks = rankdata(vector).astype(np.float32)
    vector_ranks -= vector_ranks.mean()
    return (ranks * vector_ranks[:, None]).sum(0) / np.sqrt((ranks**2).sum(0) * (vector_ranks**2).sum())
