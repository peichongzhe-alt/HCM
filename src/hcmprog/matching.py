"""Random gene sets matched to a gene set on chromosome and expression.

Genes of one chromosome co-vary in single nuclei, and highly expressed genes shift together between samples.
Every gene-set statistic of the study is therefore compared with random sets in which each member is replaced
by a gene outside all programs that lies on the same chromosome and in the same tenth of expression.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

#: A member needs at least this many candidate genes; otherwise neighbouring tenths are added.
MIN_CANDIDATES = 8


def deciles(values) -> np.ndarray:
    """Tenth (0 to 9) of every value; ties may merge tenths."""
    return pd.qcut(values, 10, labels=False, duplicates="drop").astype(float)


def matched_sets(
    members: np.ndarray,
    chromosome: np.ndarray,
    decile: np.ndarray,
    eligible: np.ndarray,
    n_sets: int,
    rng: np.random.Generator,
    same_chromosome: bool = True,
) -> list[np.ndarray]:
    """Draw ``n_sets`` random index sets matched to ``members``.

    Parameters
    ----------
    members          indices of the member genes
    chromosome       chromosome of every gene
    decile           tenth of expression (or detection) of every gene
    eligible         genes that may be drawn (outside all programs)
    same_chromosome  draw the replacement from the chromosome of the member

    Every member is replaced by an eligible gene of its tenth. If fewer than ``MIN_CANDIDATES`` genes qualify,
    the window of tenths is widened step by step. Duplicates inside a set are removed, so a set can be slightly
    smaller than the gene set it is matched to.
    """
    n_deciles = int(np.nanmax(decile)) + 1
    columns = []
    for member in members:
        pool = (eligible & (chromosome == chromosome[member])) if same_chromosome else eligible
        candidates = np.flatnonzero(pool & (decile == decile[member]))
        width = 1
        while len(candidates) < MIN_CANDIDATES and width < n_deciles:
            candidates = np.flatnonzero(pool & (np.abs(decile - decile[member]) <= width))
            width += 1
        if len(candidates) == 0:
            continue
        columns.append(rng.choice(candidates, n_sets))
    return [np.unique(row) for row in np.column_stack(columns)]
