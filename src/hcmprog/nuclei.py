"""Count matrices of single nuclei and the per-donor subsample used for within-donor statistics."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from hcmprog.annotation import CHROMOSOMES
from hcmprog.config import param


@dataclass
class NucleiCounts:
    """Raw counts of a set of nuclei with the gene annotation aligned to the columns."""

    counts: sp.csr_matrix  # nuclei x genes
    obs: pd.DataFrame  # one row per nucleus
    ensembl: np.ndarray  # Ensembl identifier of every column
    chromosome: np.ndarray  # chromosome of every column ("nan" if not annotated)
    usable: np.ndarray  # column lies on chromosomes 1 to 22 or X
    total: np.ndarray  # total count of every nucleus
    column: dict[str, int]  # Ensembl identifier -> column index

    @property
    def cells(self) -> np.ndarray:
        return self.obs.index.astype(str).values

    def text(self, column: str) -> np.ndarray:
        """A column of the nucleus table as strings."""
        return self.obs[column].astype(str).values


def load_counts(path: Path, annotation: pd.DataFrame) -> NucleiCounts:
    """Read an ``.h5ad`` file of raw counts whose ``var`` table has the column ``ensembl_id``."""
    adata = ad.read_h5ad(path)
    counts = adata.X.tocsr()
    ensembl = adata.var["ensembl_id"].astype(str).values
    chromosome = annotation["chr"].reindex(ensembl).astype(str).values
    return NucleiCounts(
        counts=counts,
        obs=adata.obs,
        ensembl=ensembl,
        chromosome=chromosome,
        usable=np.isin(chromosome, CHROMOSOMES),
        total=np.asarray(counts.sum(1)).ravel().astype(float),
        column={gene: i for i, gene in enumerate(ensembl)},
    )


def cap_nuclei(indices: np.ndarray, rng: np.random.Generator, max_nuclei: int | None = None) -> np.ndarray:
    """At most ``max_nuclei`` of the given nuclei, drawn at random and returned in ascending order.

    The generator is used only when the cap is exceeded, so the stream of random numbers of a step depends on the
    donors that are larger than the cap and on nothing else.
    """
    if max_nuclei is None:
        max_nuclei = param("scoring.max_nuclei_per_donor")
    if len(indices) > max_nuclei:
        return np.sort(rng.choice(indices, max_nuclei, replace=False))
    return indices


def local_indices(genes, column: dict[str, int], local: dict[int, int]) -> np.ndarray:
    """Positions, among the genes kept for a donor, of those ``genes`` that are present.

    ``column`` maps an Ensembl identifier to its column in the full matrix and ``local`` maps that column to its
    position among the kept genes.
    """
    return np.array([local[column[gene]] for gene in genes if gene in column and column[gene] in local])
