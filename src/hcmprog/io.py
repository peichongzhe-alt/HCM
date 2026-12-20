"""Exchange of sparse matrices between the Python and the R steps.

A matrix is written as three flat binary files next to each other: ``<prefix>_i.bin`` and ``<prefix>_j.bin`` hold the
zero-based row and column indices of the non-zero entries (32-bit integers), ``<prefix>_x.bin`` their values (32-bit
floats). ``R/sparse_io.R`` reads them back.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import scipy.sparse as sp


def write_triplets(matrix: sp.spmatrix, prefix: Path) -> int:
    """Write a sparse matrix as binary triplets; returns the number of non-zero entries."""
    entries = matrix.tocoo()
    entries.row.astype(np.int32).tofile(f"{prefix}_i.bin")
    entries.col.astype(np.int32).tofile(f"{prefix}_j.bin")
    entries.data.astype(np.float32).tofile(f"{prefix}_x.bin")
    return int(entries.nnz)


def log_cp10k(counts: sp.spmatrix, total: np.ndarray) -> sp.csr_matrix:
    """Counts scaled to 10,000 per nucleus (``total`` over all genes) and log-transformed, kept sparse."""
    scaled = (sp.diags(1e4 / total) @ counts).tocsr()
    scaled.data = np.log1p(scaled.data)
    return scaled
