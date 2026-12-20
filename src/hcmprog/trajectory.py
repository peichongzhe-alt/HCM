"""Nuclei of the main lineage of the cardiomyocyte manifold, with pseudotime."""

from __future__ import annotations

import numpy as np
import pandas as pd

from hcmprog.config import param, result_path


def load_path_nuclei() -> pd.DataFrame:
    """Manifold table restricted to the nuclei of the main lineage, with their pseudotime and pseudotime bin."""
    cells = pd.read_csv(result_path("trajectory", "cm_manifold_cells.tsv.gz"), sep="\t", index_col=0)
    pseudotime = pd.read_csv(result_path("trajectory", "slingshot_pseudotime.tsv.gz"), sep="\t", index_col=0)
    cells = cells.join(pseudotime[["pseudotime", "weight_main", "cluster_merged"]])
    on_path = cells[cells["pseudotime"].notna()].copy()
    n_bins = param("trajectory.trends.n_bins")
    on_path["bin"] = np.minimum((on_path["pseudotime"].values * n_bins).astype(int), n_bins - 1)
    return on_path
