#!/usr/bin/env python
"""PHATE embedding of the integrated cardiomyocyte manifold, appended to the manifold table.

Requires: trajectory/cm_manifold_cells.tsv.gz (02_graph_embedding.py), harmony_pcs.npy
Output:   trajectory/cm_manifold_cells.tsv.gz (columns PHATE1, PHATE2 added)
"""

import numpy as np
import pandas as pd
import phate

from hcmprog.config import param, result_path, seed
from hcmprog.log import make_logger


def main() -> None:
    log = make_logger()
    rules = param("trajectory.phate")
    integrated = np.load(result_path("trajectory", "harmony_pcs.npy"))
    embedding = phate.PHATE(
        n_components=2,
        knn=rules["knn"],
        n_jobs=rules["n_jobs"],
        random_state=seed(),
        verbose=1,
        mds_solver="smacof",
    ).fit_transform(integrated[:, : rules["n_components_used"]])

    path = result_path("trajectory", "cm_manifold_cells.tsv.gz")
    table = pd.read_csv(path, sep="\t", index_col=0)
    assert len(table) == len(embedding)
    table["PHATE1"], table["PHATE2"] = embedding[:, 0], embedding[:, 1]
    table.to_csv(path, sep="\t", float_format="%.5g")
    log("PHATE", phate.__version__, "done")


if __name__ == "__main__":
    main()
