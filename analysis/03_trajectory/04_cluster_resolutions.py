#!/usr/bin/env python
"""Leiden clusters of the cardiomyocyte manifold at further resolutions (same neighbour graph), with a summary of
their program scores, natriuretic peptide expression, library size and composition.

The trajectory uses the clusters at resolution 1.0, which separate the homeostatic pole from intermediate groups
and from groups of nuclei that are unassigned by the state annotation or have small libraries.

Requires: trajectory/cm_manifold_cells.tsv.gz (03_phate.py), harmony_pcs.npy
Output:   trajectory/cm_manifold_cells.tsv.gz (one cluster column per resolution added)
"""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc

from hcmprog.config import param, result_path, seed

SUMMARY_COLUMNS = ["stress", "stress_offlist", "homeostatic", "natriuretic", "log10_umi", "mUMAP1", "mUMAP2"]


def main() -> None:
    rules = param("trajectory")
    path = result_path("trajectory", "cm_manifold_cells.tsv.gz")
    table = pd.read_csv(path, sep="\t", index_col=0)
    adata = ad.AnnData(np.zeros((len(table), 1), dtype=np.float32))
    adata.obs_names = table.index.astype(str)
    adata.obsm["X_harmony"] = np.load(result_path("trajectory", "harmony_pcs.npy"))
    sc.pp.neighbors(adata, n_neighbors=rules["n_neighbours"], use_rep="X_harmony", random_state=seed())

    for column, resolution in rules["further_resolutions"].items():
        sc.tl.leiden(
            adata,
            resolution=resolution,
            random_state=seed(),
            flavor="igraph",
            n_iterations=2,
            directed=False,
            key_added=column,
        )
        table[column] = adata.obs[column].astype(str).values
        clusters = table.groupby(column)
        summary = clusters[SUMMARY_COLUMNS].mean().round(3)
        summary["n"] = clusters.size()
        summary["frac_NF"] = clusters["group"].apply(lambda g: (g == param("groups.reference")).mean()).round(2)
        summary["frac_unassigned"] = (
            clusters["state"].apply(lambda s: (s == param("states.unassigned")).mean()).round(2)
        )
        summary["frac_stressed_state"] = (
            clusters["state"].apply(lambda s: (s == param("states.stressed")).mean()).round(2)
        )
        print(f"\n== resolution {resolution}: {table[column].nunique()} clusters")
        print(summary.sort_values("stress_offlist").to_string())
    table.to_csv(path, sep="\t", float_format="%.5g")


if __name__ == "__main__":
    main()
