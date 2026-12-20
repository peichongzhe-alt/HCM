#!/usr/bin/env python
"""Neighbour graph and embeddings of the Harmony-integrated cardiomyocyte manifold.

Graph of 30 nearest neighbours on the integrated components, then UMAP, diffusion map, Leiden clustering and PAGA.

Requires: trajectory/cm_manifold_stage1.tsv.gz, harmony_pcs.npy (01_manifold.py)
Outputs (trajectory/): cm_manifold_cells.tsv.gz, paga_connectivities.tsv, knn_graph.npz
"""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc

from hcmprog.config import param, result_path, seed
from hcmprog.log import make_logger


def manifold_object(cells: pd.Index, integrated: np.ndarray) -> ad.AnnData:
    """An object that carries only the integrated components and the graph of nearest neighbours built on them."""
    adata = ad.AnnData(np.zeros((len(cells), 1), dtype=np.float32))
    adata.obs_names = cells.astype(str)
    adata.obsm["X_harmony"] = integrated
    sc.pp.neighbors(adata, n_neighbors=param("trajectory.n_neighbours"), use_rep="X_harmony", random_state=seed())
    return adata


def main() -> None:
    log = make_logger()
    rules = param("trajectory")
    table = pd.read_csv(result_path("trajectory", "cm_manifold_stage1.tsv.gz"), sep="\t", index_col=0)
    integrated = np.load(result_path("trajectory", "harmony_pcs.npy"))
    assert len(table) == integrated.shape[0]

    adata = manifold_object(table.index, integrated)
    log("graph")
    sc.tl.umap(adata, min_dist=rules["umap_min_dist"], random_state=seed())
    log("UMAP")
    n_diffusion = rules["n_diffusion_components"]
    sc.tl.diffmap(adata, n_comps=n_diffusion + 1)
    log("diffusion map")
    sc.tl.leiden(
        adata,
        resolution=rules["leiden_resolution"],
        random_state=seed(),
        flavor="igraph",
        n_iterations=2,
        directed=False,
    )
    sc.tl.paga(adata, groups="leiden")
    log("Leiden", adata.obs["leiden"].nunique(), "clusters; PAGA")

    table["leiden"] = adata.obs["leiden"].astype(str).values
    table["mUMAP1"], table["mUMAP2"] = adata.obsm["X_umap"][:, 0], adata.obsm["X_umap"][:, 1]
    for k in range(1, n_diffusion + 1):  # the first diffusion component is constant
        table[f"DC{k}"] = adata.obsm["X_diffmap"][:, k]
    table.to_csv(result_path("trajectory", "cm_manifold_cells.tsv.gz"), sep="\t", float_format="%.5g")

    clusters = adata.obs["leiden"].cat.categories
    connectivities = pd.DataFrame(adata.uns["paga"]["connectivities"].toarray(), index=clusters, columns=clusters)
    connectivities.to_csv(result_path("trajectory", "paga_connectivities.tsv"), sep="\t")
    graph = adata.obsp["connectivities"].tocoo()
    np.savez_compressed(
        result_path("trajectory", "knn_graph.npz"),
        i=graph.row.astype(np.int32),
        j=graph.col.astype(np.int32),
        w=graph.data.astype(np.float32),
    )
    print(table.groupby("leiden")[["stress", "homeostatic", "natriuretic"]].mean().round(3))
    print(pd.crosstab(table["leiden"], table["group"]))
    log("done")


if __name__ == "__main__":
    main()
