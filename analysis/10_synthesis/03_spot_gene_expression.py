#!/usr/bin/env python
"""Expression of selected genes in every spot of the spatial transcriptomes, for in situ maps.

Output: display_tables/visium_gene_expression.tsv.gz (per spot: total count and ln(1 + CP10k) of each gene)
"""

import anndata as ad
import numpy as np
import pandas as pd

from hcmprog.annotation import load_annotation
from hcmprog.config import input_path, param, result_path
from hcmprog.log import make_logger


def main() -> None:
    log = make_logger()
    annotation = load_annotation()
    visium = ad.read_h5ad(input_path("second_cohort.visium"))
    counts = visium.X.tocsr()
    total = np.asarray(counts.sum(1)).ravel().astype(float)
    has_ids = "ensembl_id" in visium.var
    ensembl = (visium.var["ensembl_id"] if has_ids else visium.var_names).astype(str).values
    symbols = annotation["symbol"].reindex(ensembl).values
    column = {
        gene: int(np.flatnonzero(symbols == gene)[0]) for gene in param("display.spot_genes") if (symbols == gene).any()
    }
    expression = pd.DataFrame(
        {gene: np.log1p(np.asarray(counts[:, c].todense()).ravel() / total * 1e4) for gene, c in column.items()},
        index=visium.obs_names,
    )
    expression.insert(0, "total_counts", total)
    expression.to_csv(
        result_path("display_tables", "visium_gene_expression.tsv.gz"),
        sep="\t",
        float_format="%.3f",
        index_label="spot_id",
    )
    log("spots", expression.shape, "genes", list(column))


if __name__ == "__main__":
    main()
