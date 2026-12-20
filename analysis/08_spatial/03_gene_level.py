#!/usr/bin/env python
"""Spatial behaviour of individual cardiomyocyte-restricted genes (same residual expression as 01_program_scores.py).

For every gene: the mean residual expression in myocardial spots at most one spot spacing from a fibroblast-rich
spot minus the mean at four or more spacings, and the spatial autocorrelation over the six neighbours; means over
the sections in which the gene is detected in at least 5% of the spots (at least four sections).

Output: spatial/gene_spatial.tsv
"""

import numpy as np
import pandas as pd

from hcmprog.annotation import load_annotation
from hcmprog.config import param, result_path
from hcmprog.genesets import HOMEOSTATIC, STRESS_LISTED, STRESS_NEW, all_program_genes, load_programs
from hcmprog.log import make_logger, wide_console
from hcmprog.spatial import (
    cardiomyocyte_restricted,
    distance_to_rich_spots,
    hex_neighbours,
    lineage_expression,
    load_sections,
    neighbour_pairs,
    restricted_residuals,
)


def gene_class(genes: pd.Series, sets: dict) -> np.ndarray:
    """Class of a gene for display: member of either program, of another program, or of none."""
    program_genes = all_program_genes(sets)
    return np.where(
        genes.isin(sets[STRESS_LISTED]),
        "stress_listed",
        np.where(
            genes.isin(sets[STRESS_NEW]),
            "stress_new",
            np.where(
                genes.isin(sets[HOMEOSTATIC]),
                "homeostatic",
                np.where(genes.isin(program_genes), "other program", "cardiomyocyte-restricted, no program"),
            ),
        ),
    )


def main() -> None:
    log = make_logger()
    rules = param("spatial")
    annotation = load_annotation()
    sets, symbol, _, _ = load_programs()
    restricted, _, _ = cardiomyocyte_restricted(*lineage_expression())

    sections, ensembl = load_sections()
    per_gene: dict[str, list[tuple[float, float]]] = {}
    for section in sections:
        kept, residuals, _ = restricted_residuals(section, ensembl, restricted)
        position = section.array_position
        distance = distance_to_rich_spots(position, section.abundance("FB"))
        near = section.is_myocardium & (distance <= rules["near_distance"])
        far = section.is_myocardium & (distance >= rules["far_distance"])
        first, second = neighbour_pairs(hex_neighbours(position))
        gradient = residuals[near].mean(0) - residuals[far].mean(0)
        moran = (residuals[first] * residuals[second]).mean(0)
        for j, gene in enumerate(ensembl[kept]):
            per_gene.setdefault(gene, []).append((gradient[j], moran[j]))
        log(section.name, "genes", len(kept), "near", int(near.sum()), "far", int(far.sum()))

    table = pd.DataFrame(
        [
            {
                "ensembl_id": gene,
                "n_sections": len(values),
                "gradient_to_fibroblast_rich": float(np.mean([g for g, _ in values])),
                "sections_positive_gradient": int(sum(g > 0 for g, _ in values)),
                "moran": float(np.mean([m for _, m in values])),
            }
            for gene, values in per_gene.items()
        ]
    )
    table["symbol"] = [symbol.get(gene, annotation["symbol"].get(gene, gene)) for gene in table.ensembl_id]
    table["gene_class"] = gene_class(table.ensembl_id, sets)
    table = table[table.n_sections >= rules["min_sections_gene_level"]]
    table.to_csv(result_path("spatial", "gene_spatial.tsv"), sep="\t", index=False, float_format="%.5f")

    wide_console()
    background = table[table.gene_class == "cardiomyocyte-restricted, no program"]
    threshold = background.gradient_to_fibroblast_rich.quantile(0.95)
    print(
        f"\ngenes {len(table)}; background {len(background)}; "
        f"95th percentile of the background gradient {threshold:+.3f}"
    )
    for name in ("stress_new", "stress_listed", "homeostatic"):
        rows = table[table.gene_class == name]
        above = (rows.gradient_to_fibroblast_rich > threshold).sum()
        print(f"{name}: genes {len(rows)}; mean gradient {rows.gradient_to_fibroblast_rich.mean():+.3f}; above {above}")
    log("[done]")


if __name__ == "__main__":
    main()
