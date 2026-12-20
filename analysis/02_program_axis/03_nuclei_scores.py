#!/usr/bin/env python
"""Program scores of every cardiomyocyte nucleus of the discovery atlas, comparable between donors.

Within-donor scores (01_axis_structure.py) are standardised inside each donor and cannot be compared between
donors. Here every gene is standardised over all nuclei, and the score of a gene set is the mean over its members
minus the mean score of 50 random gene sets matched on chromosome and detection tenth, so that sequencing depth
does not shift the score of a donor.

Output: display_tables/cm_nuclei_scores.tsv.gz (one row per nucleus: donor, group, state, scores, embedding)
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from hcmprog.annotation import load_annotation
from hcmprog.config import input_path, param, result_path, seed
from hcmprog.genesets import HOMEOSTATIC, STRESS, STRESS_LISTED, STRESS_NEW, all_program_genes, load_programs
from hcmprog.log import make_logger
from hcmprog.matching import deciles, matched_sets
from hcmprog.nuclei import load_counts, local_indices

#: gene set -> column of the output table (the order fixes the order in which random sets are drawn)
SCORE_COLUMNS = {
    STRESS: "stress",
    STRESS_NEW: "stress_offlist",
    STRESS_LISTED: "stress_listed",
    HOMEOSTATIC: "homeostatic",
}


def main() -> None:
    log = make_logger()
    rng = np.random.default_rng(seed())
    sets, _, _, _ = load_programs()
    nuclei = load_counts(input_path(param("cohorts.discovery.counts")), load_annotation())
    total = nuclei.total
    by_gene = nuclei.counts.tocsc()

    # genes scored: detected in at least 5% of all nuclei
    detection = np.asarray((nuclei.counts > 0).mean(0)).ravel()
    scored = np.flatnonzero((detection >= param("scoring.min_detection_single_gene")) & nuclei.usable)
    local = {gene: j for j, gene in enumerate(scored)}
    decile = deciles(detection[scored])
    eligible = ~np.isin(nuclei.ensembl[scored], list(all_program_genes(sets)))
    chromosome = nuclei.chromosome[scored]

    def mean_z(columns: np.ndarray) -> np.ndarray:
        """Mean over genes of log expression standardised over all nuclei."""
        dense = by_gene[:, columns].toarray().astype(np.float32)
        expression = np.log1p(dense / total[:, None].astype(np.float32) * 1e4)
        spread = expression.std(0)
        return ((expression - expression.mean(0)) / np.where(spread > 0, spread, 1)).mean(1)

    scores = {}
    for key, column in SCORE_COLUMNS.items():
        members = local_indices(sets[key], nuclei.column, local)
        raw = mean_z(scored[members])
        random_sets = matched_sets(members, chromosome, decile, eligible, param("null_sets.display_score"), rng)
        null_mean = np.mean(np.column_stack([mean_z(scored[columns]) for columns in random_sets]), axis=1)
        scores[column] = raw - null_mean
        log(
            key,
            "members scored",
            len(members),
            "| raw score sd %.3f, excess sd %.3f, r(raw, null mean) %.3f"
            % (raw.std(), scores[column].std(), np.corrcoef(raw, null_mean)[0, 1]),
        )

    cells = pd.DataFrame(
        {
            "donor": nuclei.text("donor_id"),
            "group": nuclei.text("group"),
            "state": nuclei.text(param("cohorts.discovery.state_column")),
            "log10_umi": np.log10(total),
            **scores,
        },
        index=nuclei.obs.index,
    )
    cells["axis"] = cells["stress"] - cells["homeostatic"]
    embedding = pd.read_csv(input_path("discovery.cardiomyocyte_umap"), sep="\t", index_col=0)
    cells = cells.join(embedding[["UMAP1", "UMAP2"]])
    cells.to_csv(
        result_path("display_tables", "cm_nuclei_scores.tsv.gz"),
        sep="\t",
        float_format="%.4f",
        index_label="cell",
    )
    log("nuclei", cells.shape, "| donors", cells["donor"].nunique())


if __name__ == "__main__":
    main()
