#!/usr/bin/env python
"""Gene-level statistics of every system side by side, for displays that rank or label genes.

  gene_table_all_systems.tsv.gz   every gene followed in the discovery atlas: association with the program scores
                                  (both cohorts), shift in the main state, pooled tissue estimate and the moderated t
                                  of every perturbation contrast (mouse genes through their best orthologue)
  clingen_reference_sets.tsv      the curated disease gene sets, next to the table they are ranked against

Requires: program_axis/, disease_shift/, perturbation/, curated_genes/
Outputs:  display_tables/
"""

import numpy as np
import pandas as pd

from hcmprog.annotation import load_annotation, symbol_to_ensembl
from hcmprog.config import result_path
from hcmprog.log import make_logger

MAIN_STATE_ANALYSIS = "discovery pseudobulk, vCM1 nuclei, unadjusted"


def read(key: str, name: str) -> pd.DataFrame:
    return pd.read_csv(result_path(key, name), sep="\t")


def perturbation_t(annotation: pd.DataFrame) -> pd.DataFrame:
    """Human genes x contrasts: moderated t (organoid genes by symbol, mouse genes by orthologue)."""
    effects = read("perturbation", "effects.tsv.gz")
    orthologues = read("perturbation", "orthologues.tsv").sort_values("support_n", ascending=False)
    mouse_to_human = orthologues.drop_duplicates("mouse").set_index("mouse")["human_ensembl"]
    is_human = effects["contrast"].str.startswith("organoid")
    effects["human_ensembl"] = np.where(
        is_human, effects["symbol"].map(symbol_to_ensembl(annotation)), effects["symbol"].map(mouse_to_human)
    )
    best = effects.dropna(subset=["human_ensembl"]).sort_values("P.Value")
    best = best.drop_duplicates(["contrast", "human_ensembl"])
    wide = best.pivot(index="human_ensembl", columns="contrast", values="t")
    wide.columns = ["t_" + contrast for contrast in wide.columns]
    return wide


def main() -> None:
    log = make_logger()
    annotation = load_annotation()
    discovery = read("program_axis", "discovery_gene_association.tsv").drop_duplicates("ensembl_id")
    discovery = discovery.set_index("ensembl_id")
    second = read("program_axis", "liu_gene_association.tsv").drop_duplicates("ensembl_id").set_index("ensembl_id")
    pooled = read("disease_shift", "tissue_meta_gene_level.tsv.gz").set_index("ensembl_id")
    gene_level = read("disease_shift", "gene_level_all.tsv.gz")
    in_main_state = (gene_level.analysis == MAIN_STATE_ANALYSIS) & (gene_level.contrast == "HCM_vs_NF")
    main_state_t = gene_level[in_main_state].set_index("ensembl_id")["t"]

    genes = pd.DataFrame(
        {
            "symbol": annotation["symbol"].reindex(discovery.index),
            "r_stress_offlist": discovery["r_MP5_other"],
            "r_stress": discovery["r_MP5"],
            "r_homeostatic": discovery["r_MP4"],
            "frac_donors_pos_stress": discovery["frac_pos_MP5"],
            "r_stress_offlist_second_cohort": second["r_MP5_other"].reindex(discovery.index),
            "in_any_program": discovery["in_any_program"],
            "is_stress_member": discovery["is_MP5"],
            "is_homeostatic_member": discovery["is_MP4"],
            "t_within_state_HCM": main_state_t.reindex(discovery.index),
            "z_tissue_pooled": pooled["z"].reindex(discovery.index),
        }
    )
    genes = genes.join(perturbation_t(annotation), how="left")
    genes.to_csv(
        result_path("display_tables", "gene_table_all_systems.tsv.gz"),
        sep="\t",
        float_format="%.4f",
        index_label="ensembl_id",
    )
    log("genes", genes.shape)

    reference_sets = read("curated_genes", "reference_gene_sets.tsv")
    reference_sets.to_csv(result_path("display_tables", "clingen_reference_sets.tsv"), sep="\t", index=False)


if __name__ == "__main__":
    main()
