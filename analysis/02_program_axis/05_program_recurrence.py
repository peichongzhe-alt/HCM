#!/usr/bin/env python
"""Tables of the discovery figure, read from the output of the per-donor factorisation (nothing is re-computed).

  robust_program_annotation.tsv   robust per-donor programs: recurrent program, donor group, order of the clustering,
                                  share of the 50 genes on the most frequent chromosome
  member_by_donor_recurrence.tsv  for the two programs of the paper: which donor's program carries which member,
                                  and at which weight rank

Outputs: program_tables/
"""

import numpy as np
import pandas as pd

from hcmprog.annotation import load_annotation
from hcmprog.config import input_path, result_path
from hcmprog.genesets import HOMEOSTATIC, STRESS, load_programs


def modal_share(chromosomes: pd.Series) -> float:
    """Share of the genes of a program on its most frequent chromosome."""
    return chromosomes.value_counts().iloc[0] / len(chromosomes) if chromosomes.notna().any() else np.nan


def modal_chromosome(chromosomes: pd.Series) -> str:
    return chromosomes.value_counts().index[0] if chromosomes.notna().any() else "NA"


def main() -> None:
    annotation = load_annotation()
    sets, symbol, markers, _ = load_programs()
    top = pd.read_csv(input_path("programs.candidate_top_genes"), sep="\t")
    candidates = pd.read_csv(input_path("programs.candidate_programs"), sep="\t")
    membership = pd.read_csv(input_path("programs.membership"), sep="\t")
    order = pd.read_csv(input_path("programs.plot_order"), sep="\t")

    top["chr"] = top["ensembl_id"].map(annotation["chr"])
    by_program = top.groupby("program")["chr"]
    share = by_program.agg(modal_share).rename("modal_chromosome_share")
    modal = by_program.agg(modal_chromosome).rename("modal_chromosome")
    robust = order.merge(candidates[["program", "sample_key", "group", "K"]], on="program", how="left")
    robust = robust.merge(membership[["program", "MP"]], on="program", how="left")
    robust = robust.join(share, on="program").join(modal, on="program")
    robust.to_csv(
        result_path("program_tables", "robust_program_annotation.tsv"),
        sep="\t",
        index=False,
        float_format="%.3f",
    )
    summary = robust.groupby("MP", dropna=False).agg(
        n=("program", "size"), donors=("sample_key", "nunique"), share=("modal_chromosome_share", "median")
    )
    print(summary.round(2).to_string())

    tables = []
    for program in (STRESS, HOMEOSTATIC):
        of_program = membership[membership.MP == program]
        hits = top[top.program.isin(of_program.program)].merge(
            of_program[["program", "sample_key", "group"]], on="program"
        )
        hits = hits[hits.ensembl_id.isin(sets[program])]
        # a donor can carry the gene in several of its programs: the best weight rank counts
        best = hits.sort_values("rank").groupby(["ensembl_id", "sample_key"]).first().reset_index()
        best["MP"] = program
        best["mp_rank"] = best["ensembl_id"].map({gene: i + 1 for i, gene in enumerate(sets[program])})
        best["on_marker_list"] = best["ensembl_id"].isin(markers)
        best["symbol"] = best["ensembl_id"].map(lambda gene: symbol.get(gene, annotation["symbol"].get(gene, gene)))
        columns = ["MP", "ensembl_id", "symbol", "mp_rank", "on_marker_list", "sample_key", "group", "rank"]
        tables.append(best[columns + ["nmf_basis_score"]])
        donors = of_program[["sample_key", "group"]].drop_duplicates()
        print(
            program,
            "donors with a member program:",
            len(donors),
            dict(donors.group.value_counts()),
            "| member x donor hits:",
            len(best),
        )
    pd.concat(tables).to_csv(
        result_path("program_tables", "member_by_donor_recurrence.tsv"),
        sep="\t",
        index=False,
        float_format="%.4f",
    )


if __name__ == "__main__":
    main()
