#!/usr/bin/env python
"""Transcription-factor motifs around the members of the programs, from DNA sequence alone.

Regulons inferred from co-expression inherit the positional co-variation of single nuclei; here no expression
value enters the enrichment. The genome-wide rankings of every gene for every motif (cisTarget, hg38, motif
collection v10) are read, and the recovery of a gene set at the top of each ranking is scored as in Aibar et al.
2017:

    rank cut-off c = round(0.05 x number of genes) - 1
    AUC = area under the recovery curve up to c, divided by (c + 1) x set size
    NES = (AUC - mean over motifs) / s.d. over motifs

Calibration: 300 random gene sets in which every member is replaced by a non-program gene of the same chromosome
and the same tenth of cardiomyocyte expression. Per motif an empirical P (share of random sets with an NES at least
as high); per gene set the share of random sets whose highest NES reaches the observed highest NES.

Requires: program_axis/discovery_gene_association.tsv (02_program_axis/01_axis_structure.py)
Outputs (regulation/): cistarget_top_motifs.tsv, cistarget_coverage.tsv
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pyarrow.feather as feather

from hcmprog.annotation import load_annotation, symbol_to_chromosome
from hcmprog.config import input_path, param, result_path, seed
from hcmprog.genesets import all_program_genes, load_programs
from hcmprog.log import make_logger, wide_console
from hcmprog.matching import deciles, matched_sets

CARDIOMYOCYTE = "CM"  # label of cardiomyocytes in the lineage expression table


def recovery(rankings: np.ndarray, columns: np.ndarray, cutoff: int):
    """NES and AUC of a gene set for every motif, and the ranks of its genes (motifs x genes)."""
    ranks = rankings[:, columns].astype(np.int64)
    n = len(columns)
    ordered = np.sort(ranks, axis=1)
    below = ordered < cutoff
    next_rank = np.concatenate([ordered[:, 1:], np.full((rankings.shape[0], 1), cutoff)], axis=1)
    width = np.where(below, np.minimum(next_rank, cutoff) - np.minimum(ordered, cutoff), 0)
    auc = (width * np.arange(1, n + 1)[None, :]).sum(1) / float((cutoff + 1) * n)
    return (auc - auc.mean()) / auc.std(), auc, ranks


def motif_factors(annotation_path) -> dict[str, pd.Series]:
    """Factors annotated to every motif: directly, by orthology, and by motif similarity."""
    table = pd.read_csv(annotation_path, sep="\t")
    table.columns = [column.lstrip("#") for column in table.columns]
    exact = table.motif_similarity_qvalue == 0

    def names(rows: pd.DataFrame) -> pd.Series:
        return rows.groupby("motif_id").gene_name.agg(lambda v: ";".join(sorted(set(v))))

    return {
        "factors_direct": names(table[exact & (table.orthologous_identity == 1)]),
        "factors_orthology": names(table[exact & (table.orthologous_identity < 1)]),
        "factors_similarity": names(table[table.motif_similarity_qvalue > 0]),
    }


def tested_sets(annotation, rules) -> tuple[dict[str, list[str]], set[str]]:
    """Gene sets as symbols (programs and the non-program genes that follow a score), and all program symbols."""
    sets, symbol, _, _ = load_programs()
    symbol_of = annotation["symbol"].to_dict()

    def to_symbol(gene: str) -> str:
        return symbol_of.get(gene, symbol.get(gene, gene))

    tested = {name: [to_symbol(gene) for gene in sets[name]] for name in rules["gene_sets"]}
    association = pd.read_csv(result_path("program_axis", "discovery_gene_association.tsv"), sep="\t")
    outside = association[~association["in_any_program"]]
    n_top = rules["n_associated_genes"]
    tested["MP5_associated_100"] = list(outside.sort_values("r_MP5_other", ascending=False)["symbol"].head(n_top))
    tested["MP4_associated_100"] = list(outside.sort_values("r_MP4", ascending=False)["symbol"].head(n_top))
    return tested, {to_symbol(gene) for gene in all_program_genes(sets)}


def main() -> None:
    log = make_logger()
    rng = np.random.default_rng(seed())
    rules, n_sets = param("motifs"), param("null_sets.motifs")
    annotation = load_annotation()
    gene_sets, program_symbols = tested_sets(annotation, rules)

    # matching variables: chromosome and mean cardiomyocyte expression over donors
    expression = pd.read_csv(
        input_path("discovery.lineage_expression"), sep="\t", usecols=["group", "symbol", "mean_lnCP10k"]
    )
    cm_expression = expression[expression["group"] == CARDIOMYOCYTE].groupby("symbol")["mean_lnCP10k"].mean()
    chromosome_of = symbol_to_chromosome(annotation)
    factors = motif_factors(input_path("priors.cistarget_motif_annotation"))

    motif_rows, coverage_rows = [], []
    for region, key in rules["regions"].items():
        table = feather.read_table(input_path(key)).to_pandas()
        id_column = [c for c in table.columns if not pd.api.types.is_numeric_dtype(table[c])][0]
        motifs = table[id_column].to_numpy()
        rankings = table.drop(columns=id_column)
        genes = rankings.columns.to_numpy()
        rankings = rankings.to_numpy()
        del table
        cutoff = int(round(rules["auc_fraction"] * len(genes))) - 1
        column = {gene: i for i, gene in enumerate(genes)}

        # universe for matching: genes of the rankings with cardiomyocyte expression and a chromosome
        gene_expression = cm_expression.reindex(genes).values
        gene_chromosome = chromosome_of.reindex(genes).fillna("NA").astype(str).values
        universe = np.flatnonzero(np.isfinite(gene_expression) & (gene_chromosome != "NA"))
        position = {gene: j for j, gene in enumerate(genes[universe])}
        decile = deciles(gene_expression[universe])
        eligible = ~np.isin(genes[universe], list(program_symbols))
        chromosome = gene_chromosome[universe]
        log(
            region,
            "motifs",
            len(motifs),
            "genes",
            len(genes),
            "cut-off",
            cutoff,
            "matching universe",
            len(universe),
        )

        for name, symbols in gene_sets.items():
            ranked = [gene for gene in symbols if gene in column]
            matched = [gene for gene in ranked if gene in position]
            coverage_rows.append(
                {
                    "region": region,
                    "gene_set": name,
                    "genes": len(symbols),
                    "in_rankings": len(ranked),
                    "in_matching_universe": len(matched),
                    "missing": ";".join(gene for gene in symbols if gene not in column),
                }
            )
            if len(matched) < rules["min_genes"]:
                continue
            nes, auc, ranks = recovery(rankings, np.array([column[gene] for gene in matched]), cutoff)
            members = np.array([position[gene] for gene in matched])
            random_sets = matched_sets(members, chromosome, decile, eligible, n_sets, rng)
            null_nes = np.vstack([recovery(rankings, universe[columns], cutoff)[0] for columns in random_sets])
            p_motif = (1 + (null_nes >= nes[None, :]).sum(0)) / (n_sets + 1.0)
            p_highest = float((1 + (null_nes.max(1) >= nes.max()).sum()) / (n_sets + 1.0))
            for rank, m in enumerate(np.argsort(-nes)[: rules["n_top_motifs"]], 1):
                recovered = np.array(matched)[ranks[m] < cutoff]
                motif_rows.append(
                    {
                        "region": region,
                        "gene_set": name,
                        "n_genes": len(matched),
                        "rank": rank,
                        "motif": motifs[m],
                        "NES": float(nes[m]),
                        "AUC": float(auc[m]),
                        "p_matched": float(p_motif[m]),
                        "null_NES_mean": float(null_nes[:, m].mean()),
                        "null_NES_q95": float(np.quantile(null_nes[:, m], 0.95)),
                        **{kind: names.get(motifs[m], "") for kind, names in factors.items()},
                        "n_recovered": int(len(recovered)),
                        "recovered": ";".join(sorted(recovered)),
                        "p_highest_NES_of_set": p_highest,
                        "null_highest_NES_mean": float(null_nes.max(1).mean()),
                    }
                )
            log(
                region,
                name,
                "genes",
                len(matched),
                "| highest NES %.2f (random sets: mean of highest %.2f, P %.3f)"
                % (nes.max(), null_nes.max(1).mean(), p_highest),
            )
        del rankings

    top_motifs, coverage = pd.DataFrame(motif_rows), pd.DataFrame(coverage_rows)
    top_motifs.to_csv(result_path("regulation", "cistarget_top_motifs.tsv"), sep="\t", index=False, float_format="%.5g")
    coverage.to_csv(result_path("regulation", "cistarget_coverage.tsv"), sep="\t", index=False)
    wide_console()
    print(coverage[["region", "gene_set", "genes", "in_rankings", "in_matching_universe"]].to_string(index=False))
    log("[done]")


if __name__ == "__main__":
    main()
