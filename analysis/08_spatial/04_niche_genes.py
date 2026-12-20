#!/usr/bin/env python
"""Cells and genes of the niche around stress-high myocardium (spatial transcriptomes, eight sections).

  neighbourhood_by_score_bin.tsv          per section: mean abundance of every lineage in the six neighbours (and in
                                          the spot itself) of myocardial spots, in 20 equal-sized bins of the program
                                          score of the spot
  gene_score_association_in_situ.tsv.gz   every gene detected in at least 5% of the spots: Spearman correlation, over
                                          myocardial spots, between the program score and (same spot) the expression
                                          of the gene adjusted for depth and cardiomyocyte abundance, and (ring) its
                                          mean expression in the six neighbours adjusted for depth; mean over sections,
                                          number of sections with a positive value, percentile among non-program genes
  receptor_ligand_in_situ.tsv             the rows of the ligand and receptor genes of the communication analysis

Requires: spatial/spot_scores.tsv.gz (01_program_scores.py),
          communication/incoming_lr_high_vs_low.tsv (07_communication/03_cellchat_summary.R)
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from hcmprog.annotation import load_annotation
from hcmprog.config import param, result_path
from hcmprog.genesets import all_program_genes, load_programs
from hcmprog.log import make_logger, wide_console
from hcmprog.spatial import depth_design, hex_neighbours, load_sections, log_expression
from hcmprog.stats import residualise, spearman_columns

SCORE = "MP5"  # column of the spot table: score of the mechano-stress program


def gene_names(complex_name) -> list[str]:
    """Gene symbols of a ligand or receptor, which may be a complex written with underscores."""
    return [gene for gene in str(complex_name).replace("_", " ").split() if gene and gene != "nan"]


def direction_in_nuclei(pairs: pd.DataFrame) -> dict[str, list[float]]:
    """Receptor gene -> signs of the difference (top minus bottom third) of the significant pairs it takes part in."""
    signs: dict[str, list[float]] = {}
    for _, pair in pairs.iterrows():
        for gene in gene_names(pair["receptor"]):
            signs.setdefault(gene, []).append(np.sign(pair["median_delta"]))
    return signs


def describe_direction(gene: str, signs: dict[str, list[float]]) -> str:
    if gene not in signs:
        return ""
    if abs(np.mean(signs[gene])) != 1:
        return "mixed"
    return "higher" if np.mean(signs[gene]) > 0 else "lower"


def main() -> None:
    log = make_logger()
    rules = param("spatial")
    n_bins = rules["n_score_bins"]
    annotation = load_annotation()
    sets, symbol, _, _ = load_programs()
    pairs = pd.read_csv(result_path("communication", "incoming_lr_high_vs_low.tsv"), sep="\t")
    significant = pairs[pairs["q_signed_rank"] < 0.05]
    receptors = sorted({gene for name in pairs["receptor"] for gene in gene_names(name)})
    ligands = sorted({gene for name in pairs["ligand"] for gene in gene_names(name)})
    significant_receptors = sorted({gene for name in significant["receptor"] for gene in gene_names(name)})
    log("pairs", len(pairs), "| receptor genes", len(receptors), "| ligand genes", len(ligands))

    sections, ensembl = load_sections()
    symbols = np.array([symbol.get(gene, annotation["symbol"].get(gene, gene)) for gene in ensembl])
    scores = pd.read_csv(result_path("spatial", "spot_scores.tsv.gz"), sep="\t").set_index("spot_id")
    gene_rows, bin_rows = [], []
    for section in sections:
        kept = np.flatnonzero(section.detection >= rules["min_detection"])
        expression = log_expression(section, kept)
        design = depth_design(section, with_cardiomyocyte_abundance=True)
        same_spot = residualise(expression, design)  # depth and cardiomyocyte abundance removed
        depth_only = residualise(expression, design[:, :2])  # neighbourhood view: depth removed
        neighbours = hex_neighbours(section.array_position)
        score = scores[SCORE].reindex(section.spots.index).values
        enough_neighbours = np.array([len(n) >= rules["min_neighbours"] for n in neighbours])
        used = np.flatnonzero(section.is_myocardium & np.isfinite(score) & enough_neighbours)
        ring = np.vstack([depth_only[neighbours[i]].mean(0) for i in used])
        r_same, r_ring = spearman_columns(same_spot[used], score[used]), spearman_columns(ring, score[used])
        for j, column in enumerate(kept):
            gene_rows.append(
                (
                    section.name,
                    ensembl[column],
                    symbols[column],
                    float(section.detection[column]),
                    float(r_same[j]),
                    float(r_ring[j]),
                )
            )

        # composition of the ring and of the spot itself along the score
        score_bin = np.floor(rankdata(score[used], method="ordinal") / (len(used) + 1) * n_bins).astype(int)
        for lineage in rules["niche_lineages"] + ["Mural"]:
            abundance = section.abundance(lineage)
            ring_abundance = np.array([abundance[neighbours[i]].mean() for i in used])
            for k in range(n_bins):
                in_bin = score_bin == k
                bin_rows.append(
                    {
                        "section": section.name,
                        "patient": section.patient,
                        "cell_type": lineage,
                        "bin": k + 1,
                        "n_spots": int(in_bin.sum()),
                        "score": float(score[used][in_bin].mean()),
                        "ring_abundance": float(ring_abundance[in_bin].mean()),
                        "spot_abundance": float(abundance[used][in_bin].mean()),
                    }
                )
        log(section.name, "spots", len(used), "genes", len(kept))

    columns = ["section", "ensembl_id", "symbol", "detection", "r_same_spot", "r_ring"]
    per_section = pd.DataFrame(gene_rows, columns=columns)
    genes = per_section.groupby(["ensembl_id", "symbol"]).agg(
        n_sections=("section", "nunique"),
        detection=("detection", "mean"),
        r_same_spot=("r_same_spot", "mean"),
        same_positive=("r_same_spot", lambda r: int((r > 0).sum())),
        r_ring=("r_ring", "mean"),
        ring_positive=("r_ring", lambda r: int((r > 0).sum())),
    )
    genes = genes.reset_index()
    genes = genes[genes.n_sections >= rules["min_sections_niche"]].copy()
    genes["program_gene"] = genes.ensembl_id.isin(all_program_genes(sets))
    background = genes[~genes.program_gene]
    genes["pct_same_spot"] = [float((background.r_same_spot < r).mean()) for r in genes.r_same_spot]
    genes["pct_ring"] = [float((background.r_ring < r).mean()) for r in genes.r_ring]
    is_receptor, is_ligand = genes.symbol.isin(receptors), genes.symbol.isin(ligands)
    genes["role"] = np.where(
        is_receptor & is_ligand,
        "both",
        np.where(is_receptor, "receptor", np.where(is_ligand, "ligand", "background")),
    )
    genes["receptor_of_significant_pair"] = genes.symbol.isin(significant_receptors)
    signs = direction_in_nuclei(significant)
    genes["nuclei_direction"] = [describe_direction(gene, signs) for gene in genes.symbol]

    def write(table: pd.DataFrame, name: str) -> None:
        table.to_csv(result_path("spatial", name), sep="\t", index=False, float_format="%.5f")

    write(genes, "gene_score_association_in_situ.tsv.gz")
    write(genes[genes.role != "background"].sort_values("r_same_spot"), "receptor_ligand_in_situ.tsv")
    write(pd.DataFrame(bin_rows), "neighbourhood_by_score_bin.tsv")

    wide_console()
    shown = ["symbol", "detection", "r_ring", "ring_positive", "n_sections", "pct_ring"]
    ligand_rows = genes[genes.role.isin(["ligand", "both"])].sort_values("r_ring")
    print("\nligand genes, neighbourhood view: extremes")
    print(pd.concat([ligand_rows.head(8), ligand_rows.tail(8)])[shown].round(3).to_string(index=False))
    log("done")


if __name__ == "__main__":
    main()
