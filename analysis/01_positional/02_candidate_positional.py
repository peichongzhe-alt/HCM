#!/usr/bin/env python
"""Positional candidates among the per-donor programs, and the recurrent programs obtained without them.

Every candidate program is the list of the 50 top genes of one factor of one donor. A candidate is called
positional if many of its genes lie on one chromosome, or on the gene-dense chromosomes 1, 17, 19 and 22
(Ensembl release 98). The recurrent-program clustering of Gavish et al. 2023 is then repeated on the remaining
candidates, and every cluster is matched to the recurrent program with which it shares most genes.

Outputs (positional/):
  candidate_chromosome_counts.tsv     per candidate: largest number of genes on one chromosome, positional or not
  recluster_without_positional.tsv    clusters obtained without positional candidates and the program they match
"""

from __future__ import annotations

import pandas as pd

from hcmprog.annotation import load_annotation
from hcmprog.config import input_path, param, result_path
from hcmprog.genesets import load_program_table


def chromosome_counts(top_genes: dict[str, list[str]], chromosome: dict[str, str], rules: dict) -> pd.DataFrame:
    """Largest number of genes on one chromosome and number on the gene-dense chromosomes, per candidate."""
    gene_dense = set(rules["gene_dense_chromosomes"])
    rows = []
    for program, genes in top_genes.items():
        located = [chromosome[gene] for gene in genes if gene in chromosome]
        counts = pd.Series(located).value_counts() if located else pd.Series([0])
        rows.append(
            {
                "program": program,
                "max_genes_one_chromosome": int(counts.iloc[0]),
                "genes_gene_dense_chromosomes": sum(1 for c in located if c in gene_dense),
            }
        )
    table = pd.DataFrame(rows)
    table["positional"] = (table["max_genes_one_chromosome"] >= rules["min_genes_one_chromosome"]) | (
        table["genes_gene_dense_chromosomes"] >= rules["min_genes_gene_dense"]
    )
    return table


def robust_programs(candidates: pd.DataFrame, gene_sets: dict[str, set[str]], rules: dict) -> list[str]:
    """Candidates that recur inside their donor and in another donor, without redundancy inside a donor."""
    recurring = {}
    for donor, rows in candidates.groupby("sample_key"):
        programs = rows["program"].tolist()
        if len(programs) < 2:
            continue
        kept = [
            p
            for p in programs
            if max(len(gene_sets[p] & gene_sets[q]) for q in programs if q != p) >= rules["min_overlap_within_donor"]
        ]
        if kept:
            recurring[donor] = kept
    donor_of = {p: donor for donor, programs in recurring.items() for p in programs}
    robust = []
    for donor, programs in recurring.items():
        others = [q for q in donor_of if donor_of[q] != donor]
        if not others:
            continue
        best_overlap = {p: max(len(gene_sets[p] & gene_sets[q]) for q in others) for p in programs}
        ranked = [p for p in programs if best_overlap[p] >= rules["min_overlap_between_donors"]]
        ranked.sort(key=lambda p: best_overlap[p], reverse=True)
        chosen: list[str] = []
        for p in ranked:
            if all(len(gene_sets[p] & gene_sets[c]) <= rules["max_overlap_retained"] for c in chosen):
                chosen.append(p)
        robust.extend(chosen)
    return robust


def cluster_programs(
    robust: list[str], top_genes: dict[str, list[str]], gene_sets: dict[str, set[str]], rules: dict
) -> list[tuple[list[str], set[str]]]:
    """Greedy clustering of robust programs; returns (member candidates, 50 most shared genes) per cluster."""
    min_overlap, min_partners = rules["min_overlap_cluster"], rules["min_partners"]
    n_top = param("positional.top_genes")
    remaining = list(robust)
    clusters = []
    while len(remaining) > min_partners:
        partners = {
            p: sum(1 for q in remaining if q != p and len(gene_sets[p] & gene_sets[q]) >= min_overlap)
            for p in remaining
        }
        founder = max(remaining, key=lambda p: partners[p])
        if partners[founder] <= min_partners:
            break
        members = [founder]
        gene_count = {gene: 1 for gene in top_genes[founder]}
        cluster_genes = list(top_genes[founder])
        available = [p for p in remaining if p != founder]
        while available:
            overlap = {p: len(set(cluster_genes) & gene_sets[p]) for p in available}
            best = max(available, key=lambda p: overlap[p])
            if overlap[best] < min_overlap:
                break
            members.append(best)
            for gene in top_genes[best]:
                gene_count[gene] = gene_count.get(gene, 0) + 1
            current = set(cluster_genes)
            ranked = sorted(gene_count, key=lambda g: (gene_count[g], 1 if g in current else 0), reverse=True)
            cluster_genes = ranked[:n_top]
            available.remove(best)
        clusters.append((members, set(cluster_genes)))
        remaining = [p for p in remaining if p not in set(members)]
    return clusters


def main() -> None:
    rules = param("positional")
    top = pd.read_csv(input_path("programs.candidate_top_genes"), sep="\t")
    candidates = pd.read_csv(input_path("programs.candidate_programs"), sep="\t")
    top_genes = {p: rows.sort_values("rank")["ensembl_id"].tolist() for p, rows in top.groupby("program", sort=False)}
    gene_sets = {p: set(genes) for p, genes in top_genes.items()}
    chromosome = load_annotation()["chr"].to_dict()

    counts = chromosome_counts(top_genes, chromosome, rules).merge(candidates, on="program", how="left")
    counts.to_csv(result_path("positional", "candidate_chromosome_counts.tsv"), sep="\t", index=False)
    n_report = rules["report_genes_one_chromosome"]
    print(
        f"candidates {len(counts)} | at least {n_report} of {rules['top_genes']} genes on one chromosome:",
        int((counts["max_genes_one_chromosome"] >= n_report).sum()),
        "| positional:",
        int(counts["positional"].sum()),
        "| kept:",
        int((~counts["positional"]).sum()),
    )

    kept = counts[~counts["positional"]]
    clusters = cluster_programs(
        robust_programs(kept, gene_sets, rules["recluster"]), top_genes, gene_sets, rules["recluster"]
    )
    programs = {name: set(rows["ensembl_id"]) for name, rows in load_program_table().groupby("MP")}
    rows = []
    for number, (members, genes) in enumerate(clusters, 1):
        shared = {name: len(genes & program) for name, program in programs.items()}
        match = max(shared, key=shared.get)
        rows.append(
            {
                "cluster": f"Cluster_{number}",
                "matched_program": match,
                "shared_genes": shared[match],
                "n_candidates": len(members),
            }
        )
    table = pd.DataFrame(rows)
    table.to_csv(result_path("positional", "recluster_without_positional.tsv"), sep="\t", index=False)
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()
