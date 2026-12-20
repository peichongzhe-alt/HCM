#!/usr/bin/env python
"""Supplementary Tables 1 to 11: one workbook, one sheet per part of a table.

Display only. Every sheet is a copy of a result table, of a source-data table of a figure, or of a table shipped
with the repository. Identifiers in cell values and column names are replaced by the names used in the paper, and
the written workbook is read back cell by cell before it replaces an earlier one.

Requires: every analysis step, and the source data of Supplementary Figures 5 and 8
Outputs (tables/): Supplementary_Tables_1_to_11.xlsx, SUPPLEMENTARY_TABLES_INDEX.tsv
"""

from __future__ import annotations

import sys

import pandas as pd

from hcmprog.config import input_path, param, resource_path, result_dir, result_path
from hcmprog.genesets import HOMEOSTATIC, STRESS, load_markers
from hcmprog.workbook import clean_sheets, write_checked

WORKBOOK = "Supplementary_Tables_1_to_11.xlsx"
SPATIAL_SHEETS = {
    "7a sections": "section_summary.tsv",
    "7b patients": "patient_summary.tsv",
    "7c distance profile": "distance_to_fibroblast_rich.tsv",
    "7d neighbourhood regression": "neighbourhood_association.tsv",
    "7e niche composition": "neighbourhood_by_score_bin.tsv",
    "7f genes near fibroblasts": "gene_spatial.tsv",
    "7g ligands and receptors": "receptor_ligand_in_situ.tsv",
    "7h genes of the niche": "gene_score_association_in_situ.tsv.gz",
}


def read(key: str, name: str, **options) -> pd.DataFrame:
    return pd.read_csv(result_path(key, name), sep="\t", **options)


def figure_source(panel: str) -> pd.DataFrame:
    """Source data of a supplementary figure panel, written when the figure is drawn."""
    path = result_dir("figures_supplementary", create=False) / "source_data" / f"{panel}.tsv"
    if not path.exists():
        raise SystemExit(f"{path.name} is missing: draw the supplementary figures before building the tables")
    return pd.read_csv(path, sep="\t")


def program_sheets() -> dict[str, pd.DataFrame]:
    members = read("positional", "member_chromosomes.tsv", dtype=str).rename(columns={"MP": "program"})
    markers = load_markers()[["symbol", "ensembl_id", "sources"]]
    members["published_marker"] = members["symbol"].isin(set(markers["symbol"]))
    return {
        "2a program members": members,
        "2b published markers": markers,
        "2c reclustering": read("positional", "recluster_without_positional.tsv"),
    }


def trajectory_sheets() -> dict[str, pd.DataFrame]:
    # clusters are numbered as in Supplementary Fig. 3: along the main path first, then the clusters not used
    clusters = read("trajectory", "lineage_cluster_qc.tsv")
    lineages = read("trajectory", "slingshot_lineages.tsv")
    path = [int(cluster) for cluster in lineages.query("main == True")["path"].iloc[0].split(">")]
    unused = clusters[~clusters["used"]].sort_values(["unassigned_enriched", "cluster"], ascending=[False, True])
    number = {cluster: i + 1 for i, cluster in enumerate(path + unused["cluster"].tolist())}
    clusters.insert(0, "cluster_number_in_Supplementary_Fig_3", clusters["cluster"].map(number))
    clusters = clusters.sort_values("cluster_number_in_Supplementary_Fig_3").drop(columns="cluster")
    return {
        "3a clusters": clusters,
        "3b pseudotime association": read("trajectory", "tradeseq_association.tsv"),
        "3c donor-level trends": read("trajectory", "pseudotime_gene_donor_trend.tsv.gz"),
        "3d group difference along path": read("trajectory", "tradeseq_condition_test.tsv"),
        "3e neighbourhood abundance": read("trajectory", "milo_da.tsv"),
        "3f donor pseudotime": read("trajectory", "pseudotime_donor_median.tsv"),
        "3g score decomposition": read("program_tables", "kitagawa_decomposition.tsv"),
        "3h nuclei by state and class": read("program_tables", "flow_cardiomyocyte_group_state_class.tsv"),
    }


def tissue_sheets(evidence: pd.DataFrame) -> dict[str, pd.DataFrame]:
    pooled = read("disease_shift", "tissue_meta_gene_level.tsv.gz")
    member_names = evidence[["ensembl_id", "symbol", "program"]].drop_duplicates("ensembl_id")
    pooled_members = pooled[pooled["ensembl_id"].isin(set(evidence["ensembl_id"]))]
    return {
        "4a gene-set tests": read("disease_shift", "geneset_tests.tsv"),
        "4b pooled tissue, members": pooled_members.merge(member_names, on="ensembl_id", suffixes=("", "_member")),
        "4c pooled tissue, gene sets": read("disease_shift", "tissue_pooled_set_tests.tsv"),
        "4d donor effect sizes": read("disease_shift", "group_effects.tsv"),
        "4e pressure overload": read("pressure_overload", "geneset_tests.tsv"),
        "4f load marker": read("load_marker", "correlations.tsv"),
    }


def regulator_sheets() -> dict[str, pd.DataFrame]:
    motifs = read("regulation", "cistarget_top_motifs.tsv")
    return {
        "5a curated target sets": read("regulation", "collectri_activity_summary.tsv"),
        "5b pathway footprints": read("regulation", "progeny_activity_summary.tsv"),
        "5c factor ranking": figure_source("SupplementaryFigure5a"),
        "5d targets along pseudotime": read("trajectory", "pseudotime_regulon_trend.tsv"),
        "5e motifs": motifs[motifs["rank"] <= param("supplementary_tables.n_top_motifs")],
    }


def genetics_sheets() -> dict[str, pd.DataFrame]:
    variants = read("gwas", "flnc_region_variants.tsv.gz")
    significant = variants[variants["p"] < param("supplementary_tables.genome_wide_p")]
    return {
        "8a gene-based association": read("gwas", "magma_genes_annotated.tsv"),
        "8b FLNC locus variants": significant.sort_values("p"),
        "8c curated gene sets": read("curated_genes", "reference_gene_sets.tsv"),
        "8d overlaps": read("curated_genes", "overlap_tests.tsv"),
        "8e ranking enrichment": figure_source("SupplementaryFigure8b"),
    }


def perturbation_sheets() -> dict[str, pd.DataFrame]:
    samples = pd.concat(
        [
            read("perturbation", "samples_knockin_mavacamten.tsv").assign(series="24-week mouse cohort"),
            read("perturbation", "samples_organoid.tsv").assign(series="organoids"),
        ]
    )
    deletion = pd.read_csv(input_path("in_silico_deletion.program_summary"), sep="\t")
    deletion = deletion[deletion["program"].isin([STRESS, HOMEOSTATIC])]
    deletion = deletion.drop(columns=[name for name in ("family", "wording") if name in deletion.columns])
    return {
        "9a gene sets by contrast": read("perturbation", "program_effects.tsv"),
        "9b members by contrast": read("perturbation", "member_effects.tsv"),
        "9c samples": samples,
        "9d CRISPR by guide class": read("perturbation", "perturbseq_nucleus_level.tsv"),
        "9e in silico deletion": deletion,
    }


def all_sheets() -> dict[str, pd.DataFrame]:
    evidence = read("member_evidence", "member_evidence.tsv")
    datasets = pd.read_csv(resource_path("datasets.tsv"), sep="\t", dtype=str)
    sheets = {"1 data sets": datasets.drop(columns=["register_id", "cohort_key"])}
    sheets.update(program_sheets())
    sheets.update(trajectory_sheets())
    sheets.update(tissue_sheets(evidence))
    sheets.update(regulator_sheets())
    sheets["6a pathways"] = read("communication", "incoming_pathway_total_high_vs_low.tsv")
    sheets["6b pathways by sender"] = read("communication", "incoming_pathway_high_vs_low.tsv")
    sheets["6c ligand-receptor pairs"] = read("communication", "incoming_lr_high_vs_low.tsv")
    sheets.update({name: read("spatial", file) for name, file in SPATIAL_SHEETS.items()})
    sheets["7i multi-view importances"] = read("spatial_multiview", "importances.tsv")
    sheets.update(genetics_sheets())
    sheets.update(perturbation_sheets())
    sheets["10 member evidence"] = evidence
    sheets["11a ligand inference"] = read("ligand_activity", "ligand_summary.tsv")
    sheets["11b spatial profiling"] = read("spatial", "geomx_grade_association.tsv")
    return sheets


def main() -> int:
    sheets, problems = clean_sheets(all_sheets())
    for name, left in problems.items():
        print("identifiers left after renaming |", name, "|", left[:12])
    if problems:
        print(f"{len(problems)} sheet(s) with identifiers that have no public name yet; nothing written")
        return 1
    workbook = result_path("tables", WORKBOOK)
    left = write_checked(sheets, workbook)
    for name, cells in left.items():
        print("identifiers left in the workbook |", name, "|", cells[:8])
    if left:
        print("the workbook was NOT replaced")
        return 1
    index = [{"sheet": name, "rows": table.shape[0], "columns": table.shape[1]} for name, table in sheets.items()]
    pd.DataFrame(index).to_csv(result_path("tables", "SUPPLEMENTARY_TABLES_INDEX.tsv"), sep="\t", index=False)
    for row in index:
        print(f"{row['sheet']}: {row['rows']} rows x {row['columns']} columns")
    print("sheets:", len(sheets), "->", workbook.name, "| read back: no identifiers")
    return 0


if __name__ == "__main__":
    sys.exit(main())
