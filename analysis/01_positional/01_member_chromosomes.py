#!/usr/bin/env python
"""Chromosome and cytogenetic band of every member of the eight recurrent programs.

A program whose members share a chromosome describes position, not regulation. Members are looked up in the
NCBI Gene table of Homo sapiens by their Ensembl cross-reference and, failing that, by gene symbol; clone-named
transcripts that the table does not hold stay without a chromosome.

Output: positional/member_chromosomes.tsv
"""

import pandas as pd

from hcmprog.config import input_path, result_path
from hcmprog.genesets import load_program_table

NCBI_COLUMNS = ["Symbol", "dbXrefs", "chromosome", "map_location"]
ENSEMBL_XREF = r"Ensembl:(ENSG\d+)"


def load_ncbi_genes() -> pd.DataFrame:
    genes = pd.read_csv(input_path("reference.ncbi_gene_info"), sep="\t", dtype=str, usecols=NCBI_COLUMNS)
    genes["ensembl_id"] = genes["dbXrefs"].str.extract(ENSEMBL_XREF)
    return genes


def main() -> None:
    members = load_program_table().astype({"rank": str})
    ncbi = load_ncbi_genes()
    # an Ensembl gene listed by two NCBI records takes the later one
    by_ensembl = ncbi.dropna(subset=["ensembl_id"]).drop_duplicates("ensembl_id", keep="last")
    by_ensembl = by_ensembl.set_index("ensembl_id")
    by_symbol = ncbi.drop_duplicates("Symbol", keep="last").set_index("Symbol")

    table = members[["MP", "rank", "symbol"]].copy()
    for column, source in (("chromosome", "chromosome"), ("band", "map_location")):
        from_ensembl = members["ensembl_id"].map(by_ensembl[source])
        from_symbol = members["symbol"].map(by_symbol[source])
        table[column] = from_ensembl.fillna(from_symbol).fillna("NA")
    table.to_csv(result_path("positional", "member_chromosomes.tsv"), sep="\t", index=False)

    mapped = table[table["chromosome"] != "NA"]
    largest = mapped.groupby("MP")["chromosome"].agg(
        lambda c: f"chr{c.value_counts().index[0]}: {c.value_counts().iloc[0]}"
    )
    print("members without a chromosome:", int((table["chromosome"] == "NA").sum()), "of", len(table))
    print("largest group of members on one chromosome, per program:")
    print(largest.to_string())


if __name__ == "__main__":
    main()
