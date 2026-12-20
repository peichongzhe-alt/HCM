#!/usr/bin/env python
"""Tables of the genetic association panels.

  magma_genes_annotated.tsv     gene-based association with hypertrophic cardiomyopathy (MAGMA output, gene positions
                                on GRCh37) with gene symbol (NCBI Gene), program membership and the Bonferroni
                                threshold over the genes tested
  flnc_region_variants.tsv.gz   variants of the harmonised summary statistics (GRCh38) around the locus shown

Outputs: gwas/
"""

from __future__ import annotations

import gzip

import pandas as pd

from hcmprog.annotation import load_annotation
from hcmprog.config import input_path, param, result_path
from hcmprog.genesets import load_programs, member_class
from hcmprog.log import wide_console

MAGMA_COLUMNS = {
    "GENE": "entrez_id",
    "Symbol": "symbol",
    "CHR": "chr",
    "START": "start",
    "STOP": "stop",
    "ZSTAT": "z",
    "P": "p",
    "NSNPS": "n_snps",
}
OUTPUT_COLUMNS = ["entrez_id", "symbol", "ensembl_id", "chr", "start", "stop", "pos", "n_snps", "z", "p"]
SUMMARY_FIELDS = [
    "chromosome",
    "base_pair_location",
    "rsid",
    "effect_allele",
    "other_allele",
    "effect_allele_frequency",
    "beta",
    "standard_error",
    "p_value",
]
VARIANT_COLUMNS = ["chr", "pos_grch38", "rsid", "effect_allele", "other_allele", "effect_allele_frequency"]
VARIANT_COLUMNS += ["beta", "standard_error", "p"]


def gene_level_table() -> pd.DataFrame:
    """MAGMA gene statistics with symbol, Ensembl identifier and member class."""
    annotation = load_annotation()
    sets, symbol, _, _ = load_programs()
    magma = pd.read_csv(input_path("genetics.magma_genes"), sep=r"\s+")
    ncbi = pd.read_csv(input_path("reference.ncbi_gene_info"), sep="\t", usecols=["GeneID", "Symbol", "dbXrefs"])
    ncbi["ensembl_id"] = ncbi["dbXrefs"].str.extract(r"Ensembl:(ENSG\d+)")
    magma = magma.merge(ncbi[["GeneID", "Symbol", "ensembl_id"]], left_on="GENE", right_on="GeneID", how="left")
    class_of = member_class(sets)
    class_of_symbol = {symbol.get(g, annotation["symbol"].get(g, g)): c for g, c in class_of.items()}
    magma["member_class"] = [
        class_of.get(gene, class_of_symbol.get(name, "")) for gene, name in zip(magma["ensembl_id"], magma["Symbol"])
    ]
    magma["pos"] = ((magma["START"] + magma["STOP"]) // 2).astype(int)
    magma["bonferroni"] = magma["P"] < 0.05 / len(magma)
    return magma.rename(columns=MAGMA_COLUMNS)[OUTPUT_COLUMNS + ["bonferroni", "member_class"]]


def locus_variants() -> pd.DataFrame:
    """Variants within the flanks of the locus, read line by line from the harmonised summary statistics."""
    locus = param("gwas.locus")
    chromosome = str(locus["chromosome"])
    low, high = locus["start"] - locus["flank"], locus["end"] + locus["flank"]
    rows = []
    with gzip.open(input_path("genetics.gwas_summary"), "rt") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        field = [header.index(name) for name in SUMMARY_FIELDS]
        for line in handle:
            if not line.startswith(chromosome + "\t"):
                continue
            values = line.rstrip("\n").split("\t")
            try:
                position = int(values[field[1]])
            except ValueError:
                continue
            if low <= position <= high:
                rows.append((int(chromosome), position, *(values[i] for i in field[2:])))
    variants = pd.DataFrame(rows, columns=VARIANT_COLUMNS)
    for column in ("effect_allele_frequency", "beta", "standard_error", "p"):
        variants[column] = pd.to_numeric(variants[column], errors="coerce")
    return variants.dropna(subset=["p"]).sort_values("pos_grch38")


def main() -> None:
    wide_console()
    genes = gene_level_table()
    genes.to_csv(result_path("gwas", "magma_genes_annotated.tsv"), sep="\t", index=False, float_format="%.6g")
    members = genes[genes.member_class != ""].sort_values("p")
    print(
        "genes tested", len(genes), "| Bonferroni threshold %.3g" % (0.05 / len(genes)),
        "| beyond the threshold", int(genes.bonferroni.sum()), "| members tested", len(members),
    )  # fmt: skip
    print(members[["symbol", "member_class", "chr", "n_snps", "z", "p", "bonferroni"]].head(15).to_string(index=False))

    variants = locus_variants()
    variants.to_csv(result_path("gwas", "flnc_region_variants.tsv.gz"), sep="\t", index=False)
    print("variants at the locus", len(variants), "| P < 5e-8:", int((variants.p < 5e-8).sum()))


if __name__ == "__main__":
    main()
