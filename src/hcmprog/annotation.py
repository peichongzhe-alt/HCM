"""Gene annotation: chromosome, position, symbol, biotype and chromosome arm of every Ensembl gene."""

from __future__ import annotations

import gzip
import re
from pathlib import Path

import pandas as pd

from hcmprog.config import input_path

#: Autosomes and the X chromosome; genes elsewhere (Y, mitochondrial, scaffolds) are not used in gene-set statistics.
CHROMOSOMES = [str(i) for i in range(1, 23)] + ["X"]

#: Approximate midpoints of the GRCh38 centromeres in megabases; used only to split a chromosome into its two arms.
CENTROMERE_MB = {
    "1": 123.4, "2": 93.9, "3": 90.9, "4": 50.0, "5": 48.8, "6": 59.8, "7": 60.1, "8": 45.2,
    "9": 43.0, "10": 39.8, "11": 53.4, "12": 35.5, "13": 17.7, "14": 17.2, "15": 19.0, "16": 36.8,
    "17": 25.1, "18": 18.5, "19": 26.2, "20": 28.1, "21": 12.0, "22": 15.0, "X": 60.6,
}  # fmt: skip

_GENE_ID = re.compile(r'gene_id "([^"]+)"')
_GENE_NAME = re.compile(r'gene_name "([^"]+)"')
_GENE_BIOTYPE = re.compile(r'gene_biotype "([^"]+)"')


def chromosome_arm(chromosome: str, midpoint_mb: float) -> str:
    """Arm label such as ``4q``; ``other`` for sequences without a centromere position."""
    if chromosome not in CENTROMERE_MB:
        return "other"
    return f"{chromosome}{'p' if midpoint_mb < CENTROMERE_MB[chromosome] else 'q'}"


def load_annotation(gtf_path: Path | None = None) -> pd.DataFrame:
    """Gene records of an Ensembl GTF file.

    Returns a table indexed by Ensembl gene identifier with the columns ``chr``, ``start``, ``end``,
    ``symbol``, ``biotype`` and ``arm``.
    """
    gtf_path = gtf_path or input_path("reference.ensembl_gtf")
    rows = []
    with gzip.open(gtf_path, "rt") as handle:
        for line in handle:
            if line[0] == "#":
                continue
            fields = line.rstrip("\n").split("\t")
            if fields[2] != "gene":
                continue
            name = _GENE_NAME.search(fields[8])
            biotype = _GENE_BIOTYPE.search(fields[8])
            rows.append(
                (
                    _GENE_ID.search(fields[8]).group(1),
                    fields[0],
                    int(fields[3]),
                    int(fields[4]),
                    name.group(1) if name else "",
                    biotype.group(1) if biotype else "",
                )
            )
    genes = pd.DataFrame(rows, columns=["ensembl_id", "chr", "start", "end", "symbol", "biotype"])
    genes = genes.set_index("ensembl_id")
    midpoint_mb = (genes["start"] + genes["end"]) / 2e6
    genes["arm"] = [chromosome_arm(c, m) for c, m in zip(genes["chr"], midpoint_mb)]
    return genes


def symbol_to_chromosome(annotation: pd.DataFrame) -> pd.Series:
    """Chromosome of every gene symbol on chromosomes 1 to 22 and X (first record of a repeated symbol)."""
    on_chromosomes = annotation[annotation["chr"].isin(CHROMOSOMES)]
    return on_chromosomes.drop_duplicates("symbol").set_index("symbol")["chr"]


def symbol_to_ensembl(annotation: pd.DataFrame) -> pd.Series:
    """Ensembl identifier of every gene symbol on chromosomes 1 to 22 and X (first record of a repeated symbol)."""
    on_chromosomes = annotation[annotation["chr"].isin(CHROMOSOMES)].reset_index()
    return on_chromosomes.drop_duplicates("symbol").set_index("symbol")["ensembl_id"]
