#!/usr/bin/env python
"""Do the programs contain genes whose rare variants cause cardiomyopathy, or genes prioritised at common-variant loci?

Rare variants: ClinGen gene-disease validity table. Gene sets are taken from the table by rule:

  cardiomyopathy, definitive or strong   disease name contains "cardiomyopath" or "cardiac and skeletal myopathy"
  cardiomyopathy, plus moderate          the same with the classification Moderate added
  skeletal myopathy, definitive/strong   curated by the congenital myopathies panel, gene not in the first set

Common variants: the genes prioritised by the largest genome-wide association study of hypertrophic cardiomyopathy.

The number of program members in a set is compared with 10,000 random gene sets matched on chromosome and tenth of
cardiomyocyte expression (universe: genes with a cardiomyocyte mean and a chromosome); a hypergeometric P among
expressed genes is given for reference.

Requires: program_axis/discovery_gene_association.tsv (02_program_axis/01_axis_structure.py)
Outputs (curated_genes/): reference_gene_sets.tsv, clingen_rows_of_program_members.tsv, overlap_tests.tsv
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

from hcmprog.annotation import load_annotation, symbol_to_chromosome
from hcmprog.config import input_path, param, resource_path, result_path, seed
from hcmprog.genesets import HOMEOSTATIC, STRESS, all_program_genes, load_programs
from hcmprog.log import wide_console
from hcmprog.matching import deciles, matched_sets
from hcmprog.spatial import CARDIOMYOCYTE

CLINGEN_COLUMNS = [
    "gene",
    "hgnc",
    "disease",
    "mondo",
    "moi",
    "sop",
    "classification",
    "report",
    "date",
    "gcep",
]
CLINGEN_HEADER_ROWS = 4


def load_clingen() -> pd.DataFrame:
    """The gene-disease validity table as downloaded (header block and separator rows removed)."""
    table = pd.read_csv(input_path("genetics.clingen_validity"), skiprows=CLINGEN_HEADER_ROWS)
    table = table[~table.iloc[:, 0].astype(str).str.startswith("+")]
    table.columns = CLINGEN_COLUMNS
    return table


def reference_sets(clingen: pd.DataFrame) -> dict[str, set[str]]:
    rules = param("curated_genes")
    is_cardiomyopathy = clingen["disease"].str.contains(rules["cardiomyopathy_pattern"], case=False, regex=True)
    strong = clingen["classification"].isin(rules["strong_classifications"])
    at_least_moderate = clingen["classification"].isin(rules["strong_classifications"] + ["Moderate"])
    myopathy_panel = clingen["gcep"].astype(str).str.contains(rules["myopathy_panel"])
    sets = {
        "cardiomyopathy, definitive or strong": set(clingen[is_cardiomyopathy & strong]["gene"]),
        "cardiomyopathy, plus moderate": set(clingen[is_cardiomyopathy & at_least_moderate]["gene"]),
    }
    sets["skeletal myopathy, definitive or strong"] = (
        set(clingen[myopathy_panel & strong]["gene"]) - sets["cardiomyopathy, definitive or strong"]
    )
    prioritised = pd.read_csv(resource_path("gwas_prioritised_genes.tsv"), sep="\t")
    sets["common-variant prioritised (Tadros 2025)"] = set(prioritised["symbol"])
    return sets


def main() -> None:
    rng = np.random.default_rng(seed())
    rules = param("curated_genes")
    annotation = load_annotation()
    sets, symbol, _, _ = load_programs()
    symbol_of = annotation["symbol"].to_dict()

    def to_symbol(gene: str) -> str:
        return symbol_of.get(gene, symbol.get(gene, gene))

    clingen = load_clingen()
    references = reference_sets(clingen)
    listing = pd.DataFrame([(name, gene) for name, genes in references.items() for gene in sorted(genes)])
    listing.columns = ["set", "gene"]
    listing.to_csv(result_path("curated_genes", "reference_gene_sets.tsv"), sep="\t", index=False)
    member_symbols = {to_symbol(gene) for name in (STRESS, HOMEOSTATIC) for gene in sets[name]}
    of_members = clingen[clingen["gene"].isin(member_symbols)]
    of_members = of_members[["gene", "disease", "moi", "classification", "date", "gcep"]]
    of_members.sort_values(["gene", "disease"]).to_csv(
        result_path("curated_genes", "clingen_rows_of_program_members.tsv"), sep="\t", index=False
    )
    for name, genes in references.items():
        print(f"{name}: {len(genes)} genes")

    # universe: genes with a mean cardiomyocyte expression and a chromosome
    columns = ["group", "symbol", "mean_lnCP10k", "detection"]
    expression = pd.read_csv(input_path("discovery.lineage_expression"), sep="\t", usecols=columns)
    cardiomyocyte = (
        expression[expression["group"] == CARDIOMYOCYTE]
        .groupby("symbol")
        .agg(expr=("mean_lnCP10k", "mean"), det=("detection", "mean"))
    )
    chromosome_of = symbol_to_chromosome(annotation)
    universe = cardiomyocyte.index[cardiomyocyte.index.isin(chromosome_of.index)]
    genes = np.array(universe)
    chromosome = chromosome_of.reindex(universe).values
    decile = deciles(cardiomyocyte.loc[universe, "expr"].values)
    row_of = {gene: i for i, gene in enumerate(genes)}
    eligible = ~np.isin(genes, list({to_symbol(gene) for gene in all_program_genes(sets)}))
    expressed = cardiomyocyte.loc[universe, "det"].values >= rules["min_detection"]

    # gene sets tested: the programs, and the non-program genes that follow either score
    association = pd.read_csv(result_path("program_axis", "discovery_gene_association.tsv"), sep="\t")
    outside = association[~association["in_any_program"]]
    n_top = rules["n_associated_genes"]
    tested = {name: [to_symbol(gene) for gene in sets[name]] for name in rules["programs"]}
    tested["MP5_associated_100"] = list(outside.sort_values("r_MP5_other", ascending=False)["symbol"].head(n_top))
    tested["MP4_associated_100"] = list(outside.sort_values("r_MP4", ascending=False)["symbol"].head(n_top))

    rows = []
    for name, symbols in tested.items():
        members = np.array([row_of[gene] for gene in symbols if gene in row_of])
        random_sets = matched_sets(members, chromosome, decile, eligible, param("null_sets.curated_overlap"), rng)
        for reference, reference_genes in references.items():
            in_reference = np.isin(genes, list(reference_genes))
            overlap = int(in_reference[members].sum())
            null = np.array([in_reference[columns].sum() for columns in random_sets])
            n_expressed = int(expressed.sum())
            n_reference = int((in_reference & expressed).sum())
            n_members = int(expressed[members].sum())
            n_both = int((in_reference & expressed)[members].sum())
            rows.append(
                {
                    "program": name,
                    "n_members": len(symbols),
                    "n_in_universe": len(members),
                    "reference_set": reference,
                    "n_reference_in_universe": int(in_reference.sum()),
                    "overlap": overlap,
                    "genes": ";".join(sorted(genes[members][in_reference[members]])),
                    "null_mean": null.mean(),
                    "p_matched": float((1 + (null >= overlap).sum()) / (len(null) + 1.0)),
                    "hypergeom_p": float(hypergeom.sf(n_both - 1, n_expressed, n_reference, n_members)),
                    "expressed_universe": n_expressed,
                }
            )
    tests = pd.DataFrame(rows)
    tests.to_csv(result_path("curated_genes", "overlap_tests.tsv"), sep="\t", index=False, float_format="%.5g")
    wide_console()
    shown = [
        "program",
        "reference_set",
        "n_in_universe",
        "overlap",
        "null_mean",
        "p_matched",
        "hypergeom_p",
        "genes",
    ]
    print(tests[shown].round(4).to_string(index=False))
    print("[done]")


if __name__ == "__main__":
    main()
