#!/usr/bin/env python
"""Do the members of a program co-vary inside a donor more than comparable genes do?

For each of the eight recurrent programs and every donor of the discovery atlas, the mean pairwise correlation
of the members (depth-adjusted residual expression of the donor's cardiomyocyte nuclei) is compared with two
kinds of random gene sets:

  chr+expr    every member replaced by a non-program gene of the same chromosome and detection tenth
  expr only   every member replaced by a non-program gene of the same detection tenth, any chromosome

A program that is a set of neighbouring genes exceeds the second kind of random set but not the first.

Output: positional/member_covariation.tsv
"""

import numpy as np
import pandas as pd

from hcmprog.annotation import load_annotation
from hcmprog.config import input_path, param, result_path, seed
from hcmprog.genesets import load_program_table
from hcmprog.log import make_logger, wide_console
from hcmprog.matching import deciles, matched_sets
from hcmprog.nuclei import cap_nuclei, load_counts
from hcmprog.scoring import mean_pairwise_r, residual_z

NULL_KINDS = (("chr+expr", True), ("expr only", False))


def main() -> None:
    log = make_logger()
    rng = np.random.default_rng(seed())
    n_sets = param("null_sets.covariation")
    min_members = param("positional.covariation_min_members")
    min_nuclei = param("scoring.min_nuclei.discovery")

    programs = {name: set(rows["ensembl_id"]) for name, rows in load_program_table().groupby("MP")}
    program_genes = set().union(*programs.values())
    nuclei = load_counts(input_path("discovery.cardiomyocyte_counts"), load_annotation())
    in_any_program = np.isin(nuclei.ensembl, list(program_genes))
    donors, groups = nuclei.text("donor_id"), nuclei.text("group")
    log("matrix", nuclei.counts.shape)

    rows = []
    for donor in pd.unique(donors):
        donor_nuclei = np.flatnonzero(donors == donor)
        if len(donor_nuclei) < min_nuclei:
            continue
        chosen = cap_nuclei(donor_nuclei, rng)
        kept, residuals, detection = residual_z(nuclei.counts[chosen], nuclei.total[chosen], nuclei.usable)
        chromosome = nuclei.chromosome[kept]
        decile = deciles(detection[kept])
        eligible = ~in_any_program[kept]
        for name, genes in sorted(programs.items()):
            members = np.flatnonzero(np.isin(nuclei.ensembl[kept], list(genes)))
            if len(members) < min_members:
                continue
            observed = mean_pairwise_r(residuals, members)
            for kind, same_chromosome in NULL_KINDS:
                random_sets = matched_sets(members, chromosome, decile, eligible, n_sets, rng, same_chromosome)
                null = np.array([mean_pairwise_r(residuals, columns) for columns in random_sets])
                rows.append(
                    {
                        "donor": donor,
                        "group": groups[chosen[0]],
                        "MP": name,
                        "null": kind,
                        "n_members": len(members),
                        "obs": observed,
                        "null_mean": float(null.mean()),
                        "null_q95": float(np.quantile(null, 0.95)),
                        "frac_null_ge_obs": float((null >= observed).mean()),
                    }
                )
        log(donor, groups[chosen[0]], len(chosen), "genes", len(kept))

    table = pd.DataFrame(rows)
    table.to_csv(result_path("positional", "member_covariation.tsv"), sep="\t", index=False, float_format="%.5f")

    wide_console()
    summary = table.groupby(["MP", "null"]).agg(
        donors=("donor", "size"),
        obs=("obs", "median"),
        null_mean=("null_mean", "median"),
        null_q95=("null_q95", "median"),
        donors_beyond_q95=("frac_null_ge_obs", lambda v: int((v < 0.05).sum())),
    )
    print("\nmean pairwise correlation of the members, median over donors")
    print(summary.round(4).to_string())
    log("[done]")


if __name__ == "__main__":
    main()
