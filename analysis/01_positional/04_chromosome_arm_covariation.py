#!/usr/bin/env python
"""Genes of one chromosome rise and fall together in single nuclei, in every cell type.

For every donor and cell type the depth-adjusted residual expression is averaged over the genes of each
chromosome arm, and the arm scores are correlated across the nuclei of the donor. Correlations are averaged over
donors on the Fisher z scale. Two arms of one chromosome correlate; arms of different chromosomes do not.

In the same nuclei the members of the positional program on chromosome 4 are compared with random sets of
non-member genes drawn from chromosome 4 and from the other chromosomes (matched on detection tenth).

Outputs (positional/):
  arm_correlation_<cell type>.tsv            arm x arm correlation, mean over donors
  positional_program_covariation.tsv         per donor: members against random sets inside and outside chromosome 4
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from hcmprog.annotation import CHROMOSOMES, load_annotation
from hcmprog.config import input_path, param, result_path, seed
from hcmprog.genesets import load_program_table
from hcmprog.log import make_logger
from hcmprog.nuclei import NucleiCounts, cap_nuclei, load_counts
from hcmprog.scoring import mean_pairwise_r, residual_z

#: (input, column of the nucleus table that holds the cell type; None for a matrix of cardiomyocytes only)
ATLASES = (("discovery.cardiomyocyte_counts", None), ("discovery.stromal_counts", "coarse"))
CARDIOMYOCYTE = "CM"


def arm_order(arms: np.ndarray) -> list[str]:
    """Arm labels in genome order (1p, 1q, 2p, ...)."""
    present = {arm for arm in arms if arm != "other"}
    return sorted(present, key=lambda arm: (CHROMOSOMES.index(arm[:-1]), arm[-1]))


def arm_correlation(residuals: np.ndarray, arms: np.ndarray, names: list[str], min_genes: int):
    """Correlation between the arm scores of the nuclei; returns (indices of the arms present, matrix)."""
    scores = {}
    for arm in names:
        columns = np.flatnonzero(arms == arm)
        if len(columns) >= min_genes:
            scores[arm] = residuals[:, columns].mean(1)
    present = [arm for arm in names if arm in scores]
    matrix = np.corrcoef(np.column_stack([scores[arm] for arm in present]), rowvar=False)
    return [names.index(arm) for arm in present], matrix


def random_set_covariation(residuals, members, detection, on_chromosome, in_any_program, n_sets, rng):
    """Mean pairwise correlation of random non-member sets drawn inside and outside one chromosome.

    Every random set holds as many genes per detection tenth as the members do.
    """
    decile = pd.qcut(detection, 10, labels=False, duplicates="drop")
    per_decile = pd.Series(decile[members]).value_counts().to_dict()
    inside = {d: np.flatnonzero((decile == d) & on_chromosome & ~in_any_program) for d in per_decile}
    outside = {d: np.flatnonzero((decile == d) & ~on_chromosome & ~in_any_program) for d in per_decile}
    null_inside, null_outside = [], []
    for _ in range(n_sets):
        try:
            drawn = [rng.choice(inside[d], m, replace=len(inside[d]) < m) for d, m in per_decile.items()]
            null_inside.append(mean_pairwise_r(residuals, np.unique(np.concatenate(drawn))))
        except ValueError:  # a tenth without any non-member gene on the chromosome
            pass
        drawn = [rng.choice(outside[d], m, replace=False) for d, m in per_decile.items()]
        null_outside.append(mean_pairwise_r(residuals, np.concatenate(drawn)))
    return null_inside, null_outside


def analyse_atlas(nuclei: NucleiCounts, cell_types: np.ndarray, arms: np.ndarray, rules: dict, log):
    """Arm correlations per cell type and the per-donor test of the positional program."""
    rng = np.random.default_rng(seed())
    programs = load_program_table()
    members_of_program = set(programs.loc[programs["MP"] == rules["reference_program"], "ensembl_id"])
    in_any_program = np.isin(nuclei.ensembl, list(programs["ensembl_id"]))
    is_member = np.isin(nuclei.ensembl, list(members_of_program))
    donors, groups = nuclei.text("donor_id"), nuclei.text("group" if "group" in nuclei.obs else "disease")
    names = arm_order(arms)
    correlations, donor_rows = {}, []
    for cell_type in sorted(pd.unique(cell_types)):
        z_sum = np.zeros((len(names), len(names)))
        z_n = np.zeros((len(names), len(names)))
        for donor in sorted(pd.unique(donors[cell_types == cell_type])):
            donor_nuclei = np.flatnonzero((cell_types == cell_type) & (donors == donor))
            if len(donor_nuclei) < param("scoring.min_nuclei.discovery"):
                continue
            chosen = cap_nuclei(donor_nuclei, rng)
            kept, residuals, detection = residual_z(nuclei.counts[chosen], nuclei.total[chosen], nuclei.usable)
            present, matrix = arm_correlation(residuals, arms[kept], names, rules["arm_min_genes"])
            z_sum[np.ix_(present, present)] += np.arctanh(np.clip(matrix, -0.999999, 0.999999))
            z_n[np.ix_(present, present)] += 1

            on_chromosome = nuclei.chromosome[kept] == rules["reference_chromosome"]
            members = np.flatnonzero(is_member[kept])
            non_members = np.flatnonzero(on_chromosome & ~is_member[kept])
            row = {"celltype": cell_type, "donor": donor, "group": groups[chosen[0]], "n_nuclei": len(chosen)}
            row.update(n_genes=len(kept), n_members=len(members))
            if len(members) >= rules["covariation_min_members"] and len(non_members) >= rules["arm_min_genes"]:
                null_inside, null_outside = random_set_covariation(
                    residuals,
                    members,
                    detection[kept],
                    on_chromosome,
                    in_any_program[kept],
                    param("null_sets.covariation"),
                    rng,
                )
                member_score, non_member_score = residuals[:, members].mean(1), residuals[:, non_members].mean(1)
                row.update(
                    r_members_vs_chromosome_nonmembers=float(np.corrcoef(member_score, non_member_score)[0, 1]),
                    rbar_members=float(mean_pairwise_r(residuals, members)),
                    rbar_chromosome_nonmembers=float(mean_pairwise_r(residuals, non_members)),
                    null_same_chromosome_mean=float(np.mean(null_inside)) if null_inside else np.nan,
                    null_same_chromosome_q95=float(np.quantile(null_inside, 0.95)) if null_inside else np.nan,
                    null_other_chromosomes_mean=float(np.mean(null_outside)),
                    null_other_chromosomes_q95=float(np.quantile(null_outside, 0.95)),
                )
            donor_rows.append(row)
            log(cell_type, donor, row["group"], "nuclei", len(chosen), "genes", len(kept))
        with np.errstate(invalid="ignore", divide="ignore"):
            correlations[cell_type] = pd.DataFrame(np.tanh(z_sum / z_n), index=names, columns=names)
    return correlations, donor_rows


def main() -> None:
    log = make_logger()
    rules = param("positional")
    annotation = load_annotation()
    donor_rows = []
    for key, cell_type_column in ATLASES:
        nuclei = load_counts(input_path(key), annotation)
        arms = annotation["arm"].reindex(nuclei.ensembl).fillna("other").values
        if cell_type_column is None:
            cell_types = np.full(len(nuclei.obs), CARDIOMYOCYTE)
        else:
            cell_types = nuclei.text(cell_type_column)
        log("matrix", key, nuclei.counts.shape, dict(pd.Series(cell_types).value_counts()))
        correlations, rows = analyse_atlas(nuclei, cell_types, arms, rules, log)
        donor_rows += rows
        for cell_type, matrix in correlations.items():
            path = result_path("positional", f"arm_correlation_{cell_type}.tsv")
            matrix.to_csv(path, sep="\t", float_format="%.4f")
    pd.DataFrame(donor_rows).to_csv(
        result_path("positional", "positional_program_covariation.tsv"),
        sep="\t",
        index=False,
        float_format="%.5f",
    )
    log("[done]")


if __name__ == "__main__":
    main()
