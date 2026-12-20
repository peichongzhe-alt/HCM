#!/usr/bin/env python
"""Structure of the mechano-stress / homeostatic axis inside the cardiomyocytes of each donor.

All statistics are computed within one donor at a time on depth-adjusted residual expression (genes detected
in at least 10% of the donor's nuclei), in the discovery atlas and in the second cohort:

  gene x gene   residual correlation among the members of both programs (Fisher-z mean over donors)
  axis          standardised mechano-stress score minus standardised homeostatic score: one against two Gaussian
                components, and the share of annotated states by tenth of the score of the new members
  genes         association of every gene with the program scores (members are scored leave-one-out)
  markers       score difference between nuclei with and without a transcript of classical, sparsely detected markers
  nuclei        per-nucleus scores

Outputs (program_axis/, one set per cohort): <cohort>_donor_axis.tsv, _marker_contrast.tsv,
_state_by_score_decile.tsv, _cells.tsv.gz, _member_gene_gene_r.tsv, _member_gene_gene_n.tsv, _gene_association.tsv
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from sklearn.mixture import GaussianMixture

from hcmprog.annotation import load_annotation
from hcmprog.config import input_path, param, result_path, seed
from hcmprog.genesets import HOMEOSTATIC, STRESS, STRESS_LISTED, STRESS_NEW, all_program_genes, load_programs
from hcmprog.log import make_logger, wide_console
from hcmprog.nuclei import cap_nuclei, load_counts, local_indices
from hcmprog.scoring import mean_pairwise_r, rank_deciles, residual_z, zscore

SCORED_SETS = (STRESS, STRESS_LISTED, STRESS_NEW, HOMEOSTATIC)
ASSOCIATION_TARGETS = (STRESS, STRESS_NEW, HOMEOSTATIC, "axis")
R_LIMIT = 0.999999  # correlations are clipped before the Fisher transformation


def fisher_z(r: np.ndarray) -> np.ndarray:
    return np.arctanh(np.clip(r, -R_LIMIT, R_LIMIT))


def leave_one_out(set_mean: np.ndarray, gene: np.ndarray, n_genes: int) -> np.ndarray:
    """Mean of a gene set without one of its genes."""
    return (set_mean * n_genes - gene) / (n_genes - 1)


def gene_association(residuals, target, key, members, raw, scores):
    """Correlation of every gene with a score; a member is correlated with the score built without it.

    For the axis, a member of either program is correlated with the axis whose own program score leaves it out.
    """
    r = (residuals.T @ target) / residuals.shape[0]
    if key != "axis":
        for j in members[key]:
            without = leave_one_out(raw[key], residuals[:, j], len(members[key]))
            r[j] = np.corrcoef(residuals[:, j], without)[0, 1]
        return r
    for program, opposite in ((STRESS, HOMEOSTATIC), (HOMEOSTATIC, STRESS)):
        for j in members[program]:
            without = zscore(leave_one_out(raw[program], residuals[:, j], len(members[program])))
            axis = (without - scores[opposite]) if program == STRESS else (scores[opposite] - without)
            r[j] = np.corrcoef(residuals[:, j], axis)[0, 1]
    return r


def continuity(axis: np.ndarray) -> dict:
    """One against two Gaussian components for the distribution of the axis score in a donor."""
    values = axis.reshape(-1, 1).astype(np.float64)
    one = GaussianMixture(1, random_state=0).fit(values)
    two = GaussianMixture(2, random_state=0, n_init=3).fit(values)
    centre, spread = two.means_.ravel(), np.sqrt(two.covariances_.ravel())
    return {
        "axis_skew": float(pd.Series(axis).skew()),
        "axis_kurtosis": float(pd.Series(axis).kurt()),
        "bic1_minus_bic2": float(one.bic(values) - two.bic(values)),
        "gmm_separation": float(abs(centre[0] - centre[1]) / np.sqrt((spread[0] ** 2 + spread[1] ** 2) / 2)),
        "gmm_min_weight": float(two.weights_.min()),
    }


def state_difference(values, is_stressed, is_main, min_nuclei) -> float:
    """Mean of a score in the stressed state minus the main state; missing if either state is too small."""
    if is_stressed.sum() < min_nuclei or is_main.sum() < min_nuclei:
        return np.nan
    return float(values[is_stressed].mean() - values[is_main].mean())


def analyse_cohort(tag: str, annotation, gene_sets, rng, log) -> None:
    sets, symbol, markers, _ = gene_sets
    settings = param(f"cohorts.{tag}")
    min_marker_nuclei, min_listed = param("axis.min_nuclei_per_marker_group"), param("axis.min_listed_members")
    nuclei = load_counts(input_path(settings["counts"]), annotation)
    ensembl, counts = nuclei.ensembl, nuclei.counts
    symbols = annotation["symbol"].reindex(ensembl).values
    donors, groups, states = (
        nuclei.text("donor_id"),
        nuclei.text("group"),
        nuclei.text(settings["state_column"]),
    )
    union = sets[STRESS] + [gene for gene in sets[HOMEOSTATIC] if gene not in set(sets[STRESS])]
    union_column = np.array([nuclei.column.get(gene, -1) for gene in union])
    panel = {s: int(np.flatnonzero(symbols == s)[0]) for s in param("axis.marker_panel") if (symbols == s).any()}

    n_genes = len(ensembl)
    z_sum = {key: np.zeros(n_genes) for key in ASSOCIATION_TARGETS}
    n_positive = {key: np.zeros(n_genes) for key in ASSOCIATION_TARGETS}
    n_donors = np.zeros(n_genes)
    pair_sum, pair_n = np.zeros((len(union), len(union))), np.zeros((len(union), len(union)))
    donor_rows, marker_rows, decile_rows, cell_tables = [], [], [], []

    for donor in pd.unique(donors):
        donor_nuclei = np.flatnonzero(donors == donor)
        if len(donor_nuclei) < param(f"scoring.min_nuclei.{tag}"):
            continue
        chosen = cap_nuclei(donor_nuclei, rng)
        donor_counts, total = counts[chosen], nuclei.total[chosen]
        kept, residuals, _ = residual_z(donor_counts, total, nuclei.usable)
        n = residuals.shape[0]
        local = {gene: j for j, gene in enumerate(kept)}
        members = {key: local_indices(sets[key], nuclei.column, local) for key in SCORED_SETS}
        if min(len(members[STRESS]), len(members[HOMEOSTATIC])) < param("scoring.min_members"):
            continue
        raw = {key: residuals[:, columns].mean(1) for key, columns in members.items()}
        scores = {key: zscore(values) for key, values in raw.items()}
        axis = zscore(scores[STRESS] - scores[HOMEOSTATIC])
        group, has_listed = groups[chosen[0]], len(members[STRESS_LISTED]) >= min_listed

        # gene x gene correlation among the members of both programs
        present = np.array([j for j, column in enumerate(union_column) if column in local])
        columns = np.array([local[union_column[j]] for j in present])
        pair_sum[np.ix_(present, present)] += fisher_z(np.corrcoef(residuals[:, columns], rowvar=False))
        pair_n[np.ix_(present, present)] += 1

        # every gene against the scores
        targets = {STRESS: scores[STRESS], STRESS_NEW: scores[STRESS_NEW], HOMEOSTATIC: scores[HOMEOSTATIC]}
        targets["axis"] = axis
        for key, target in targets.items():
            r = np.clip(gene_association(residuals, target, key, members, raw, scores), -R_LIMIT, R_LIMIT)
            z_sum[key][kept] += np.arctanh(r)
            n_positive[key][kept] += r > 0
        n_donors[kept] += 1

        # classical markers with low detection: nuclei with against nuclei without the transcript
        for marker, column in panel.items():
            has = np.asarray(donor_counts[:, column].todense()).ravel() > 0
            if min_marker_nuclei <= has.sum() <= n - min_marker_nuclei:
                marker_rows.append(
                    {
                        "dataset": tag,
                        "donor": donor,
                        "group": group,
                        "gene": marker,
                        "detection": has.mean(),
                        "n_with": int(has.sum()),
                        "d_MP5": scores[STRESS][has].mean() - scores[STRESS][~has].mean(),
                        "d_MP5_other": scores[STRESS_NEW][has].mean() - scores[STRESS_NEW][~has].mean(),
                        "d_MP4": scores[HOMEOSTATIC][has].mean() - scores[HOMEOSTATIC][~has].mean(),
                        "d_axis": axis[has].mean() - axis[~has].mean(),
                    }
                )

        # continuity of the axis and its relation to the annotated states
        state = states[chosen]
        is_main, is_stressed = state == param("states.main"), state == param("states.stressed")
        min_state = param("states.min_nuclei_per_state")
        row = {"dataset": tag, "donor": donor, "group": group, "n": n, "n_genes": len(kept)}
        row.update(n_MP5=len(members[STRESS]), n_MP4=len(members[HOMEOSTATIC]))
        row.update(
            rbar_MP5=mean_pairwise_r(residuals, members[STRESS]),
            rbar_MP4=mean_pairwise_r(residuals, members[HOMEOSTATIC]),
            r_MP5_MP4=float(np.corrcoef(raw[STRESS], raw[HOMEOSTATIC])[0, 1]),
            r_listed_other=(float(np.corrcoef(raw[STRESS_LISTED], raw[STRESS_NEW])[0, 1]) if has_listed else np.nan),
            r_MP5other_MP4=float(np.corrcoef(raw[STRESS_NEW], raw[HOMEOSTATIC])[0, 1]),
        )
        row.update(continuity(axis))
        row.update(
            frac_vCM3=float(is_stressed.mean()),
            frac_vCM1=float(is_main.mean()),
            axis_vCM3_minus_vCM1=state_difference(axis, is_stressed, is_main, min_state),
            other_vCM3_minus_vCM1=state_difference(scores[STRESS_NEW], is_stressed, is_main, min_state),
            MP4_vCM3_minus_vCM1=state_difference(scores[HOMEOSTATIC], is_stressed, is_main, min_state),
        )
        donor_rows.append(row)

        # states and scores by tenth of the score built from the members off the marker list
        decile = rank_deciles(scores[STRESS_NEW])
        for d in range(10):
            in_decile = decile == d
            decile_rows.append(
                {
                    "dataset": tag,
                    "donor": donor,
                    "group": group,
                    "decile": d + 1,
                    "n": int(in_decile.sum()),
                    "frac_vCM3": float(is_stressed[in_decile].mean()),
                    "frac_vCM1": float(is_main[in_decile].mean()),
                    "mean_MP5_listed": (float(scores[STRESS_LISTED][in_decile].mean()) if has_listed else np.nan),
                    "mean_MP4": float(scores[HOMEOSTATIC][in_decile].mean()),
                }
            )
        cell_tables.append(
            pd.DataFrame(
                {
                    "cell": nuclei.obs.index[chosen],
                    "donor": donor,
                    "group": group,
                    "state": state,
                    "log10_umi": np.log10(total),
                    "MP5": scores[STRESS],
                    "MP5_listed": scores[STRESS_LISTED] if has_listed else np.nan,
                    "MP5_other": scores[STRESS_NEW],
                    "MP4": scores[HOMEOSTATIC],
                    "axis": axis,
                }
            )
        )
        log(
            tag,
            donor,
            group,
            n,
            "r(MP5, MP4) %.3f" % row["r_MP5_MP4"],
            "gmm sep %.2f" % row["gmm_separation"],
        )

    def write(table: pd.DataFrame, name: str, float_format: str, index: bool = False) -> None:
        table.to_csv(result_path("program_axis", f"{tag}_{name}"), sep="\t", index=index, float_format=float_format)

    donor_table = pd.DataFrame(donor_rows)
    write(donor_table, "donor_axis.tsv", "%.5f")
    write(pd.DataFrame(marker_rows), "marker_contrast.tsv", "%.5f")
    write(pd.DataFrame(decile_rows), "state_by_score_decile.tsv", "%.5f")
    write(pd.concat(cell_tables), "cells.tsv.gz", "%.4f")

    with np.errstate(invalid="ignore", divide="ignore"):
        pair_r = np.tanh(pair_sum / pair_n)
    names = [symbol.get(gene, gene) for gene in union]
    write(pd.DataFrame(pair_r, index=names, columns=names), "member_gene_gene_r.tsv", "%.4f", index=True)
    write(pd.DataFrame(pair_n, index=names, columns=names), "member_gene_gene_n.tsv", "%.0f", index=True)

    # genes present in at least half of the donors (and in at least three)
    min_donors = max(param("axis.min_donors"), int(np.ceil(param("axis.min_donor_fraction") * n_donors.max())))
    shown = n_donors >= min_donors
    mean_r = {key: np.tanh(z_sum[key][shown] / n_donors[shown]) for key in ASSOCIATION_TARGETS}
    genes = pd.DataFrame(
        {
            "ensembl_id": ensembl[shown],
            "symbol": symbols[shown],
            "chr": nuclei.chromosome[shown],
            "n_donors": n_donors[shown].astype(int),
            "r_MP5": mean_r[STRESS],
            "r_MP5_other": mean_r[STRESS_NEW],
            "r_MP4": mean_r[HOMEOSTATIC],
            "r_axis": mean_r["axis"],
            "frac_pos_MP5": n_positive[STRESS][shown] / n_donors[shown],
            "frac_pos_MP4": n_positive[HOMEOSTATIC][shown] / n_donors[shown],
            "is_MP5": np.isin(ensembl, sets[STRESS])[shown],
            "is_MP4": np.isin(ensembl, sets[HOMEOSTATIC])[shown],
            "in_any_program": np.isin(ensembl, list(all_program_genes(sets)))[shown],
            "published_marker": np.isin(ensembl[shown], list(markers)),
        }
    )
    write(genes, "gene_association.tsv", "%.5f")
    report(tag, donor_table, pair_r, len(sets[STRESS]))


def report(tag: str, donor_table: pd.DataFrame, pair_r: np.ndarray, n_stress: int) -> None:
    """Console summary of a cohort."""
    print(f"\n===== {tag}: donors {len(donor_table)} =====")
    medians = donor_table.drop(columns=["dataset", "donor", "group"]).median(numeric_only=True)
    print(medians.round(3).to_string())
    n = len(donor_table)
    print(
        "donors with r(MP5, MP4) < 0: %d/%d ; r(MP5 off-list, MP4) < 0: %d/%d"
        % ((donor_table.r_MP5_MP4 < 0).sum(), n, (donor_table.r_MP5other_MP4 < 0).sum(), n)
    )
    off_diagonal = pair_r.copy()
    np.fill_diagonal(off_diagonal, np.nan)
    print(
        "member gene x gene r: within MP5 %.3f | within MP4 %.3f | MP5 x MP4 %.3f"
        % (
            np.nanmean(off_diagonal[:n_stress, :n_stress]),
            np.nanmean(off_diagonal[n_stress:, n_stress:]),
            np.nanmean(off_diagonal[:n_stress, n_stress:]),
        )
    )


def main() -> None:
    log = make_logger()
    wide_console()
    rng = np.random.default_rng(seed())
    annotation, gene_sets = load_annotation(), load_programs()
    for tag in param("cohorts"):
        analyse_cohort(tag, annotation, gene_sets, rng, log)
    log("[done]")


if __name__ == "__main__":
    main()
