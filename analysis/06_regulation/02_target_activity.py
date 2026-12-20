#!/usr/bin/env python
"""Transcription-factor and pathway activity along the programs, from literature-curated target sets.

Activities are estimated with the univariate linear model of decoupler from the CollecTRI target sets and the
PROGENy pathway footprints, on gene-level statistics that do not contain the program genes themselves:

  human nuclei   for every donor of the discovery atlas, the correlation of every non-program gene with the score
                 of the new members of the mechano-stress program and with the homeostatic score inside the donor's
                 cardiomyocytes. A factor is tested across donors (one-sample t test, Benjamini-Hochberg), also
                 after subtracting the activity obtained with the scores of 10 matched random gene sets.
  perturbations  the moderated t statistics of the perturbation contrasts (program genes removed)

Requires: perturbation/effects.tsv.gz, orthologues.tsv (05_perturbation/01_contrast_effects.R)
Outputs (regulation/, for <net> = collectri and progeny): <net>_donor_scores_*.tsv, <net>_perturbation_scores.tsv,
<net>_perturbation_pvalues.tsv, <net>_activity_summary.tsv
"""

from __future__ import annotations

import decoupler as dc
import numpy as np
import pandas as pd
from scipy import stats

from hcmprog.annotation import load_annotation
from hcmprog.config import input_path, param, result_path, seed
from hcmprog.genesets import HOMEOSTATIC, STRESS_NEW, all_program_genes, load_programs
from hcmprog.log import make_logger
from hcmprog.matching import deciles, matched_sets
from hcmprog.nuclei import cap_nuclei, load_counts, local_indices
from hcmprog.scoring import residual_z, zscore
from hcmprog.stats import benjamini_hochberg

#: score that orders the nuclei -> tag used in file and column names
SCORES = {STRESS_NEW: "MP5", HOMEOSTATIC: "MP4"}
FILE_TAG = {"MP5": "MP5_offlist", "MP4": "MP4"}


def to_matrix(vectors: dict[str, pd.Series], min_coverage: float) -> pd.DataFrame:
    """Donors x genes; genes present in at least `min_coverage` of the donors, missing values set to zero."""
    matrix = pd.DataFrame({donor: v[~v.index.duplicated()] for donor, v in vectors.items()}).T
    return matrix.loc[:, matrix.notna().mean(0) >= min_coverage].fillna(0.0)


def donor_association(nuclei, sets, gene_symbols, rng, log) -> tuple[dict, dict]:
    """Per donor: correlation of every non-program gene with a score, for the programs and for matched random sets."""
    rules, n_null = param("target_activity"), param("null_sets.regulator_calibration")
    program_genes = list(all_program_genes(sets))
    donors = nuclei.text("donor_id")
    observed = {tag: {} for tag in SCORES.values()}
    null = {tag: [dict() for _ in range(n_null)] for tag in SCORES.values()}
    for donor in pd.unique(donors):
        donor_nuclei = np.flatnonzero(donors == donor)
        if len(donor_nuclei) < param("scoring.min_nuclei.discovery"):
            continue
        chosen = cap_nuclei(donor_nuclei, rng)
        kept, residuals, detection = residual_z(nuclei.counts[chosen], nuclei.total[chosen], nuclei.usable)
        local = {gene: j for j, gene in enumerate(kept)}
        members = {tag: local_indices(sets[key], nuclei.column, local) for key, tag in SCORES.items()}
        if min(len(columns) for columns in members.values()) < param("scoring.min_members"):
            continue
        n = residuals.shape[0]
        in_program = np.isin(nuclei.ensembl[kept], program_genes)
        reported = ~in_program & (gene_symbols[kept] != "")
        names = gene_symbols[kept][reported]
        for tag, columns in members.items():
            r = (residuals.T @ zscore(residuals[:, columns].mean(1))) / n
            observed[tag][donor] = pd.Series(r[reported], index=names)
        chromosome, decile = nuclei.chromosome[kept], deciles(detection[kept])
        for tag, columns in members.items():
            for k, random_set in enumerate(matched_sets(columns, chromosome, decile, ~in_program, n_null, rng)):
                r = (residuals.T @ zscore(residuals[:, random_set].mean(1))) / n
                r[random_set] = 0.0  # the genes of the random set itself do not count
                null[tag][k][donor] = pd.Series(r[reported], index=names)
        log(donor, n, "genes", int(reported.sum()))
    coverage = rules["min_donor_coverage"]
    matrices = {tag: to_matrix(vectors, coverage) for tag, vectors in observed.items()}
    null_matrices = {
        tag: [to_matrix(v, coverage).reindex(columns=matrices[tag].columns).fillna(0.0) for v in null[tag]]
        for tag in null
    }
    return matrices, null_matrices


def contrast_matrix(program_symbols: set[str]) -> pd.DataFrame:
    """Contrasts x human gene symbols: moderated t of the perturbation series without program genes."""
    effects = pd.read_csv(result_path("perturbation", "effects.tsv.gz"), sep="\t")
    orthologues = pd.read_csv(result_path("perturbation", "orthologues.tsv"), sep="\t")
    mouse_to_human = orthologues.dropna(subset=["mouse", "human"]).drop_duplicates("mouse").set_index("mouse")["human"]
    columns = {}
    for contrast, genes in effects.groupby("contrast", sort=False):
        genes = genes.dropna(subset=["symbol", "t"]).drop_duplicates("symbol")
        is_mouse = genes["gene_id"].astype(str).str.startswith("ENSMUSG").all()
        human = genes["symbol"].map(mouse_to_human) if is_mouse else genes["symbol"]
        t = pd.Series(genes["t"].values, index=human.values)
        t = t[t.index.notna()]
        t = t[~t.index.duplicated()]
        columns[contrast] = t[~t.index.isin(program_symbols)]
    return pd.DataFrame(columns).T.fillna(0.0)


def ulm(matrix: pd.DataFrame, net: pd.DataFrame, min_targets: int):
    """Activities (and P values, if returned) of every source of the network for every row of the matrix."""
    result = dc.mt.ulm(data=matrix, net=net, tmin=min_targets)
    return (result[0], result[1]) if isinstance(result, tuple) else (result, None)


def across_donors(scores: pd.DataFrame, min_donors: int) -> pd.DataFrame:
    """One-sample t test of the donor activities of every source against zero, with BH adjustment."""
    rows = []
    for source in scores.columns:
        values = scores[source].dropna().values
        if len(values) < min_donors:
            continue
        t, p_value = stats.ttest_1samp(values, 0.0)
        rows.append(
            {
                "source": source,
                "mean_score": values.mean(),
                "t": t,
                "p": p_value,
                "n": len(values),
                "n_positive": int((values > 0).sum()),
            }
        )
    table = pd.DataFrame(rows)
    table["q_bh"] = benjamini_hochberg(table["p"].values)
    return table.set_index("source")


def analyse_network(name: str, net: pd.DataFrame, matrices, null_matrices, contrasts) -> None:
    rules = param("target_activity")

    def write(table: pd.DataFrame, file: str, float_format: str) -> None:
        table.to_csv(result_path("regulation", file), sep="\t", float_format=float_format)

    human, excess, null_mean = {}, {}, {}
    for tag, matrix in matrices.items():
        activity, _ = ulm(matrix, net, rules["min_targets"])
        from_random = sum(
            ulm(m, net, rules["min_targets"])[0].reindex(index=activity.index, columns=activity.columns)
            for m in null_matrices[tag]
        ) / len(null_matrices[tag])
        write(from_random, f"{name}_donor_scores_matched_null_{FILE_TAG[tag]}.tsv", "%.4f")
        write(activity, f"{name}_donor_scores_{FILE_TAG[tag]}.tsv", "%.4f")
        human[tag] = across_donors(activity, rules["min_donors"])
        excess[tag] = across_donors(activity - from_random, rules["min_donors"])
        null_mean[tag] = from_random.mean(0)

    contrast_activity, contrast_p = ulm(contrasts, net, rules["min_targets"])
    write(contrast_activity.T, f"{name}_perturbation_scores.tsv", "%.4f")
    if contrast_p is not None:
        write(contrast_p.T, f"{name}_perturbation_pvalues.tsv", "%.4g")

    tested = ["mean_score", "t", "q_bh", "n_positive"]
    summary = human["MP5"][tested + ["n"]].add_prefix("MP5_")
    summary = summary.join(human["MP4"][tested].add_prefix("MP4_"), how="outer")
    summary = summary.join(contrast_activity.T.add_prefix("score_"), how="left")
    summary = summary.join(excess["MP5"][tested].add_prefix("MP5x_")).join(excess["MP4"][tested].add_prefix("MP4x_"))
    summary["MP5_null_mean"] = null_mean["MP5"].reindex(summary.index)
    summary["MP4_null_mean"] = null_mean["MP4"].reindex(summary.index)
    if contrast_p is not None:
        summary = summary.join(contrast_p.T.add_prefix("p_"), how="left")
    summary["n_targets"] = net.groupby("source").size().reindex(summary.index)
    summary.index.name = "source"
    write(summary, f"{name}_activity_summary.tsv", "%.5g")
    print(
        f"{name}: sources tested across donors {int(summary.MP5_q_bh.notna().sum())}; "
        f"q < 0.05 beyond matched random sets: mechano-stress {int((summary.MP5x_q_bh < 0.05).sum())}, "
        f"homeostatic {int((summary.MP4x_q_bh < 0.05).sum())}"
    )


def main() -> None:
    log = make_logger()
    rng = np.random.default_rng(seed())
    annotation = load_annotation()
    sets, symbol, _, _ = load_programs()
    symbol_of = annotation["symbol"].to_dict()
    program_symbols = {symbol_of.get(gene, symbol.get(gene, gene)) for gene in all_program_genes(sets)}

    collectri = pd.read_csv(input_path("priors.collectri"))[["source", "target", "weight"]]
    networks = {
        "collectri": collectri.drop_duplicates(["source", "target"]),
        "progeny": pd.read_csv(input_path("priors.progeny"), sep="\t"),
    }
    nuclei = load_counts(input_path(param("cohorts.discovery.counts")), annotation)
    gene_symbols = pd.Series(annotation["symbol"].reindex(nuclei.ensembl).values).fillna("").values
    matrices, null_matrices = donor_association(nuclei, sets, gene_symbols, rng, log)
    log("human matrices", {tag: m.shape for tag, m in matrices.items()})
    contrasts = contrast_matrix(program_symbols)
    for name, net in networks.items():
        analyse_network(name, net, matrices, null_matrices, contrasts)
    log("[done]")


if __name__ == "__main__":
    main()
