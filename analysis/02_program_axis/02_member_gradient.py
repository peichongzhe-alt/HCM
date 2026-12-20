#!/usr/bin/env python
"""Individual genes along the axis, and technical robustness of the anticorrelation of the two programs.

Within every donor (residual expression as in 01_axis_structure.py, genes detected in at least 5% of nuclei):

  gradient    nuclei are ranked by a score that does not contain the gene shown. Published markers among the
              members, homeostatic members, classical markers and non-program genes are ordered by the score of the
              new members; new members are ordered by the score of the published markers. Mean residual expression
              of every gene per tenth, averaged over donors, and the Spearman trend over tenths per donor.
  robustness  correlation between the two program scores after adjustment for the quality of the nuclei (exonic
              fraction, mitochondrial percentage, ambient-RNA score, doublet score, number of detected genes) and for
              the scores of two programs that reflect technical composition.

Requires: program_axis/discovery_gene_association.tsv (01_axis_structure.py)
Outputs (program_axis/, per cohort): <cohort>_gene_by_score_decile.tsv, <cohort>_axis_robustness.tsv
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from hcmprog.annotation import load_annotation
from hcmprog.config import input_path, param, result_path, seed
from hcmprog.genesets import HOMEOSTATIC, STRESS, STRESS_LISTED, STRESS_NEW, load_programs
from hcmprog.log import make_logger, wide_console
from hcmprog.nuclei import cap_nuclei, load_counts, local_indices
from hcmprog.scoring import rank_deciles, residual_z, zscore
from hcmprog.stats import residualise


def correlation(x: np.ndarray, y: np.ndarray) -> float:
    return float(np.corrcoef(x, y)[0, 1])


def genes_to_show(sets, panel_genes, associated) -> dict[str, tuple[str, str]]:
    """Ensembl identifier -> (class of the gene, score by which the nuclei are ordered for it)."""
    shown = {gene: ("mechano-stress, on marker list", STRESS_NEW) for gene in sets[STRESS_LISTED]}
    shown.update({gene: ("mechano-stress, off marker list", STRESS_LISTED) for gene in sets[STRESS_NEW]})
    later = [
        (sets[HOMEOSTATIC], "homeostatic", STRESS_NEW),
        (associated[STRESS_NEW], "non-program, associated with mechano-stress score", STRESS_LISTED),
        (associated[HOMEOSTATIC], "non-program, associated with homeostatic score", STRESS_NEW),
        (panel_genes, "classical marker or regulator", STRESS_NEW),
    ]
    for genes, gene_class, ordered_by in later:
        for gene in genes:
            shown.setdefault(gene, (gene_class, ordered_by))
    return shown


def quality_design(nuclei, chosen, donor_counts) -> tuple[list[np.ndarray], list[str]]:
    """Standardised quality covariates of the chosen nuclei (intercept first) and their names."""
    design, names = [np.ones(len(chosen))], []
    for column in param("gradient.quality_covariates"):
        if column not in nuclei.obs:
            continue
        values = pd.to_numeric(nuclei.obs[column].values[chosen], errors="coerce").astype(float)
        if np.isfinite(values).mean() > 0.9 and np.nanstd(values) > 0:
            design.append(zscore(np.where(np.isfinite(values), values, np.nanmean(values))))
            names.append(column)
    detected_genes = np.log10(np.asarray((donor_counts > 0).sum(1)).ravel() + 1.0)
    design.append(zscore(detected_genes))
    names.append("log10_genes")
    return design, names


def robustness_row(scores: dict, design: list, names: list, technical: list) -> dict:
    """Correlation of the two program scores before and after adjustment."""
    stress, homeostatic, new_members = scores[STRESS], scores[HOMEOSTATIC], scores[STRESS_NEW]
    quality = np.column_stack(design)
    full = np.column_stack(design + [scores[key] for key in technical if key in scores])
    row = {
        "covariates": ";".join(names),
        "r_MP5_MP4": correlation(stress, homeostatic),
        "r_offlist_MP4": correlation(new_members, homeostatic),
        "r_adjusted_quality": correlation(residualise(stress, quality), residualise(homeostatic, quality)),
        "r_adjusted_quality_MP8_MP6": correlation(residualise(stress, full), residualise(homeostatic, full)),
        "r_offlist_adjusted_all": correlation(residualise(new_members, full), residualise(homeostatic, full)),
        "r_listed_offlist": correlation(scores[STRESS_LISTED], new_members),
    }
    for key in technical:
        if key in scores:
            row[f"r_MP5_{key}"] = correlation(stress, scores[key])
            row[f"r_MP4_{key}"] = correlation(homeostatic, scores[key])
    for j, name in enumerate(names):
        row[f"r_MP5_{name}"] = correlation(stress, quality[:, j + 1])
        row[f"r_MP4_{name}"] = correlation(homeostatic, quality[:, j + 1])
    return row


def analyse_cohort(tag: str, annotation, gene_sets, associated, rng, log) -> None:
    sets, symbol, _, _ = gene_sets
    settings, rules = param(f"cohorts.{tag}"), param("gradient")
    technical = rules["technical_programs"]
    nuclei = load_counts(input_path(settings["counts"]), annotation)
    ensembl = nuclei.ensembl
    symbols = annotation["symbol"].reindex(ensembl).values
    donors, groups = nuclei.text("donor_id"), nuclei.text("group")
    panel_genes = [ensembl[np.flatnonzero(symbols == s)[0]] for s in rules["marker_panel"] if (symbols == s).any()]
    shown = genes_to_show(sets, panel_genes, associated)
    profiles = {gene: [] for gene in shown}
    trends = {gene: [] for gene in shown}
    rows = []

    for donor in pd.unique(donors):
        donor_nuclei = np.flatnonzero(donors == donor)
        if len(donor_nuclei) < param(f"scoring.min_nuclei.{tag}"):
            continue
        chosen = cap_nuclei(donor_nuclei, rng)
        donor_counts = nuclei.counts[chosen]
        kept, residuals, _ = residual_z(
            donor_counts, nuclei.total[chosen], nuclei.usable, param("scoring.min_detection_single_gene")
        )
        local = {gene: j for j, gene in enumerate(kept)}
        scored = (STRESS, STRESS_LISTED, STRESS_NEW, HOMEOSTATIC, *technical)
        members = {key: local_indices(sets[key], nuclei.column, local) for key in scored}
        if min(len(members[key]) for key in (STRESS_LISTED, STRESS_NEW, HOMEOSTATIC)) < rules["min_members"]:
            continue
        scores = {
            key: zscore(residuals[:, columns].mean(1))
            for key, columns in members.items()
            if len(columns) >= rules["min_members"]
        }
        decile = {key: rank_deciles(scores[key]) for key in (STRESS_NEW, STRESS_LISTED)}
        for gene, (_, ordered_by) in shown.items():
            column = nuclei.column.get(gene, -1)
            if column not in local:
                continue
            values = residuals[:, local[column]]
            profile = np.array([values[decile[ordered_by] == d].mean() for d in range(10)])
            profiles[gene].append(profile)
            trends[gene].append(spearmanr(np.arange(10), profile)[0])

        design, names = quality_design(nuclei, chosen, donor_counts)
        row = {"dataset": tag, "donor": donor, "group": groups[chosen[0]], "n": len(chosen)}
        row.update(robustness_row(scores, design, names, technical))
        rows.append(row)
        log(
            tag,
            donor,
            "r %.3f | adjusted quality %.3f | plus technical programs %.3f"
            % (row["r_MP5_MP4"], row["r_adjusted_quality"], row["r_adjusted_quality_MP8_MP6"]),
        )

    gene_rows = []
    for gene, (gene_class, ordered_by) in shown.items():
        if len(profiles[gene]) < rules["min_donors"]:
            continue
        matrix, trend = np.vstack(profiles[gene]), np.array(trends[gene])
        row = {
            "ensembl_id": gene,
            "symbol": symbol.get(gene, annotation["symbol"].get(gene, gene)),
            "gene_class": gene_class,
            "nuclei_ordered_by": ordered_by,
            "n_donors": len(matrix),
            "trend_spearman_mean": float(np.nanmean(trend)),
            "donors_rising": int((trend > 0).sum()),
            "donors_falling": int((trend < 0).sum()),
            "top_minus_bottom_decile": float(matrix[:, 9].mean() - matrix[:, 0].mean()),
        }
        row.update({f"decile_{k + 1}": float(matrix[:, k].mean()) for k in range(10)})
        gene_rows.append(row)
    genes, robustness = pd.DataFrame(gene_rows), pd.DataFrame(rows)
    genes.to_csv(
        result_path("program_axis", f"{tag}_gene_by_score_decile.tsv"),
        sep="\t",
        index=False,
        float_format="%.4f",
    )
    robustness.to_csv(
        result_path("program_axis", f"{tag}_axis_robustness.tsv"), sep="\t", index=False, float_format="%.4f"
    )
    report(tag, genes, robustness)


def report(tag: str, genes: pd.DataFrame, robustness: pd.DataFrame) -> None:
    """Console summary of a cohort."""
    print(f"\n===== {tag}: donors {len(robustness)} =====")
    numbers = robustness.select_dtypes("number").drop(columns=["n"])
    summary = {"median": numbers.median(), "n_negative": (numbers < 0).sum(), "n": numbers.notna().sum()}
    print(pd.DataFrame(summary).round(3).to_string())
    for gene_class, rows in genes.groupby("gene_class", sort=False):
        rising = (rows.donors_rising > rows.donors_falling).sum()
        falling = (rows.donors_rising < rows.donors_falling).sum()
        print(
            f"{gene_class}: genes {len(rows)}; rising in most donors {rising}, falling {falling}; "
            f"mean top-minus-bottom decile {rows.top_minus_bottom_decile.mean():+.3f}"
        )


def main() -> None:
    log = make_logger()
    wide_console()
    rng = np.random.default_rng(seed())
    annotation, gene_sets = load_annotation(), load_programs()
    association = pd.read_csv(result_path("program_axis", "discovery_gene_association.tsv"), sep="\t")
    outside = association[~association["in_any_program"]]
    n_top = param("gradient.n_associated_genes")
    associated = {
        STRESS_NEW: list(outside.sort_values("r_MP5_other", ascending=False)["ensembl_id"].head(n_top)),
        HOMEOSTATIC: list(outside.sort_values("r_MP4", ascending=False)["ensembl_id"].head(n_top)),
    }
    for tag in param("cohorts"):
        analyse_cohort(tag, annotation, gene_sets, associated, rng, log)
    log("[done]")


if __name__ == "__main__":
    main()
