#!/usr/bin/env python
"""Where are the two programs in myectomy tissue (spatial transcriptomes, eight sections of six patients)?

  1  only cardiomyocyte-restricted genes are used: mean expression in cardiomyocytes at least twice that of
     fibroblasts, endothelial cells, myeloid cells, pericytes and smooth-muscle cells of the discovery atlas, and
     detected in at least 5% of cardiomyocytes;
  2  inside a section every gene is regressed on log total count and log cardiomyocyte abundance of the spot and
     standardised; the score of a program is the mean over its members;
  3  every statistic is compared with 300 random sets of cardiomyocyte-restricted non-program genes matched on
     expression tenth, so that a general behaviour of cardiomyocyte genes is not read as a property of the program.

Statistics per section, over myocardial spots: standardised association of the score with the abundance of four
lineages in the spot and in its six neighbours; profile of the score against the distance to the nearest
fibroblast-rich spot; spatial autocorrelation over the six neighbours.

Outputs (spatial/): member_cell_type_specificity.tsv, neighbourhood_association.tsv,
distance_to_fibroblast_rich.tsv, section_summary.tsv, spot_scores.tsv.gz
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from hcmprog.annotation import load_annotation
from hcmprog.config import param, result_path, seed
from hcmprog.genesets import HOMEOSTATIC, STRESS, STRESS_LISTED, STRESS_NEW, all_program_genes, load_programs
from hcmprog.log import make_logger, wide_console
from hcmprog.matching import deciles
from hcmprog.scoring import zscore
from hcmprog.spatial import (
    ABUNDANCE_OFFSET,
    CARDIOMYOCYTE,
    cardiomyocyte_restricted,
    distance_to_rich_spots,
    hex_neighbours,
    lineage_expression,
    load_sections,
    neighbour_pairs,
    restricted_residuals,
)

#: column of the spot table -> gene set
SCORE_SETS = {"MP5": STRESS, "MP5_other": STRESS_NEW, "MP5_listed": STRESS_LISTED, "MP4": HOMEOSTATIC}


def member_specificity(sets, symbol, annotation, mean, ratio, highest_stromal, restricted) -> pd.DataFrame:
    """Cell-type restriction of every member of the two programs."""
    rules = param("spatial")
    members = sets[STRESS] + sets[HOMEOSTATIC]
    table = pd.DataFrame(
        {
            "symbol": [symbol.get(gene, annotation["symbol"].get(gene, gene)) for gene in members],
            "program": [STRESS] * len(sets[STRESS]) + [HOMEOSTATIC] * len(sets[HOMEOSTATIC]),
            "cm_mean": mean[CARDIOMYOCYTE].reindex(members).values,
            "max_other": highest_stromal.reindex(members).values,
            "top_other_type": mean[rules["stromal_lineages"]].fillna(0).idxmax(1).reindex(members).values,
            "cm_over_max_stromal": ratio.reindex(members).values,
        },
        index=members,
    )
    table["cm_restricted"] = table.index.isin(restricted)
    return table


class SectionGeometry:
    """Neighbourhood covariates, distances and the statistics of a score in one section."""

    def __init__(self, section):
        rules = param("spatial")
        self.myocardium = section.is_myocardium
        position = section.array_position
        neighbours = hex_neighbours(position)
        log_abundance = {
            lineage: np.log(section.abundance(lineage) + ABUNDANCE_OFFSET)
            for lineage in rules["neighbourhood_lineages"]
        }
        covariates = {f"{lineage}_spot": values for lineage, values in log_abundance.items()}
        covariates.update(
            {
                f"{lineage}_ring": np.array([values[n].mean() if len(n) else np.nan for n in neighbours])
                for lineage, values in log_abundance.items()
            }
        )
        self.names = list(covariates)
        self.used = self.myocardium & np.all([np.isfinite(v) for v in covariates.values()], axis=0)
        self.covariates = np.column_stack([zscore(v[self.used]) for v in covariates.values()])
        self.design = np.column_stack([np.ones(self.used.sum()), self.covariates])
        self.distance = distance_to_rich_spots(position, section.abundance("FB"))
        self.distance_bin = np.clip(np.round(self.distance).astype(int), 0, rules["max_distance"])
        self.n_bins = rules["max_distance"] + 1
        self.first, self.second = neighbour_pairs(neighbours)

    def spots_at(self, distance_bin: int) -> np.ndarray:
        return (self.distance_bin == distance_bin) & self.myocardium

    def statistics(self, score: np.ndarray):
        """Regression coefficients, marginal correlations, autocorrelation and distance profile of a score."""
        z_used = zscore(score[self.used])
        beta = np.linalg.lstsq(self.design, z_used, rcond=None)[0][1:]
        marginal = np.array([np.corrcoef(z_used, self.covariates[:, k])[0, 1] for k in range(len(self.names))])
        z_all = zscore(score)
        moran = (z_all[self.first] * z_all[self.second]).mean()
        min_spots = param("spatial.min_spots_per_distance")
        profile = np.array(
            [
                z_all[self.spots_at(b)].mean() if self.spots_at(b).sum() >= min_spots else np.nan
                for b in range(self.n_bins)
            ]
        )
        return beta, marginal, moran, profile


def main() -> None:
    log = make_logger()
    rng = np.random.default_rng(seed())
    rules, n_sets = param("spatial"), param("null_sets.spatial")
    annotation = load_annotation()
    sets, symbol, _, _ = load_programs()
    program_genes = list(all_program_genes(sets))

    mean, detection = lineage_expression()
    restricted, ratio, highest_stromal = cardiomyocyte_restricted(mean, detection)
    specificity = member_specificity(sets, symbol, annotation, mean, ratio, highest_stromal, restricted)
    specificity.to_csv(result_path("spatial", "member_cell_type_specificity.tsv"), sep="\t", float_format="%.4f")
    log("cardiomyocyte-restricted genes", len(restricted))
    score_genes = {name: [gene for gene in sets[key] if gene in restricted] for name, key in SCORE_SETS.items()}

    sections, ensembl = load_sections()
    association_rows, distance_rows, section_rows, spot_tables = [], [], [], []
    for section in sections:
        kept, residuals, expression = restricted_residuals(section, ensembl, restricted)
        genes = ensembl[kept]
        decile, eligible = deciles(expression), ~np.isin(genes, program_genes)
        geometry = SectionGeometry(section)
        members = {name: np.flatnonzero(np.isin(genes, wanted)) for name, wanted in score_genes.items()}
        scores = {name: residuals[:, cols].mean(1) for name, cols in members.items() if len(cols) >= rules["min_genes"]}
        if "MP5" in scores and "MP4" in scores:
            scores["axis"] = zscore(scores["MP5"]) - zscore(scores["MP4"])

        def pools_for(columns: np.ndarray) -> dict:
            return {d: np.flatnonzero((decile == d) & eligible) for d in np.unique(decile[columns])}

        def random_score(columns: np.ndarray, pools: dict) -> np.ndarray:
            drawn = np.unique([rng.choice(pools[decile[c]]) for c in columns])
            return residuals[:, drawn].mean(1)

        for name, score in scores.items():
            columns = members["MP5" if name == "axis" else name]
            pools = pools_for(columns)
            if name == "axis":
                homeostatic_columns = members["MP4"]
                homeostatic_pools = pools_for(homeostatic_columns)
            beta, marginal, moran, profile = geometry.statistics(score)
            null_beta, null_marginal, null_moran, null_profile = [], [], [], []
            for _ in range(n_sets):
                random = random_score(columns, pools)
                if name == "axis":
                    random = zscore(random) - zscore(random_score(homeostatic_columns, homeostatic_pools))
                b, m, i, p = geometry.statistics(random)
                null_beta.append(b)
                null_marginal.append(m)
                null_moran.append(i)
                null_profile.append(p)
            null_beta, null_marginal = np.array(null_beta), np.array(null_marginal)
            null_moran, null_profile = np.array(null_moran), np.array(null_profile)
            common = {"section": section.name, "patient": section.patient, "score": name}
            for j, covariate in enumerate(geometry.names):
                association_rows.append(
                    {
                        **common,
                        "n_genes": len(columns),
                        "covariate": covariate,
                        "beta": beta[j],
                        "beta_null_mean": null_beta[:, j].mean(),
                        "beta_null_sd": null_beta[:, j].std(),
                        "beta_z": (beta[j] - null_beta[:, j].mean()) / null_beta[:, j].std(),
                        "r": marginal[j],
                        "r_null_mean": null_marginal[:, j].mean(),
                        "r_z": (marginal[j] - null_marginal[:, j].mean()) / null_marginal[:, j].std(),
                        "n_spots": int(geometry.used.sum()),
                    }
                )
            for b in range(geometry.n_bins):
                distance_rows.append(
                    {
                        **common,
                        "distance": b,
                        "mean_z": profile[b],
                        "null_mean": np.nanmean(null_profile[:, b]),
                        "null_sd": np.nanstd(null_profile[:, b]),
                        "n_spots": int(geometry.spots_at(b).sum()),
                    }
                )
            section_rows.append(
                {
                    **common,
                    "n_genes": len(columns),
                    "n_spots": len(section.spots),
                    "n_used": int(geometry.used.sum()),
                    "moran": moran,
                    "moran_null_mean": null_moran.mean(),
                    "moran_null_sd": null_moran.std(),
                    "moran_z": (moran - null_moran.mean()) / null_moran.std(),
                }
            )

        position = section.array_position
        spots = pd.DataFrame(
            {
                "spot_id": section.spots.index,
                "section": section.name,
                "patient": section.spots["patient"].values,
                "array_row": position[:, 0],
                "array_col": position[:, 1],
                "x": section.spots["x"].values,
                "y": section.spots["y"].values,
                "share_CM": section.spots["share_CM"].values,
                "abundance_CM": section.abundance(CARDIOMYOCYTE),
                "abundance_FB": section.abundance("FB"),
                "abundance_EC": section.abundance("EC"),
                "abundance_Myeloid": section.abundance("Myeloid"),
                "abundance_Mural": section.abundance("Mural"),
                "dist_FB_rich": geometry.distance,
            }
        )
        for name, score in scores.items():
            spots[name] = zscore(score)
        spot_tables.append(spots)
        log(
            section.name,
            "spots",
            len(section.spots),
            "used",
            int(geometry.used.sum()),
            "restricted genes",
            len(kept),
        )

    def write(rows: list, name: str) -> pd.DataFrame:
        table = pd.DataFrame(rows)
        table.to_csv(result_path("spatial", name), sep="\t", index=False, float_format="%.5f")
        return table

    association = write(association_rows, "neighbourhood_association.tsv")
    distance = write(distance_rows, "distance_to_fibroblast_rich.tsv")
    summary = write(section_rows, "section_summary.tsv")
    pd.concat(spot_tables).to_csv(
        result_path("spatial", "spot_scores.tsv.gz"), sep="\t", index=False, float_format="%.4f"
    )

    wide_console()
    print("\nassociation with the neighbourhood (standardised regression coefficients, mean over sections)")
    by_covariate = association.groupby(["score", "covariate"]).agg(
        beta=("beta", "mean"),
        null=("beta_null_mean", "mean"),
        z_mean=("beta_z", "mean"),
        sections_positive=("beta_z", lambda z: int((z > 0).sum())),
    )
    print(by_covariate.round(3).to_string())
    print("\nscore against the distance to the nearest fibroblast-rich spot (mean over sections)")
    print(distance.groupby(["score", "distance"]).agg(mean_z=("mean_z", "mean"), null=("null_mean", "mean")).round(3))
    print("\nspatial autocorrelation over the six neighbours")
    print(summary.groupby("score")[["moran", "moran_null_mean", "moran_z"]].mean().round(3).to_string())
    log("[done]")


if __name__ == "__main__":
    main()
