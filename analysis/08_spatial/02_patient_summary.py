#!/usr/bin/env python
"""Spatial statistics with the patient as the unit.

The section-level statistics of 01_program_scores.py are averaged within a patient (two patients have two
sections): spatial autocorrelation, association with the neighbourhood, and the gradient of the score between
fibroblast-rich spots and the most distant myocardium, each next to the mean of its matched random gene sets.

Requires: spatial/section_summary.tsv, neighbourhood_association.tsv, distance_to_fibroblast_rich.tsv
Output:   spatial/patient_summary.tsv
"""

import pandas as pd

from hcmprog.config import param, result_path
from hcmprog.log import wide_console


def read(name: str) -> pd.DataFrame:
    return pd.read_csv(result_path("spatial", name), sep="\t")


def main() -> None:
    sections, neighbourhood, distance = (
        read("section_summary.tsv"),
        read("neighbourhood_association.tsv"),
        read("distance_to_fibroblast_rich.tsv"),
    )
    tables = []
    for score in param("spatial.patient_summary_scores"):
        table = (
            sections[sections.score == score]
            .groupby("patient")
            .agg(
                sections=("section", "nunique"),
                genes=("n_genes", "mean"),
                moran=("moran", "mean"),
                moran_null=("moran_null_mean", "mean"),
                moran_z=("moran_z", "mean"),
            )
        )
        for covariate in pd.unique(neighbourhood["covariate"]):
            rows = neighbourhood[(neighbourhood.score == score) & (neighbourhood.covariate == covariate)]
            by_patient = rows.groupby("patient").agg(
                beta=("beta", "mean"), null=("beta_null_mean", "mean"), z=("beta_z", "mean")
            )
            table[f"beta_{covariate}"] = by_patient["beta"]
            table[f"beta_null_{covariate}"] = by_patient["null"]
            table[f"beta_z_{covariate}"] = by_patient["z"]
        profile = distance[distance.score == score].copy()
        farthest = profile.groupby("section")["distance"].transform("max")
        near = (
            profile[profile.distance == 0].groupby("patient").agg(score=("mean_z", "mean"), null=("null_mean", "mean"))
        )
        far = (
            profile[profile.distance == farthest]
            .groupby("patient")
            .agg(score=("mean_z", "mean"), null=("null_mean", "mean"))
        )
        table["score_at_fibroblast_rich"] = near["score"]
        table["score_far"] = far["score"]
        table["gradient"] = near["score"] - far["score"]
        table["gradient_null"] = near["null"] - far["null"]
        table.insert(0, "score", score)
        tables.append(table.reset_index())
    patients = pd.concat(tables)
    patients.to_csv(result_path("spatial", "patient_summary.tsv"), sep="\t", index=False, float_format="%.4f")

    wide_console()
    for score, rows in patients.groupby("score", sort=False):
        print(
            f"\n{score}: patients {len(rows)}; "
            f"autocorrelation above random sets (z > 2) in {(rows.moran_z > 2).sum()}; "
            f"gradient steeper than random sets in {(rows.gradient > rows.gradient_null).sum()}"
        )
        print(
            rows[
                [
                    "patient",
                    "sections",
                    "genes",
                    "moran",
                    "moran_null",
                    "moran_z",
                    "gradient",
                    "gradient_null",
                ]
            ]
            .round(3)
            .to_string(index=False)
        )


if __name__ == "__main__":
    main()
