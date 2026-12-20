#!/usr/bin/env python
"""Program scores against the histological grade of cardiomyocyte areas (digital spatial profiling).

Whole-transcriptome areas of illumination of cardiomyocytes, each with the pathologist's grades of fibrosis and of
myocyte disarray: Q3-normalised log2 counts, genes standardised over areas, score = mean over the members. The
association of a score with a grade (Spearman over areas, over areas after removing the difference between
end-stage and myectomy specimens, and over patient means) is compared with 1,000 random gene sets matched on
chromosome and expression tenth.

Outputs (spatial/): geomx_grade_association.tsv, geomx_area_scores.tsv
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

from hcmprog.annotation import CHROMOSOMES, load_annotation
from hcmprog.config import input_path, param, result_path, seed
from hcmprog.genesets import all_program_genes, load_programs
from hcmprog.log import make_logger, wide_console
from hcmprog.matching import deciles, matched_sets
from hcmprog.stats import empirical_p, residualise

GRADE_STATISTICS = ("spearman_areas", "spearman_areas_stage_adjusted", "spearman_patient_means")
STAGE_STATISTICS = ("difference_end_stage_minus_myectomy",)


def normalised_expression(annotation) -> tuple[pd.DataFrame, np.ndarray, np.ndarray, np.ndarray]:
    """Areas of the primary set, and Q3-normalised log2 expression of the endogenous genes (genes x areas)."""
    counts = pd.read_csv(input_path("spatial_profiling.counts"), encoding="utf-8-sig")
    areas = pd.read_csv(input_path("spatial_profiling.areas"), sep="\t")
    areas = areas[areas["set"] == "primary"]
    counts = counts[counts["CodeClass"].astype(str).str.contains("Endogenous", case=False)].copy()
    area_ids = [area for area in areas["aoi"] if area in counts.columns]
    areas = areas.set_index("aoi").loc[area_ids]
    ensembl_of = {symbol: gene for gene, symbol in annotation["symbol"].items()}
    counts["ensembl_id"] = counts["TargetName"].map(ensembl_of)
    counts = counts.dropna(subset=["ensembl_id"]).drop_duplicates("ensembl_id")
    raw = counts[area_ids].astype(float).values
    q3 = np.quantile(raw, 0.75, axis=0)
    expression = np.log2(raw / q3 * q3.mean() + 1)
    chromosome = annotation.loc[counts["ensembl_id"].values, "chr"]
    # genes on chromosomes 1 to 22 and X above the lowest quarter of mean expression
    kept = chromosome.isin(CHROMOSOMES).values & (expression.mean(1) > np.quantile(expression.mean(1), 0.25))
    return areas, counts["ensembl_id"].values[kept], expression[kept], chromosome.values[kept]


def main() -> None:
    log = make_logger()
    rng = np.random.default_rng(seed())
    rules = param("spatial_profiling")
    sets, _, _, _ = load_programs()
    areas, genes, expression, chromosome = normalised_expression(load_annotation())
    decile = deciles(expression.mean(1))
    eligible = ~np.isin(genes, list(all_program_genes(sets)))
    spread = expression.std(1, keepdims=True)
    z = (expression - expression.mean(1, keepdims=True)) / np.where(spread > 0, spread, 1)
    row_of = {gene: i for i, gene in enumerate(genes)}

    stages = pd.read_csv(input_path("spatial_profiling.patient_stage"), sep="\t")
    stage_of = stages[stages["row"] == "patient"].set_index("patient")["stage_group"]
    patients = areas["patient"].values
    stage = np.array([stage_of.get(patient, "") for patient in patients])
    end_stage = np.array(["end_stage" in label for label in stage])
    log(
        "areas",
        len(areas),
        "patients",
        len(set(patients)),
        "genes",
        len(genes),
        "| end-stage areas",
        int(end_stage.sum()),
    )

    def numeric(column: str) -> np.ndarray:
        return pd.to_numeric(areas[column], errors="coerce").values.astype(float)

    variables = {
        "fibrosis grade": numeric("P_Fibrosis"),
        "disarray grade": numeric("P_Disarray"),
        "ejection fraction": numeric("Echo_LVEF"),
    }

    def grade_statistics(score: np.ndarray, grade: np.ndarray) -> tuple[float, float, float]:
        """Spearman over areas; the same after removing the stage difference from the ranks; over patient means."""
        known = np.isfinite(grade)
        score_rank, grade_rank = rankdata(score[known]), rankdata(grade[known])
        design = np.column_stack([np.ones(known.sum()), end_stage[known].astype(float)])
        score_residual, grade_residual = residualise(score_rank, design), residualise(grade_rank, design)
        adjusted = np.corrcoef(score_residual, grade_residual)[0, 1] if grade_residual.std() > 0 else np.nan
        by_patient = pd.DataFrame({"p": patients[known], "s": score[known], "y": grade[known]}).groupby("p").mean()
        over_patients = spearmanr(by_patient["s"], by_patient["y"])[0] if by_patient["y"].nunique() > 1 else np.nan
        return spearmanr(score[known], grade[known])[0], adjusted, over_patients

    def stage_difference(score: np.ndarray) -> tuple[float]:
        return (score[end_stage].mean() - score[~end_stage].mean(),)

    rows = []
    area_scores = pd.DataFrame(
        {
            "aoi": areas.index,
            "patient": patients,
            "stage": stage,
            "P_Fibrosis": variables["fibrosis grade"],
            "P_Disarray": variables["disarray grade"],
            "Echo_LVEF": variables["ejection fraction"],
        }
    )
    tests = [
        (name, GRADE_STATISTICS, lambda s, grade=grade: grade_statistics(s, grade)) for name, grade in variables.items()
    ]
    tests.append(("end-stage", STAGE_STATISTICS, stage_difference))
    for name in rules["gene_sets"]:
        members = np.array([row_of[gene] for gene in sets[name] if gene in row_of])
        if len(members) < rules["min_genes"]:
            continue
        score = z[members].mean(0)
        area_scores[name] = score
        random_sets = matched_sets(members, chromosome, decile, eligible, param("null_sets.spatial_profiling"), rng)
        null_scores = np.vstack([z[columns].mean(0) for columns in random_sets])
        for variable, statistics, compute in tests:
            observed = compute(score)
            null = np.array([compute(values) for values in null_scores])
            for j, statistic in enumerate(statistics):
                finite = null[:, j][np.isfinite(null[:, j])]
                rows.append(
                    {
                        "gene_set": name,
                        "n_genes": len(members),
                        "variable": variable,
                        "statistic": statistic,
                        "observed": observed[j],
                        "null_mean": finite.mean(),
                        "null_sd": finite.std(),
                        "z": (observed[j] - finite.mean()) / finite.std(),
                        "p_matched": empirical_p(observed[j], finite),
                    }
                )
    association = pd.DataFrame(rows)
    association.to_csv(
        result_path("spatial", "geomx_grade_association.tsv"), sep="\t", index=False, float_format="%.4f"
    )
    area_scores.to_csv(result_path("spatial", "geomx_area_scores.tsv"), sep="\t", index=False, float_format="%.4f")
    wide_console()
    print(association.round(3).to_string(index=False))
    log("[done]")


if __name__ == "__main__":
    main()
