#!/usr/bin/env python
"""One row per member of the mechano-stress and homeostatic programs with every line of evidence.

Assembles the per-gene results of the earlier steps; no new statistic is computed. Eight lines of evidence are
recorded for every member, and `n_lines` counts those in which the gene behaves as its program does:

  covaries_within_donors        co-variation with its program in at least 90% of donors
  replicates_second_cohort      the same sign in the second cohort
  disease_shift_within_state    change in the main state in hypertrophic cardiomyopathy (FDR < 0.05)
  tissue_cohorts                change in at least three of four tissue cohorts and in none in the opposite direction
  knockin_both_ages             |t| > 2 in knock-in mice at both ages
  reduced_contraction_organoid  |t| > 2 in the opposite direction for both drugs in organoids
  myosin_inhibition_in_vivo     the same for mavacamten in mice
  clingen_muscle_disease        definitive or strong ClinGen classification for a cardiomyopathy or skeletal myopathy

Requires: program_axis/, disease_shift/, perturbation/, spatial/, curated_genes/
Output:   member_evidence/member_evidence.tsv
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from hcmprog.annotation import load_annotation
from hcmprog.config import input_path, param, result_path
from hcmprog.genesets import HOMEOSTATIC, STRESS, load_programs
from hcmprog.log import wide_console

MAIN_STATE_ANALYSIS = "discovery pseudobulk, vCM1 nuclei, unadjusted"
ALL_NUCLEI_ANALYSIS = "discovery pseudobulk, all nuclei, unadjusted"
#: contrast of the perturbation tables -> suffix of the columns of this table
CONTRAST_NAME = {
    "knockin_vs_wildtype_3wk": "knockin_3wk",
    "knockin_vs_wildtype_18wk": "knockin_18wk",
    "knockin_vs_wildtype_24wk": "knockin_24wk",
    "mavacamten_vs_untreated_knockin": "mavacamten_knockin",
    "mavacamten_knockin_vs_wildtype": "mavacamten_knockin_vs_wildtype",
    "organoid_mavacamten_vs_DMSO": "organoid_mavacamten",
    "organoid_nifedipine_vs_DMSO": "organoid_nifedipine",
}
CLINGEN_ORDER = [
    "Definitive",
    "Strong",
    "Moderate",
    "Limited",
    "Disputed",
    "Refuted",
    "No Known Disease Relationship",
]


def read(key: str, name: str, **options) -> pd.DataFrame:
    return pd.read_csv(result_path(key, name), sep="\t", **options)


def add_covariation(table: pd.DataFrame, is_stress: np.ndarray) -> None:
    """Leave-one-out correlation with the own and with the opposite program, in both cohorts."""
    for tag in param("cohorts"):
        genes = read("program_axis", f"{tag}_gene_association.tsv").drop_duplicates("ensembl_id")
        genes = genes.set_index("ensembl_id").reindex(table.index)
        table[f"r_own_program_{tag}"] = np.where(is_stress, genes["r_MP5"], genes["r_MP4"])
        table[f"r_opposite_program_{tag}"] = np.where(is_stress, genes["r_MP4"], genes["r_MP5_other"])
        table[f"frac_donors_positive_{tag}"] = np.where(is_stress, genes["frac_pos_MP5"], genes["frac_pos_MP4"])
        table[f"n_donors_{tag}"] = genes["n_donors"]
    gradient = read("program_axis", "discovery_gene_by_score_decile.tsv").drop_duplicates("ensembl_id")
    gradient = gradient.set_index("ensembl_id").reindex(table.index)
    for column in ("top_minus_bottom_decile", "donors_rising", "donors_falling"):
        table[column] = gradient[column]


def add_disease_contrasts(table: pd.DataFrame, sign: np.ndarray) -> None:
    """Moderated statistics in the donor pseudobulk and in the tissue cohorts."""
    members = read("disease_shift", "member_gene_level.tsv")

    def of_analysis(analysis: str, contrast: str | None = None) -> pd.DataFrame:
        rows = members[members["analysis"] == analysis]
        if contrast is not None:
            rows = rows[rows["contrast"] == contrast]
        return rows.drop_duplicates("ensembl_id").set_index("ensembl_id").reindex(table.index)

    pseudobulk = (
        (MAIN_STATE_ANALYSIS, "HCM_vs_NF", "vCM1_HCM"),
        (MAIN_STATE_ANALYSIS, "DCM_vs_NF", "vCM1_DCM"),
        (ALL_NUCLEI_ANALYSIS, "HCM_vs_NF", "allCM_HCM"),
    )
    for analysis, contrast, name in pseudobulk:
        rows = of_analysis(analysis, contrast)
        table[f"t_{name}"], table[f"fdr_{name}"], table[f"logFC_{name}"] = (
            rows["t"],
            rows["adj.P.Val"],
            rows["logFC"],
        )
    cohorts = sorted(a for a in members["analysis"].unique() if a.startswith("tissue"))
    for i, analysis in enumerate(cohorts, 1):
        rows = of_analysis(analysis)
        table[f"t_tissue_{i}"], table[f"p_tissue_{i}"] = rows["t"], rows["P.Value"]
    t = table[[f"t_tissue_{i}" for i in range(1, len(cohorts) + 1)]].values
    p = table[[f"p_tissue_{i}" for i in range(1, len(cohorts) + 1)]].values
    table["tissue_cohorts_measured"] = np.isfinite(t).sum(1)
    table["tissue_cohorts_concordant"] = ((np.sign(t) == sign[:, None]) & (p < 0.05)).sum(1)
    table["tissue_cohorts_discordant"] = ((np.sign(t) == -sign[:, None]) & (p < 0.05)).sum(1)


def add_perturbations(table: pd.DataFrame) -> None:
    """Moderated t of every contrast of the perturbation series (mouse genes through their orthologue)."""
    effects = read("perturbation", "member_effects.tsv")
    ensembl_of = {symbol: gene for gene, symbol in zip(table.index, table["symbol"])}
    for contrast, name in CONTRAST_NAME.items():
        rows = effects[(effects["contrast"] == contrast) & effects["gene_set"].isin([STRESS, HOMEOSTATIC])].copy()
        rows["ensembl_id"] = rows["human"].map(ensembl_of)
        rows = rows.dropna(subset=["ensembl_id"]).sort_values("P.Value").drop_duplicates("ensembl_id")
        rows = rows.set_index("ensembl_id").reindex(table.index)
        table[f"t_{name}"], table[f"fdr_{name}"] = rows["t"], rows["adj.P.Val"]
        if name == "knockin_18wk":
            table["mouse_orthologue"] = rows["symbol"]


def add_clingen(table: pd.DataFrame) -> None:
    """Best ClinGen classification of every member and membership of the curated disease sets."""
    rows = read("curated_genes", "clingen_rows_of_program_members.tsv")
    rows["order"] = rows["classification"].map({name: i for i, name in enumerate(CLINGEN_ORDER)}).fillna(9)
    best = (
        rows.sort_values("order")
        .groupby("gene")
        .agg(
            clingen_best=("classification", "first"),
            clingen_disease=("disease", "first"),
            clingen_all=("classification", lambda v: "; ".join(f"{a}" for a in v)),
            clingen_diseases=("disease", lambda v: "; ".join(dict.fromkeys(v))),
        )
    )
    for column in best.columns:
        table[column] = table["symbol"].map(best[column])
    sets = read("curated_genes", "reference_gene_sets.tsv")
    cardiomyopathy = set(sets.loc[sets["set"] == "cardiomyopathy, definitive or strong", "gene"])
    skeletal = set(sets.loc[sets["set"] == "skeletal myopathy, definitive or strong", "gene"])
    table["clingen_cardiomyopathy"] = table["symbol"].isin(cardiomyopathy)
    table["clingen_skeletal_myopathy"] = table["symbol"].isin(skeletal)
    table["clingen_muscle_disease"] = table["clingen_cardiomyopathy"] | table["clingen_skeletal_myopathy"]


def add_drug_interactions(table: pd.DataFrame) -> None:
    """Approved drugs that interact with a member (DGIdb)."""
    columns = ["gene_name", "drug_name", "approved", "interaction_type", "interaction_score"]
    drugs = pd.read_csv(input_path("priors.dgidb_interactions"), sep="\t", dtype=str, usecols=columns)
    approved = drugs["approved"].str.upper() == "TRUE"
    drugs = drugs[drugs["gene_name"].isin(set(table["symbol"])) & approved & drugs["drug_name"].notna()].copy()
    drugs["score"] = pd.to_numeric(drugs["interaction_score"], errors="coerce")
    per_gene = (
        drugs.sort_values("score", ascending=False)
        .groupby("gene_name")
        .agg(
            n_approved_drugs=("drug_name", "nunique"),
            approved_drugs_top=("drug_name", lambda v: "; ".join(list(dict.fromkeys(v))[:4])),
            typed_interactions=(
                "interaction_type",
                lambda v: "; ".join(sorted({x for x in v if isinstance(x, str) and x not in ("NULL", "")})),
            ),
        )
    )
    for column in per_gene.columns:
        table[column] = table["symbol"].map(per_gene[column])
    table["n_approved_drugs"] = table["n_approved_drugs"].fillna(0).astype(int)


def lines_of_evidence(table: pd.DataFrame, sign: np.ndarray) -> pd.DataFrame:
    rules = param("member_evidence")
    t_min, fdr = rules["min_abs_t"], rules["max_fdr"]
    lines = pd.DataFrame(index=table.index)
    lines["covaries_within_donors"] = (table["r_own_program_discovery"] > 0) & (
        table["frac_donors_positive_discovery"] >= rules["min_fraction_donors"]
    )
    lines["replicates_second_cohort"] = table["r_own_program_liu"] > 0
    lines["disease_shift_within_state"] = (np.sign(table["t_vCM1_HCM"]) == sign) & (table["fdr_vCM1_HCM"] < fdr)
    lines["tissue_cohorts"] = (table["tissue_cohorts_concordant"] >= rules["min_concordant_cohorts"]) & (
        table["tissue_cohorts_discordant"] == 0
    )
    lines["knockin_both_ages"] = (sign * table["t_knockin_3wk"] > t_min) & (sign * table["t_knockin_18wk"] > t_min)
    lines["reduced_contraction_organoid"] = (sign * table["t_organoid_mavacamten"] < -t_min) & (
        sign * table["t_organoid_nifedipine"] < -t_min
    )
    lines["myosin_inhibition_in_vivo"] = sign * table["t_mavacamten_knockin"] < -t_min
    lines["clingen_muscle_disease"] = table["clingen_muscle_disease"]
    return lines.astype(bool)


def main() -> None:
    annotation = load_annotation()
    sets, symbol, markers, _ = load_programs()
    rows = [
        {
            "program": program,
            "rank": rank,
            "ensembl_id": gene,
            "symbol": symbol.get(gene, gene),
            "chr": annotation["chr"].get(gene, ""),
            "biotype": annotation["biotype"].get(gene, ""),
            "published_marker": gene in markers,
        }
        for program in (STRESS, HOMEOSTATIC)
        for rank, gene in enumerate(sets[program], 1)
    ]
    table = pd.DataFrame(rows).set_index("ensembl_id")
    is_stress = (table["program"] == STRESS).values
    sign = np.where(is_stress, 1.0, -1.0)  # expected direction in disease and under load

    add_covariation(table, is_stress)
    specificity = read("spatial", "member_cell_type_specificity.tsv", index_col=0).reindex(table.index)
    table["cm_over_max_stromal"], table["cm_restricted"] = (
        specificity["cm_over_max_stromal"],
        specificity["cm_restricted"],
    )
    add_disease_contrasts(table, sign)
    add_perturbations(table)
    add_clingen(table)
    add_drug_interactions(table)
    lines = lines_of_evidence(table, sign)
    for name in lines.columns:
        table["line_" + name] = lines[name]
    table["n_lines"] = lines.sum(1)

    table = table.reset_index().sort_values(
        ["program", "n_lines", "r_own_program_discovery"], ascending=[False, False, False]
    )
    table.to_csv(result_path("member_evidence", "member_evidence.tsv"), sep="\t", index=False, float_format="%.4g")

    wide_console()
    for program in (STRESS, HOMEOSTATIC):
        members = table[table.program == program]
        per_line = "; ".join(f"{c[5:]} {int(members[c].sum())}" for c in members.columns if c.startswith("line_"))
        print(f"\n===== {program}: {len(members)} members")
        print("members per line of evidence:", per_line)
        counts = members.n_lines.value_counts().sort_index(ascending=False)
        print("n_lines distribution:", ", ".join(f"{k}:{v}" for k, v in counts.items()))
    print("[done]")


if __name__ == "__main__":
    main()
