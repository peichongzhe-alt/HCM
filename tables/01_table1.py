#!/usr/bin/env python
"""Table 1: members of the two programs with the broadest support.

Display only. Every cell is copied from the member evidence table, the pooled tissue estimate, the trend along the
path and the in silico deletion summary. Rows: members of the mechano-stress program supported by at least five of
eight lines of evidence, and members of the homeostatic program supported by at least four.

Requires: member_evidence/, disease_shift/, trajectory/
Outputs (tables/): Table1.tsv, Table1.md
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from hcmprog.config import input_path, param, result_path
from hcmprog.genesets import HOMEOSTATIC, STRESS

MINUS = "\u2212"
NOT_MEASURED, NOT_EVALUABLE = "n.m.", "n.e."
HEADER = [
    "Gene",
    "Member",
    "Co-variation with the program, two cohorts (*r*)",
    "Along the path (*ρ*)",
    "HCM in the main state (*t*)",
    "Myocardium, pooled *z* (cohorts in the same direction)",
    "Knock-in mice, 3; 18 weeks; mavacamten (*t*)",
    "Organoids, mavacamten; nifedipine (*t*)",
    "In silico deletion (shift × 10^3^)",
    "ClinGen, definitive or strong",
]
CAPTION = "**Table 1 | Members of the two programs with the broadest support**"
SECTIONS = ("*Mechano-stress program*", "*Homeostatic program*")
NOTE = (
    "Members of the mechano-stress program supported by at least five of eight lines of evidence, and members of the "
    "homeostatic program supported by at least four (Supplementary Table 10 lists all members). "
    "Co-variation: correlation of the gene with the mean of the other members inside donors, discovery cohort; second "
    "cohort. Along the path: median over donors of the partial Spearman correlation with pseudotime given library "
    "size. HCM in the main state: moderated *t* of HCM against non-failing donors in nuclei of the main ventricular "
    "state. Myocardium: random-effects estimate over four tissue cohorts, with the number of cohorts in which the gene "
    "changes in the direction of its program at *P* < 0.05 over the number in which it was tested. "
    "Mouse and organoid columns: moderated *t*; n.m., not measured or no one-to-one orthologue. In silico deletion: "
    "median over 25 held-out patients of the shift of the cardiomyocyte state towards non-failing donors beyond "
    "matched control genes; n.e., not evaluable. "
    "ClinGen: gene–disease validity for a cardiomyopathy or a skeletal myopathy."
)
TABLE_COLUMNS = [
    "program", "symbol", "published_marker", "n_lines", "r_own_program_discovery", "r_own_program_liu", "t_vCM1_HCM",
    "z_tissue", "tissue_cohorts_concordant", "tissue_cohorts_measured", "t_knockin_3wk", "t_knockin_18wk",
    "t_mavacamten_knockin", "t_organoid_mavacamten", "t_organoid_nifedipine", "rho_path", "q_path", "ko_shift",
    "clingen_cardiomyopathy", "clingen_skeletal_myopathy",
]  # fmt: skip


def signed_one_decimal(value: float, missing: str = NOT_MEASURED, scale: float = 1.0) -> str:
    """A statistic with sign and one decimal; values that round to zero are written without sign."""
    if pd.isna(value):
        return missing
    value = value * scale
    return "0.0" if abs(value) < 0.05 else f"{value:+.1f}".replace("-", MINUS)


def two_decimals(value: float) -> str:
    if pd.isna(value):
        return NOT_MEASURED
    return "0.00" if abs(value) < 0.005 else f"{value:.2f}".replace("-", MINUS)


def clingen_label(row) -> str:
    if row.clingen_cardiomyopathy:
        return "Cardiomyopathy"
    return "Skeletal myopathy" if row.clingen_skeletal_myopathy else "–"


def member_kind(row) -> str:
    """Published marker, or new member (a term for the mechano-stress program only)."""
    if row.published_marker:
        return "published marker"
    return "new" if row.program == STRESS else "–"


def markdown_row(row) -> list[str]:
    t = signed_one_decimal
    return [
        f"*{row.symbol}*",
        member_kind(row),
        f"{two_decimals(row.r_own_program_discovery)}; {two_decimals(row.r_own_program_liu)}",
        two_decimals(row.rho_path),
        t(row.t_vCM1_HCM),
        f"{t(row.z_tissue)} ({int(row.tissue_cohorts_concordant)}/{int(row.tissue_cohorts_measured)})",
        f"{t(row.t_knockin_3wk)}; {t(row.t_knockin_18wk)}; {t(row.t_mavacamten_knockin)}",
        f"{t(row.t_organoid_mavacamten)}; {t(row.t_organoid_nifedipine)}",
        t(row.ko_shift, missing=NOT_EVALUABLE, scale=1e3),
        clingen_label(row),
    ]


def load_members() -> pd.DataFrame:
    """Member evidence with the pooled tissue estimate, the trend along the path and the in silico deletion shift."""
    rules = param("table1")
    members = pd.read_csv(result_path("member_evidence", "member_evidence.tsv"), sep="\t")
    pooled = pd.read_csv(result_path("disease_shift", "tissue_meta_gene_level.tsv.gz"), sep="\t").set_index(
        "ensembl_id"
    )
    members["z_tissue"] = members["ensembl_id"].map(pooled["z"])
    trend = pd.read_csv(result_path("trajectory", "pseudotime_gene_donor_trend.tsv.gz"), sep="\t")
    trend = trend.drop_duplicates("ensembl_id").set_index("ensembl_id")
    members["rho_path"] = members["ensembl_id"].map(trend["median_rho"])
    members["q_path"] = members["ensembl_id"].map(trend["q_signed_rank"])
    deletion = pd.read_csv(input_path("in_silico_deletion.program_summary"), sep="\t")
    deletion = deletion[deletion["n_valid"] >= rules["min_patients_deletion"]]
    shift = {(row.program, row.target): row.median_excess for row in deletion.itertuples()}
    members["ko_shift"] = [shift.get(key, np.nan) for key in zip(members["program"], members["ensembl_id"])]
    return members


def main() -> None:
    rules = param("table1")
    members = load_members()
    order = ["n_lines", "r_own_program_discovery"]
    stress = members[(members.program == STRESS) & (members.n_lines >= rules["min_lines_stress"])]
    stress = stress.sort_values(order, ascending=False)
    homeostatic = members[(members.program == HOMEOSTATIC) & (members.n_lines >= rules["min_lines_homeostatic"])]
    homeostatic = homeostatic.sort_values(order, ascending=False)

    lines = [CAPTION, "", "| " + " | ".join(HEADER) + " |", "|" + "---|" * len(HEADER)]
    for section, rows in zip(SECTIONS, (stress, homeostatic)):
        lines.append("| " + section + " |" + "  |" * (len(HEADER) - 1))
        lines += ["| " + " | ".join(markdown_row(row)) + " |" for row in rows.itertuples()]
    lines += ["", NOTE]
    result_path("tables", "Table1.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    pd.concat([stress, homeostatic])[TABLE_COLUMNS].to_csv(result_path("tables", "Table1.tsv"), sep="\t", index=False)
    print(
        "Table 1 rows:",
        len(stress),
        "+",
        len(homeostatic),
        "|",
        ", ".join(stress.symbol),
        "||",
        ", ".join(homeostatic.symbol),
    )


if __name__ == "__main__":
    main()
