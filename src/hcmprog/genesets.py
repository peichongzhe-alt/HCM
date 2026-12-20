"""Gene sets of the study: the eight recurrent programs, the published marker list and the functional modules.

Identifiers
-----------
The recurrent programs keep the identifiers they received when they were derived (``MP_1`` to ``MP_8``, MP for
meta-program). Two of them are the subject of the paper, and the first is split by the published marker list:

==============  ==========================================================================
``MP_5``        mechano-stress program (50 genes)
``MP5_listed``  its members on the list of 110 published state and stress markers (16 genes)
``MP5_other``   its members off that list, the "new members" of the paper (34 genes)
``MP_4``        homeostatic program
``MP_1``        positional program (chromosomes 1, 17, 19 and 22)
``MP_2``        positional program (chromosome 4)
==============  ==========================================================================

Result tables use these identifiers in column names and cell values; figures and tables translate them.
"""

from __future__ import annotations

import pandas as pd

from hcmprog.config import resource_path

STRESS = "MP_5"
STRESS_LISTED = "MP5_listed"
STRESS_NEW = "MP5_other"
HOMEOSTATIC = "MP_4"
POSITIONAL_GC_RICH = "MP_1"
POSITIONAL_CHR4 = "MP_2"

PROGRAM_LABEL = {STRESS: "mechano-stress program", HOMEOSTATIC: "homeostatic program"}


def load_program_table() -> pd.DataFrame:
    """The 8 x 50 program members in rank order (columns ``MP``, ``ensembl_id``, ``rank``, ``symbol``)."""
    table = pd.read_csv(resource_path("recurrent_programs.tsv"), sep="\t")
    return table.sort_values(["MP", "rank"])


def load_markers() -> pd.DataFrame:
    """The published cardiomyocyte state and stress markers (columns ``ensembl_id``, ``symbol``, ``sources``)."""
    return pd.read_csv(resource_path("published_markers.tsv"), sep="\t")


def load_modules() -> dict[str, list[str]]:
    """Functional modules fixed before the analysis: name -> Ensembl identifiers, in file order."""
    table = pd.read_csv(resource_path("functional_modules.tsv"), sep="\t")
    return {name: list(rows["ensembl_id"]) for name, rows in table.groupby("module", sort=False)}


def load_programs() -> tuple[dict[str, list[str]], dict[str, str], set[str], dict[str, list[str]]]:
    """Gene sets used throughout the analysis.

    Returns
    -------
    sets     name -> Ensembl identifiers in rank order: the eight programs and the two halves of the
             mechano-stress program (``MP5_listed``, ``MP5_other``)
    symbol   Ensembl identifier -> gene symbol, for program members
    markers  Ensembl identifiers of the published markers
    modules  name -> Ensembl identifiers of the functional modules
    """
    table = load_program_table()
    sets = {name: list(rows["ensembl_id"]) for name, rows in table.groupby("MP")}
    symbol = dict(zip(table["ensembl_id"], table["symbol"]))
    markers = set(load_markers()["ensembl_id"])
    sets[STRESS_LISTED] = [gene for gene in sets[STRESS] if gene in markers]
    sets[STRESS_NEW] = [gene for gene in sets[STRESS] if gene not in markers]
    return sets, symbol, markers, load_modules()


def all_program_genes(sets: dict[str, list[str]]) -> set[str]:
    """Members of any of the eight recurrent programs."""
    return {gene for name, genes in sets.items() if name.startswith("MP_") for gene in genes}


def member_class(sets: dict[str, list[str]]) -> dict[str, str]:
    """Ensembl identifier -> ``stress_new``, ``stress_listed`` or ``homeostatic`` for members of the two programs."""
    classes = {gene: "stress_new" for gene in sets[STRESS_NEW]}
    classes.update({gene: "stress_listed" for gene in sets[STRESS_LISTED]})
    classes.update({gene: "homeostatic" for gene in sets[HOMEOSTATIC]})
    return classes
