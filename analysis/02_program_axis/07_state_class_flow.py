#!/usr/bin/env python
"""Cardiomyocyte nuclei by donor group, annotated state and program class (table of the alluvial diagram).

Program classes: mechano-stress dominant (positive mechano-stress score above the homeostatic score), homeostatic
dominant (positive homeostatic score at least as large), neither.

Requires: display_tables/cm_nuclei_scores.tsv.gz, program_tables/flow_cardiomyocyte_program_class.tsv
Output:   program_tables/flow_cardiomyocyte_group_state_class.tsv
"""

import pandas as pd

from hcmprog.config import result_path
from hcmprog.scoring import program_class


def main() -> None:
    scores = pd.read_csv(result_path("display_tables", "cm_nuclei_scores.tsv.gz"), sep="\t", index_col=0)
    scores["program_class"] = program_class(scores["stress"], scores["homeostatic"])
    flow = scores.groupby(["group", "state", "program_class"]).size().rename("n").reset_index()
    flow.to_csv(result_path("program_tables", "flow_cardiomyocyte_group_state_class.tsv"), sep="\t", index=False)

    # the totals per group and class must equal the table written by 04_single_nucleus_tables.py
    by_class = pd.read_csv(result_path("program_tables", "flow_cardiomyocyte_program_class.tsv"), sep="\t")
    totals = flow.groupby(["group", "program_class"])["n"].sum().reset_index()
    both = totals.merge(by_class, left_on=["group", "program_class"], right_on=["disease", "program_class"])
    assert len(both) == len(by_class) and (both["n_x"] == both["n_y"]).all(), "totals differ between the two tables"

    print("nuclei", int(flow.n.sum()), "| donors", scores["donor"].nunique())
    print(flow.pivot_table(index=["group", "state"], columns="program_class", values="n", fill_value=0).to_string())
    by_state = flow.groupby(["state", "program_class"])["n"].sum().unstack()
    print(by_state.div(by_state.sum(1), axis=0).round(3).to_string())


if __name__ == "__main__":
    main()
