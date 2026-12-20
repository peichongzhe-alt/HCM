#!/usr/bin/env python
"""Source-data workbooks: one sheet per figure panel, copied from the tables written by the figure scripts.

Identifiers in column names and text cells are replaced by the names used in the paper, and the written workbooks
are read back cell by cell. Panels with more rows than a sheet should hold (single nuclei, spots) are written as
compressed text next to the workbook and listed on its first sheet.

Requires: every figure script
Outputs (tables/): Source_Data_Main_Figures.xlsx, Source_Data_Supplementary_Figures.xlsx, large panels as .tsv.gz
"""

from __future__ import annotations

import re
import sys

import pandas as pd

from hcmprog.config import param, result_dir, result_path
from hcmprog.public_names import clean_frame, scan_text_table
from hcmprog.workbook import MAX_SHEET_NAME, write_checked

WORKBOOKS = {
    "figures_main": "Source_Data_Main_Figures",
    "figures_supplementary": "Source_Data_Supplementary_Figures",
}


def natural_order(path) -> list:
    """Sort key that orders Figure2 before Figure10."""
    return [int(part) if part.isdigit() else part for part in re.split(r"(\d+)", path.stem)]


def build(figure_key: str, name: str) -> int:
    """Write one workbook; returns the number of problems."""
    max_rows = param("source_data.max_rows_per_sheet")
    panels = sorted((result_dir(figure_key, create=False) / "source_data").glob("*.tsv"), key=natural_order)
    sheets, large, contents, problems = {}, {}, [], {}
    for panel in panels:
        sheet = panel.stem.replace("SupplementaryFigure", "S")[:MAX_SHEET_NAME]
        table, left = clean_frame(pd.read_csv(panel, sep="\t", low_memory=False), sheet, strict=False)
        if left:
            problems[sheet] = left
        entry = {"panel": panel.stem, "rows": len(table), "columns": table.shape[1]}
        if len(table) > max_rows:
            file = f"{name}_{panel.stem}.tsv.gz"
            large[file] = table
            contents.append({**entry, "location": file})
        else:
            sheets[sheet] = table
            contents.append({**entry, "location": f"sheet {sheet}"})
    for sheet, left in problems.items():
        print("identifiers left after renaming |", name, "|", sheet, "|", left[:12])
    if problems:
        print(f"{name}: {len(problems)} panel(s) with identifiers that have no public name yet; nothing written")
        return len(problems)

    left = write_checked({"contents": pd.DataFrame(contents), **sheets}, result_path("tables", f"{name}.xlsx"))
    for sheet, cells in left.items():
        print("identifiers left in the workbook |", name, "|", sheet, "|", cells[:8])
    if left:
        print("the workbook was NOT replaced")
        return len(left)
    n_problems = 0
    for file, table in large.items():
        path = result_path("tables", file)
        table.to_csv(path, sep="\t", index=False)
        cells = scan_text_table(path)
        if cells:
            n_problems += 1
            print("identifiers left in the table |", file, "|", cells[:8])
    print(
        name,
        len(panels),
        "panels;",
        sum(entry["rows"] for entry in contents),
        "rows; read back: no identifiers",
    )
    return n_problems


def main() -> int:
    return 1 if sum(build(key, name) for key, name in WORKBOOKS.items()) else 0


if __name__ == "__main__":
    sys.exit(main())
