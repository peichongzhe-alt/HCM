"""Writing the supplementary workbooks with the names of the paper, and checking what was written."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from hcmprog.public_names import clean_frame, scan_workbook

MAX_SHEET_NAME = 31  # limit of the workbook format


def clean_sheets(sheets: dict[str, pd.DataFrame]) -> tuple[dict[str, pd.DataFrame], dict[str, list[str]]]:
    """Public names in the column names and text cells of every sheet; returns (sheets, identifiers left)."""
    cleaned, problems = {}, {}
    for name, table in sheets.items():
        assert len(name) <= MAX_SHEET_NAME, name
        cleaned[name], left = clean_frame(table, name, strict=False)
        if left:
            problems[name] = left
    return cleaned, problems


def write_checked(sheets: dict[str, pd.DataFrame], path: Path) -> dict[str, list[str]]:
    """Write the sheets to a temporary workbook, read it back cell by cell and replace `path` only if it is clean.

    Returns {sheet: cells that still hold an identifier}; empty if the workbook was written.
    """
    building = path.with_name(path.stem + ".building.xlsx")
    with pd.ExcelWriter(building, engine="openpyxl") as writer:
        for name, table in sheets.items():
            table.to_excel(writer, sheet_name=name, index=False)
    left = scan_workbook(building)
    if not left:
        building.replace(path)
    return left
