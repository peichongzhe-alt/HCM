"""Names used in the paper for the identifiers of the analysis tables.

Result tables carry identifiers (``MP_5``, ``MP5_other``, ``vCM1``, ``CM_high`` ...). The supplementary tables and
the source-data workbooks show the names of the paper instead. Both workbooks are built with this module, so that
an identifier cannot stay in one of them unnoticed:

``clean_frame(table, sheet)``  column names and text cells of a table, identifiers replaced by names
``scan_workbook(path)``        a written ``.xlsx`` read back cell by cell -> {sheet: [cells that still hold one]}
``scan_text_table(path)``      the same for a tab-separated text table

Text columns are recognised by their values, not by their dtype (pandas stores text as ``object`` or as ``str``
depending on the release).
"""

from __future__ import annotations

import gzip
import html
import re
import zipfile

import pandas as pd

from hcmprog.config import resource_path

# ---- vocabulary --------------------------------------------------------------------------------------------------
#: identifiers that stand as a whole token inside a cell -> name used in the paper
TOKENS = {
    "MP5_associated_100": "100 genes that follow the mechano-stress score",
    "MP4_associated_100": "100 genes that follow the homeostatic score",
    "MP5_other": "mechano-stress, new members",
    "MP5_offlist": "mechano-stress, new members",
    "MP5_listed": "mechano-stress, published markers",
    "MP_5": "mechano-stress program",
    "MP5": "mechano-stress program",
    "MP_4": "homeostatic program",
    "MP4": "homeostatic program",
    "MP_1": "program 1 (positional)",
    "MP_2": "program 2 (positional)",
    "MP_3": "program 3",
    "MP_6": "program 6",
    "MP_7": "program 7",
    "MP_8": "program 8",
    "vCM1": "main state",
    "vCM2": "second state",
    "vCM3_stressed": "stressed state",
    "vCM3": "stressed state",
    "vCM4": "fourth state",
    "vCM5": "fifth state",
    "CM_high": "cardiomyocytes, top third of the score",
    "CM_mid": "cardiomyocytes, middle third",
    "CM_low": "cardiomyocytes, bottom third",
    "stress_listed": "mechano-stress, published marker",
    "stress_new": "mechano-stress, new member",
    "M1_without_program_genes": "sarcomere contraction outside the program",
    "markers_outside_MP5": "published markers outside the mechano-stress program",
}
#: identifier inside a column name or a longer identifier -> its form in a public column name (applied in order)
IDENTIFIER_RULES = [
    (r"MP5x", "stress_program_beyond_random"),
    (r"MP4x", "homeostatic_program_beyond_random"),
    (r"MP5_other|MP5_offlist", "stress_new_members"),
    (r"MP5_listed", "stress_published_markers"),
    (r"MP_?5", "stress_program"),
    (r"MP_?4", "homeostatic_program"),
    (r"MP_?([123678])", r"program_\1"),
    (r"vCM1", "main_state"),
    (r"vCM2", "second_state"),
    (r"vCM3(?:_stressed)?", "stressed_state"),
    (r"vCM4", "fourth_state"),
    (r"vCM5", "fifth_state"),
    (r"stress_listed(?![A-Za-z0-9_])", "stress_published_marker"),
    (r"stress_new(?![A-Za-z0-9_])", "stress_new_member"),
]
THIRD_NAME = {"high": "top", "mid": "middle", "low": "bottom"}
#: sheets whose `sources` column names the states of the atlases the markers were taken from; these names stay
SOURCE_SHEETS = ("2b published markers",)
MARKER_SOURCES = {
    "Kanemaru2023_HeartGlobal:": "Kanemaru 2023, marker of state ",
    "Chaffin2022_ST11:": "Chaffin 2022, Supplementary Table 11, marker of sub-cluster ",
}


# ---- data sets ---------------------------------------------------------------------------------------------------
def _dataset_uses() -> tuple[dict[str, str], dict[str, str]]:
    """Use of every data set in this study, by identifier in the register and by cohort key of the configuration."""
    datasets = pd.read_csv(resource_path("datasets.tsv"), sep="\t", dtype=str)
    by_register = datasets.dropna(subset=["register_id"]).set_index("register_id")["use_in_this_study"].to_dict()
    by_key = datasets.dropna(subset=["cohort_key"]).set_index("cohort_key")["use_in_this_study"].to_dict()
    return by_register, by_key


DATASET_USE, COHORT_USE = _dataset_uses()

# ---- patterns ----------------------------------------------------------------------------------------------------
_BEFORE, _AFTER = r"(?<![A-Za-z0-9_])", r"(?![A-Za-z0-9_])"
_TOKEN = re.compile(
    _BEFORE + "(" + "|".join(re.escape(k) for k in sorted(TOKENS, key=len, reverse=True)) + ")" + _AFTER
)
#: sample identifiers of the input tables carry the identifier of the data set in the register as a prefix
_REGISTER_ID = r"HCM_D\d+"
_REGISTER_WITH_SAMPLES = re.compile(_REGISTER_ID + r"\s*\(([^)]*)\)")  # 'ID (Donor 5, AS 4, HCM 5)' -> the samples
_REGISTER_PREFIX = re.compile(_REGISTER_ID + r":(?=\S)")  # 'ID:CL0412' -> the sample name of the study
_REGISTER = re.compile(_REGISTER_ID)
#: cohort keys of the configuration, which label the rows of a cohort in some result tables
_COHORT_KEY = _BEFORE + "(" + "|".join(re.escape(k) for k in sorted(COHORT_USE, key=len, reverse=True)) + ")" + _AFTER
_COHORT_WITH_SAMPLES = re.compile(_COHORT_KEY + r"\s*\(([^)]*)\)")  # 'key (Donor 5, AS 4, HCM 5)' -> the samples
_COHORT = re.compile(_COHORT_KEY)
_MODULE = re.compile(_BEFORE + r"M\d+_([a-z][a-z_]*)" + _AFTER)  # 'M7_oxidative_phosphorylation' -> the words
_STATE = re.compile(r"(?<![A-Za-z0-9])vCM\d")
#: anything that is still an identifier after cleaning (also used on the written workbooks)
_LEFT = re.compile(
    r"(?<![A-Za-z0-9])(?:[Mm][Pp]_?\d|vCM\d|CM_(?:high|low|mid)"
    + _AFTER
    + r"|stress_(?:listed|new)"
    + _AFTER
    + r"|M\d+_[a-z])|"
    + _REGISTER_ID
    + "|"
    + _COHORT_KEY
    + r"|_offlist"
)
_ANY = re.compile(_LEFT.pattern + r"|^Unknown$")


# ---- cleaning ----------------------------------------------------------------------------------------------------
def clean_identifier(name: str) -> str:
    """Identifier form of the names (column names, and identifiers that sit inside a longer identifier)."""
    for pattern, replacement in IDENTIFIER_RULES:
        name = re.sub(pattern, replacement, name)
    return re.sub(r"CM_(high|mid|low)(?![A-Za-z0-9_])", lambda m: THIRD_NAME[m.group(1)] + "_third", name)


def clean_column_name(name) -> str:
    name = clean_identifier(str(name))
    return re.sub(r"(?<![A-Za-z])listed(?![A-Za-z])", "published_marker", name)


def clean_value(value: str, state_column: bool = False) -> str:
    """One text cell."""
    if state_column and value == "Unknown":
        return "unassigned"
    value = _REGISTER_WITH_SAMPLES.sub(r"\1", value)
    value = _REGISTER_PREFIX.sub("", value)
    value = _REGISTER.sub(lambda m: DATASET_USE.get(m.group(0), m.group(0)), value)
    value = _COHORT_WITH_SAMPLES.sub(r"\2", value)
    value = _COHORT.sub(lambda m: COHORT_USE[m.group(1)], value)
    value = _TOKEN.sub(lambda m: TOKENS[m.group(1)], value)
    value = _MODULE.sub(lambda m: m.group(1).replace("_", " "), value)
    if _LEFT.search(value):  # an identifier inside a longer identifier, for example r_MP5_exon_prop
        value = clean_identifier(value)
    return value


def clean_source(value: str) -> str:
    """Sources of a published marker, written out; the state names of the atlases are kept."""
    parts = []
    for source in [part.strip() for part in value.split(";") if part.strip()]:
        if source == "fixed":
            parts.append("canonical stress marker, fixed before the analysis")
            continue
        for prefix, text in MARKER_SOURCES.items():
            if source.startswith(prefix):
                parts.append(text + source[len(prefix) :])
                break
        else:
            raise ValueError(f"unknown source of a published marker: {source!r}")
    return "; ".join(parts)


def text_values(column: pd.Series) -> list[str] | None:
    """Distinct text values of a column, whatever the dtype (None for a column without text)."""
    types = pd.api.types
    if types.is_numeric_dtype(column) or types.is_bool_dtype(column) or types.is_datetime64_any_dtype(column):
        return None
    values = [value for value in pd.unique(column.dropna()) if isinstance(value, str)]
    return values or None


def frame_codes(table: pd.DataFrame, sheet: str = "") -> list[str]:
    """Identifiers left in the column names and text cells of a table."""
    left = [str(name) for name in table.columns if _LEFT.search(str(name))]
    for name in table.columns:
        for value in text_values(table[name]) or []:
            checked = _STATE.sub("", value) if sheet in SOURCE_SHEETS else value
            if _LEFT.search(checked):
                left.append(value)
    return sorted(set(left))


def clean_frame(table: pd.DataFrame, sheet: str = "", strict: bool = True):
    """Copy of a table with public column names and public names in every text cell.

    Raises if an identifier is left; with ``strict=False`` returns (table, list of what is left), so that a build can
    report every sheet at once.
    """
    table = table.copy()
    table.columns = [clean_column_name(name) for name in table.columns]
    repeated = table.columns[table.columns.duplicated()].tolist()
    assert not repeated, (sheet, "duplicated column names", repeated)
    for name in table.columns:
        values = text_values(table[name])
        if values is None:
            continue
        if sheet in SOURCE_SHEETS:
            renamed = {value: clean_source(value) for value in values} if name == "sources" else {}
        else:
            is_state_column = any(_STATE.search(value) for value in values)
            renamed = {value: clean_value(value, is_state_column) for value in values if _ANY.search(value)}
        renamed = {old: new for old, new in renamed.items() if new != old}
        if renamed:
            table[name] = table[name].map(lambda value: renamed.get(value, value)).astype(object)
    left = frame_codes(table, sheet)
    if not strict:
        return table, left
    assert not left, (sheet, "identifiers left", left[:10])
    return table


# ---- reading written files back ----------------------------------------------------------------------------------
def scan_workbook(path) -> dict[str, list[str]]:
    """Identifiers in a written ``.xlsx``: {sheet: [cell strings that still hold one]} (empty: clean).

    Reads the XML directly, inline strings as well as the shared-string table.
    """
    found: dict[str, list[str]] = {}
    with zipfile.ZipFile(path) as archive:
        workbook = archive.read("xl/workbook.xml").decode("utf-8")
        shared = []
        if "xl/sharedStrings.xml" in archive.namelist():
            strings = archive.read("xl/sharedStrings.xml").decode("utf-8")
            shared = [
                html.unescape("".join(re.findall(r"<t[^>]*>([^<]*)</t>", item)))
                for item in re.findall(r"<si>(.*?)</si>", strings, re.S)
            ]
        relations = archive.read("xl/_rels/workbook.xml.rels").decode("utf-8")
        target = dict(re.findall(r'<Relationship [^>]*?Id="([^"]+)"[^>]*?Target="([^"]+)"', relations))
        target.update(
            {i: t for t, i in re.findall(r'<Relationship [^>]*?Target="([^"]+)"[^>]*?Id="([^"]+)"', relations)}
        )
        sheets = re.findall(r'<sheet [^>]*?name="([^"]+)"[^>]*?r:id="([^"]+)"', workbook)
        assert len(sheets) > 0, "sheets not resolved"
        for sheet, relation_id in sheets:
            sheet = html.unescape(sheet)
            part = target[relation_id].lstrip("/")
            xml = archive.read(part if part.startswith("xl/") else "xl/" + part).decode("utf-8")
            cells = {html.unescape(text) for text in re.findall(r"<t[^>]*>([^<]*)</t>", xml)}
            cells |= {shared[int(k)] for k in set(re.findall(r'<c [^>]*t="s"[^>]*><v>(\d+)</v>', xml))}
            if _LEFT.search(sheet):
                found.setdefault(sheet, []).append(sheet)
            for cell in cells:
                checked = _STATE.sub("", cell) if sheet in SOURCE_SHEETS else cell
                if _LEFT.search(checked):
                    found.setdefault(sheet, []).append(cell)
    return {sheet: sorted(set(cells)) for sheet, cells in found.items()}


def scan_text_table(path, limit: int = 50) -> list[str]:
    """Identifiers in a tab-separated text table (plain or gzip): the offending cells (at most `limit`)."""
    found: set[str] = set()
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if _LEFT.search(line):
                found.update(cell for cell in line.rstrip("\n").split("\t") if _LEFT.search(cell))
                if len(found) > limit:
                    break
    return sorted(found)
