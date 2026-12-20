"""Spatial transcriptomes on a hexagonal spot array: sections, neighbours, distances and residual expression.

A spot mixes several cells, and some program members are also expressed by stromal cells. The spatial steps
therefore score spots with cardiomyocyte-restricted genes and remove sequencing depth and cardiomyocyte abundance
from the expression of a spot before any comparison.
"""

from __future__ import annotations

from dataclasses import dataclass

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.spatial import cKDTree

from hcmprog.config import input_path, param

CARDIOMYOCYTE = "CM"
#: (row, column) offsets of the six neighbours of a spot on the array
HEX_NEIGHBOUR_OFFSETS = ((0, -2), (0, 2), (-1, -1), (-1, 1), (1, -1), (1, 1))
#: added to an abundance before the logarithm
ABUNDANCE_OFFSET = 0.1


def lineage_expression() -> tuple[pd.DataFrame, pd.Series]:
    """Mean log expression of every gene per lineage (genes x lineages) and its detection rate in cardiomyocytes.

    Both are means over the donors of the discovery atlas.
    """
    columns = ["group", "ensembl_id", "detection", "mean_lnCP10k"]
    table = pd.read_csv(input_path("discovery.lineage_expression"), sep="\t", usecols=columns)
    table = table[~table["group"].isin(param("spatial.excluded_expression_groups"))]
    mean = table.groupby(["ensembl_id", "group"], observed=True)["mean_lnCP10k"].mean().unstack()
    detection = table[table["group"] == CARDIOMYOCYTE].groupby("ensembl_id")["detection"].mean()
    return mean, detection


def cardiomyocyte_restricted(mean: pd.DataFrame, detection: pd.Series) -> tuple[set[str], pd.Series, pd.Series]:
    """Genes whose expression in cardiomyocytes is a multiple of that in any stromal lineage.

    Returns the set of restricted genes, the ratio of cardiomyocyte to highest stromal expression (linear scale)
    and the highest stromal expression (log scale).
    """
    rules = param("spatial")
    highest_stromal = mean[rules["stromal_lineages"]].max(1)
    ratio = np.expm1(mean[CARDIOMYOCYTE]) / np.maximum(np.expm1(highest_stromal), 1e-3)
    ratio = ratio.rename("cm_over_max_stromal")
    detected = detection.reindex(ratio.index) >= rules["min_detection"]
    return set(ratio.index[(ratio >= rules["min_cardiomyocyte_ratio"]) & detected]), ratio, highest_stromal


@dataclass
class Section:
    """Spots of one tissue section."""

    name: str
    spots: pd.DataFrame  # one row per spot (array position, cell-type abundances and shares), indexed by spot id
    counts: sp.csr_matrix  # spots x genes
    total: np.ndarray  # total count of every spot
    detection: np.ndarray  # detection rate of every gene in the section

    @property
    def patient(self) -> str:
        return self.spots["patient"].iloc[0]

    @property
    def array_position(self) -> np.ndarray:
        return self.spots[["array_row", "array_col"]].values

    @property
    def is_myocardium(self) -> np.ndarray:
        """Spots with a cardiomyocyte share of at least the configured minimum."""
        return self.spots["share_CM"].values >= param("spatial.min_cardiomyocyte_share")

    def abundance(self, lineage: str) -> np.ndarray:
        """Abundance of a lineage; ``Mural`` is the sum of pericytes and smooth-muscle cells."""
        if lineage == "Mural":
            return self.spots["abundance_PC"].values + self.spots["abundance_SMC"].values
        return self.spots[f"abundance_{lineage}"].values


def load_sections() -> tuple[list[Section], np.ndarray]:
    """All sections of the spatial data set, and the Ensembl identifiers of the columns."""
    adata = ad.read_h5ad(input_path("second_cohort.visium"))
    ensembl = adata.var["gene_ids"].astype(str).values
    spot_ids = adata.obs.index.astype(str).values
    counts = adata.X.tocsr()
    spots = pd.read_csv(input_path("second_cohort.visium_spots"), sep="\t").set_index("spot_id")
    sections = []
    for name in sorted(spots["section"].unique()):
        rows = np.flatnonzero(np.isin(spot_ids, spots.index[spots["section"] == name]))
        section_counts = counts[rows]
        sections.append(
            Section(
                name=name,
                spots=spots.loc[spot_ids[rows]],
                counts=section_counts,
                total=np.asarray(section_counts.sum(1)).ravel().astype(float),
                detection=np.asarray((section_counts > 0).mean(0)).ravel(),
            )
        )
    return sections, ensembl


def log_expression(section: Section, columns: np.ndarray) -> np.ndarray:
    """Counts scaled to 10,000 per spot and log-transformed (spots x columns, float32)."""
    dense = section.counts[:, columns].toarray().astype(np.float32)
    return np.log1p(dense / section.total[:, None].astype(np.float32) * 1e4)


def depth_design(section: Section, with_cardiomyocyte_abundance: bool) -> np.ndarray:
    """Design matrix: intercept, centred log total count and, optionally, centred log cardiomyocyte abundance."""
    log_total = np.log(section.total)
    columns = [np.ones(len(log_total)), log_total - log_total.mean()]
    if with_cardiomyocyte_abundance:
        abundance = np.log(section.abundance(CARDIOMYOCYTE) + ABUNDANCE_OFFSET)
        columns.append(abundance - abundance.mean())
    return np.column_stack(columns).astype(np.float32)


def restricted_residuals(section: Section, ensembl: np.ndarray, restricted: set[str]):
    """Standardised residual expression of the cardiomyocyte-restricted genes detected in a section.

    Every gene is regressed on depth and cardiomyocyte abundance of the spot and divided by its standard
    deviation. Returns the gene columns kept, the residuals (spots x genes) and the mean log expression of the genes.
    """
    detected = section.detection >= param("spatial.min_detection")
    kept = np.flatnonzero(detected & np.isin(ensembl, list(restricted)))
    expression = log_expression(section, kept)
    mean_expression = expression.mean(0)
    design = depth_design(section, with_cardiomyocyte_abundance=True)
    expression -= design @ np.linalg.lstsq(design, expression, rcond=None)[0]
    spread = expression.std(0)
    varying = spread > 0
    return kept[varying], expression[:, varying] / spread[varying], mean_expression[varying]


def hex_neighbours(array_position: np.ndarray) -> list[list[int]]:
    """Indices of the (up to six) neighbouring spots of every spot."""
    index = {(row, column): i for i, (row, column) in enumerate(array_position)}
    return [
        [index[(row + dr, column + dc)] for dr, dc in HEX_NEIGHBOUR_OFFSETS if (row + dr, column + dc) in index]
        for row, column in array_position
    ]


def distance_to_rich_spots(array_position: np.ndarray, abundance: np.ndarray) -> np.ndarray:
    """Distance, in spot spacings, of every spot to the nearest spot in the top tenth of an abundance."""
    xy = np.column_stack([array_position[:, 1] * 0.5, array_position[:, 0] * np.sqrt(3) / 2])
    rich = abundance >= np.quantile(abundance, param("spatial.rich_quantile"))
    return cKDTree(xy[rich]).query(xy)[0]


def neighbour_pairs(neighbours: list[list[int]]) -> tuple[np.ndarray, np.ndarray]:
    """Index arrays (spot, neighbour) over all neighbour pairs."""
    first = np.array([i for i, of_spot in enumerate(neighbours) for _ in of_spot])
    second = np.array([j for of_spot in neighbours for j in of_spot])
    return first, second
