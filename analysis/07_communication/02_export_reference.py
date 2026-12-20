#!/usr/bin/env python
"""Input of the communication analysis: reference nuclei with cardiomyocytes split by the mechano-stress score.

The reference sample of the discovery atlas holds up to 500 nuclei per lineage and donor. Inside every donor the
cardiomyocyte nuclei are divided into thirds of the mechano-stress score (CM_low, CM_mid, CM_high); all other
lineages keep their label, so that the three thirds of a donor face the same sending cells. Expression is
ln(1 + CP10k) over the full library, and only genes of the ligand-receptor database are written.

Requires: communication/input/db_genes.txt (01_database_genes.R), display_tables/cm_nuclei_scores.tsv.gz
Outputs (communication/input/): genes.tsv, donors.tsv, and per donor <donor>_cells.tsv and binary triplets
"""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd

from hcmprog.config import input_path, result_dir, result_path
from hcmprog.genesets import HOMEOSTATIC, STRESS, load_programs
from hcmprog.io import log_cp10k, write_triplets
from hcmprog.log import make_logger
from hcmprog.spatial import CARDIOMYOCYTE

THIRDS = ("CM_low", "CM_mid", "CM_high")


def score_third(score: pd.Series) -> np.ndarray:
    """Third of the nuclei of a donor by rank of the score."""
    quantile = score.rank(method="first") / len(score)
    return np.where(quantile <= 1 / 3, THIRDS[0], np.where(quantile > 2 / 3, THIRDS[2], THIRDS[1]))


def main() -> None:
    log = make_logger()
    out = result_dir("communication") / "input"
    out.mkdir(parents=True, exist_ok=True)
    database_genes = [line.strip() for line in open(out / "db_genes.txt") if line.strip()]

    reference = ad.read_h5ad(input_path("discovery.reference_nuclei"))
    meta = pd.read_csv(input_path("discovery.reference_nuclei_meta"), sep="\t", index_col=0)
    cell_ids = reference.obs_names.astype(str).values
    assert list(meta.index.astype(str)) == list(cell_ids)
    has_ids = "ensembl_id" in reference.var
    ensembl = (reference.var["ensembl_id"] if has_ids else reference.var_names).astype(str).values

    # genes of the database with an unambiguous symbol
    master = pd.read_csv(input_path("reference.gene_master"), sep="\t", usecols=["ensembl_id", "display_symbol"])
    symbols = master.drop_duplicates("ensembl_id").set_index("ensembl_id")["display_symbol"].reindex(ensembl).values
    repeated = pd.Series(symbols).duplicated(keep=False).values
    written = np.array([isinstance(s, str) for s in symbols]) & ~repeated & np.isin(symbols, database_genes)
    log("database genes in data", int(written.sum()), "of", len(database_genes))

    counts = reference.X.tocsr()
    total = np.asarray(counts.sum(1)).ravel().astype(float)
    expression = log_cp10k(counts[:, np.flatnonzero(written)], total)

    scores = pd.read_csv(result_path("display_tables", "cm_nuclei_scores.tsv.gz"), sep="\t", index_col=0)
    nuclei = meta[["donor_id", "disease", "cell_type"]].copy()
    nuclei["group"] = nuclei["cell_type"].astype(str)
    nuclei["stress"] = np.nan
    nuclei["homeostatic"] = np.nan
    is_cm = (nuclei["cell_type"] == CARDIOMYOCYTE).values
    assert (is_cm & ~np.isin(cell_ids, scores.index)).sum() == 0, "every cardiomyocyte nucleus needs a score"
    nuclei.loc[is_cm, "stress"] = scores.loc[cell_ids[is_cm], "stress"].values
    nuclei.loc[is_cm, "homeostatic"] = scores.loc[cell_ids[is_cm], "homeostatic"].values
    for _, of_donor in nuclei[is_cm].groupby("donor_id").groups.items():
        nuclei.loc[of_donor, "group"] = score_third(nuclei.loc[of_donor, "stress"])

    sets, _, _, _ = load_programs()
    genes = pd.DataFrame(
        {
            "symbol": symbols[written],
            "ensembl_id": ensembl[written],
            "mechano_stress_member": np.isin(ensembl[written], sets[STRESS]),
            "homeostatic_member": np.isin(ensembl[written], sets[HOMEOSTATIC]),
        }
    )
    genes.to_csv(out / "genes.tsv", sep="\t", index=False)

    rows = []
    for donor in sorted(nuclei["donor_id"].unique()):
        of_donor = np.flatnonzero((nuclei["donor_id"] == donor).values)
        nnz = write_triplets(expression[of_donor], out / donor)
        cells = nuclei.iloc[of_donor].copy()
        cells.insert(0, "cell_id", cell_ids[of_donor])
        cells.to_csv(out / f"{donor}_cells.tsv", sep="\t", index=False)
        group_sizes = cells["group"].value_counts().to_dict()
        rows.append(
            {
                "donor_id": donor,
                "disease": cells["disease"].iloc[0],
                "n_nuclei": len(of_donor),
                "nnz": nnz,
                **group_sizes,
            }
        )
    pd.DataFrame(rows).fillna(0).to_csv(out / "donors.tsv", sep="\t", index=False)
    log("donors written", len(rows))


if __name__ == "__main__":
    main()
