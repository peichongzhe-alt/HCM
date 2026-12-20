#!/usr/bin/env python
"""Donor-level pseudobulk counts of the discovery cardiomyocytes for the gene-set tests in R.

Raw counts are summed per donor in three strata: all cardiomyocyte nuclei, nuclei of the main state only, and
nuclei of the stressed state only.

Outputs (disease_shift/): pseudobulk_<stratum>.tsv.gz (genes x donors), pseudobulk_donors.tsv
"""

import numpy as np
import pandas as pd

from hcmprog.annotation import load_annotation
from hcmprog.config import input_path, param, result_path
from hcmprog.nuclei import load_counts


def main() -> None:
    nuclei = load_counts(input_path(param("cohorts.discovery.counts")), load_annotation())
    donors, states = nuclei.text("donor_id"), nuclei.text(param("cohorts.discovery.state_column"))
    meta = nuclei.obs.groupby("donor_id", observed=True).agg(
        group=("group", "first"), sex=("sex", "first"), age=("age", "first"), lvef=("lvef", "first")
    )
    meta.index = meta.index.astype(str)

    rows = []
    for stratum in param("within_state.strata"):
        name, state = stratum["name"], stratum["state"]
        profiles = {}
        for donor in meta.index:
            selected = (donors == donor) if state is None else ((donors == donor) & (states == state))
            if selected.sum() < stratum["min_nuclei"]:
                continue
            profiles[donor] = np.asarray(nuclei.counts[np.flatnonzero(selected)].sum(0)).ravel().astype(np.int64)
            rows.append(
                {
                    "stratum": name,
                    "donor": donor,
                    "n_nuclei": int(selected.sum()),
                    "total_counts": int(profiles[donor].sum()),
                    **meta.loc[donor].to_dict(),
                }
            )
        table = pd.DataFrame(profiles, index=nuclei.ensembl).rename_axis("ensembl_id")
        table.to_csv(result_path("disease_shift", f"pseudobulk_{name}.tsv.gz"), sep="\t")
        print(name, "donors", len(profiles), flush=True)
    pd.DataFrame(rows).to_csv(result_path("disease_shift", "pseudobulk_donors.tsv"), sep="\t", index=False)
    print("[done]")


if __name__ == "__main__":
    main()
