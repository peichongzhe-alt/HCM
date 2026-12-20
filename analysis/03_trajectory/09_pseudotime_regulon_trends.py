#!/usr/bin/env python
"""Regulon activity along the pseudotime of the main lineage.

Regulon activities (AUCell) are available for the nuclei of the regulon analysis, which are part of the manifold.
Inside each donor with at least 100 such nuclei on the path: partial Spearman correlation between pseudotime and
the activity of a regulon given library size; the correlations of the donors are tested against zero.

Requires: trajectory/cm_manifold_cells.tsv.gz, slingshot_pseudotime.tsv.gz (05_slingshot_tradeseq.R)
Outputs (trajectory/): pseudotime_regulon_trend.tsv, pseudotime_regulon_bin_means.tsv
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import rankdata, wilcoxon

from hcmprog.config import input_path, param, result_path
from hcmprog.log import make_logger
from hcmprog.stats import benjamini_hochberg, residualise
from hcmprog.trajectory import load_path_nuclei


def main() -> None:
    log = make_logger()
    rules = param("trajectory.trends")
    nuclei = load_path_nuclei()
    activity = pd.read_csv(input_path("discovery.regulon_activity"), sep="\t", index_col=0)
    activity = activity.loc[activity.index.intersection(nuclei.index)]
    nuclei = nuclei.loc[activity.index]
    log("regulon nuclei on the lineage", len(activity), "regulons", activity.shape[1])

    per_donor = []
    for donor, of_donor in nuclei.groupby("donor").groups.items():
        if len(of_donor) < rules["regulon_min_nuclei"]:
            continue
        design = np.column_stack([np.ones(len(of_donor)), nuclei.loc[of_donor, "log10_umi"].values])
        residual = residualise(activity.loc[of_donor].values, design)
        time_rank = rankdata(residualise(nuclei.loc[of_donor, "pseudotime"].values, design))
        ranks = np.apply_along_axis(rankdata, 0, residual)
        spread = ranks.std(0)
        varying = spread > 0
        rho = np.full(activity.shape[1], np.nan)
        standardised = (ranks[:, varying] - ranks[:, varying].mean(0)) / spread[varying]
        rho[varying] = standardised.T @ ((time_rank - time_rank.mean()) / time_rank.std()) / len(of_donor)
        per_donor.append(pd.Series(rho, index=activity.columns, name=donor))
    rho = pd.DataFrame(per_donor)

    min_donors = rules["min_donors"]
    trends = pd.DataFrame(
        {
            "regulon": activity.columns,
            "n_donors": rho.notna().sum().values,
            "median_rho": rho.median().values,
            "n_donors_positive": (rho > 0).sum().values,
            "p_signed_rank": [
                wilcoxon(rho[name].dropna()).pvalue if rho[name].notna().sum() >= min_donors else np.nan
                for name in activity.columns
            ],
        }
    )
    trends["q_signed_rank"] = benjamini_hochberg(trends["p_signed_rank"].values)
    trends.sort_values("median_rho", ascending=False).to_csv(
        result_path("trajectory", "pseudotime_regulon_trend.tsv"), sep="\t", index=False, float_format="%.5g"
    )

    # mean activity per pseudotime bin, donors weighted equally
    by_bin = activity.join(nuclei[["bin", "donor"]]).groupby(["donor", "bin"]).mean().groupby("bin").mean().T
    by_bin.columns = [f"bin{int(b) + 1}" for b in by_bin.columns]
    by_bin.to_csv(
        result_path("trajectory", "pseudotime_regulon_bin_means.tsv"),
        sep="\t",
        float_format="%.5f",
        index_label="regulon",
    )
    ranked = trends.sort_values("median_rho", ascending=False)
    print("regulons rising:", ", ".join(f"{r.regulon} {r.median_rho:.2f}" for r in ranked.head(15).itertuples()))
    print(
        "regulons falling:",
        ", ".join(f"{r.regulon} {r.median_rho:.2f}" for r in ranked.tail(15).itertuples()),
    )
    log("done")


if __name__ == "__main__":
    main()
