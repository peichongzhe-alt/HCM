#!/usr/bin/env python
"""Donor-level statistics along the pseudotime of the main lineage.

Library size varies along the path, so trends are tested across donors: inside each donor with at least 200
nuclei on the path, the partial Spearman correlation between pseudotime and the expression of a gene given library
size; the correlations of the donors are tested against zero (signed-rank test, Benjamini-Hochberg).

  pseudotime_gene_donor_trend.tsv.gz             every expressed gene: median correlation, donors, P and q
  pseudotime_member_rho_by_donor.tsv             the correlations of the program members, donor by donor
  pseudotime_fifth_expression_by_donor.tsv       the genes outside the programs with the strongest trends, per donor
                                                 and fifth of pseudotime
  pseudotime_bin_expression_<group>.tsv.gz       mean depth-adjusted expression in 20 bins (donors weighted equally)
  pseudotime_program_scores_by_donor_bin.tsv     program scores per donor and bin
  pseudotime_density_by_donor_bin.tsv, pseudotime_donor_median.tsv

Requires: trajectory/cm_manifold_cells.tsv.gz, slingshot_pseudotime.tsv.gz (05_slingshot_tradeseq.R)
Outputs:  trajectory/
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import binomtest, rankdata, wilcoxon

from hcmprog.annotation import load_annotation
from hcmprog.config import input_path, param, result_path
from hcmprog.genesets import HOMEOSTATIC, STRESS, all_program_genes, load_programs
from hcmprog.io import log_cp10k
from hcmprog.log import make_logger
from hcmprog.nuclei import load_counts
from hcmprog.stats import benjamini_hochberg, residualise
from hcmprog.trajectory import load_path_nuclei

N_FIFTHS = 5
UNUSED_CHROMOSOMES = ["MT", "Y", "nan"]


def write(table: pd.DataFrame, name: str, **options) -> None:
    table.to_csv(result_path("trajectory", name), sep="\t", **options)


def gene_classes(genes: np.ndarray, sets: dict, markers: set[str]) -> np.ndarray:
    stress, homeostatic, programs = set(sets[STRESS]), set(sets[HOMEOSTATIC]), all_program_genes(sets)

    def one(gene: str) -> str:
        if gene in stress:
            return "mechano-stress"
        if gene in homeostatic:
            return "homeostatic"
        if gene in programs:
            return "other program"
        return "published marker" if gene in markers else "other"

    return np.array([one(gene) for gene in genes])


def main() -> None:
    log = make_logger()
    rules = param("trajectory.trends")
    n_bins = rules["n_bins"]
    annotation = load_annotation()
    sets, _, markers, _ = load_programs()
    nuclei = load_path_nuclei()
    log("nuclei on the main lineage", len(nuclei))

    atlas = load_counts(input_path(param("cohorts.discovery.counts")), annotation)
    row = pd.Series(np.arange(len(atlas.cells)), index=atlas.cells).reindex(nuclei.index).values
    assert not np.isnan(row).any()
    counts = atlas.counts[row.astype(int)]
    total = np.asarray(counts.sum(1)).ravel().astype(float)
    detection = np.asarray((counts > 0).mean(0)).ravel()
    kept = np.flatnonzero((detection >= rules["min_detection"]) & ~np.isin(atlas.chromosome, UNUSED_CHROMOSOMES))
    log("genes tested", len(kept))
    expression = log_cp10k(counts[:, kept], total).tocsc()
    genes = atlas.ensembl[kept]
    symbols = annotation["symbol"].reindex(genes).values

    donors, groups = nuclei["donor"].astype(str).values, nuclei["group"].astype(str).values
    pseudotime, bins, log_depth = nuclei["pseudotime"].values, nuclei["bin"].values, np.log10(total)
    fifth = np.minimum((pseudotime * N_FIFTHS).astype(int), N_FIFTHS - 1)
    donor_ids = pd.unique(donors)
    labels = ["all", param("groups.reference"), *param("groups.disease")]
    rho = np.full((len(donor_ids), len(kept)), np.nan, dtype=np.float32)
    bin_sum = {label: np.zeros((n_bins, len(kept))) for label in labels}
    bin_n = {label: np.zeros(n_bins) for label in labels}
    fifth_mean = np.full((len(donor_ids), N_FIFTHS, len(kept)), np.nan, dtype=np.float32)
    fifth_n = np.zeros((len(donor_ids), N_FIFTHS), int)

    for k, donor in enumerate(donor_ids):
        of_donor = np.flatnonzero(donors == donor)
        if len(of_donor) < rules["min_nuclei_per_donor"]:
            continue
        dense = expression[of_donor].toarray()
        design = np.column_stack([np.ones(len(of_donor)), log_depth[of_donor]])
        # partial Spearman correlation with pseudotime given library size
        residual = residualise(dense, design)
        time_rank = rankdata(residualise(pseudotime[of_donor], design))
        time_rank = (time_rank - time_rank.mean()) / time_rank.std()
        ranks = np.apply_along_axis(rankdata, 0, residual)
        spread = ranks.std(0)
        varying = spread > 0
        rho[k, varying] = (
            ((ranks[:, varying] - ranks[:, varying].mean(0)) / spread[varying]).T @ time_rank / len(of_donor)
        )
        # depth-adjusted expression in units of the standard deviation of the gene inside the donor
        scaled = residual / (dense.std(0) + 1e-9)
        for f in range(N_FIFTHS):
            in_fifth = fifth[of_donor] == f
            fifth_n[k, f] = in_fifth.sum()
            if in_fifth.sum() >= rules["min_nuclei_per_fifth"]:
                fifth_mean[k, f] = scaled[in_fifth].mean(0)
        for b in range(n_bins):
            in_bin = bins[of_donor] == b
            if in_bin.sum() >= rules["min_nuclei_per_bin"]:
                mean = scaled[in_bin].mean(0)
                for label in ("all", groups[of_donor[0]]):
                    bin_sum[label][b] += mean
                    bin_n[label][b] += 1

    # ---- trend of every gene over donors
    min_donors = rules["min_donors"]
    n_donors = np.sum(~np.isnan(rho), 0)
    n_positive = np.nansum(rho > 0, 0)
    tested = n_donors >= min_donors
    p_signed_rank = np.array(
        [wilcoxon(rho[~np.isnan(rho[:, j]), j]).pvalue if tested[j] else np.nan for j in range(len(kept))]
    )
    p_sign = np.array(
        [binomtest(int(n_positive[j]), int(n_donors[j]), 0.5).pvalue if tested[j] else np.nan for j in range(len(kept))]
    )
    trends = pd.DataFrame(
        {
            "ensembl_id": genes,
            "symbol": symbols,
            "class": gene_classes(genes, sets, markers),
            "detection": detection[kept],
            "n_donors": n_donors,
            "median_rho": np.nanmedian(rho, 0),
            "n_donors_positive": n_positive,
            "p_signed_rank": p_signed_rank,
            "q_signed_rank": benjamini_hochberg(p_signed_rank),
            "p_sign": p_sign,
        }
    )
    write(trends, "pseudotime_gene_donor_trend.tsv.gz", index=False, float_format="%.5g")
    is_member = np.isin(genes, sets[STRESS] + sets[HOMEOSTATIC])
    by_donor = pd.DataFrame(rho, index=donor_ids, columns=genes).loc[:, is_member].T
    write(by_donor, "pseudotime_member_rho_by_donor.tsv", float_format="%.4f")
    significant = trends.q_signed_rank < 0.05
    log(
        "donor-level trends: q < 0.05 up",
        int((significant & (trends.median_rho > 0)).sum()),
        "down",
        int((significant & (trends.median_rho < 0)).sum()),
    )

    # ---- genes outside the programs with the strongest trends, per donor and fifth of pseudotime (for display):
    # protein-coding genes that belong to no program and are not published markers, detected in at least 10% of the
    # nuclei, q < 0.05; the four with the highest and the four with the lowest median correlation
    n_shown = rules["n_genes_per_direction"]
    biotype = annotation["biotype"].reindex(genes).astype(str).values
    eligible = (trends["class"] == "other") & significant & (trends.detection >= rules["shown_min_detection"])
    candidates = trends[eligible & (biotype == "protein_coding")].sort_values("median_rho")
    assert candidates.median_rho.is_monotonic_increasing
    shown = pd.concat(
        [
            candidates.tail(n_shown).iloc[::-1].assign(direction="rising"),
            candidates.head(n_shown).assign(direction="falling"),
        ]
    )
    column = {gene: j for j, gene in enumerate(genes)}
    group_of = pd.Series(groups, index=donors).groupby(level=0).first()
    rows = []
    for gene in shown.itertuples():
        for k, donor in enumerate(donor_ids):
            for f in range(N_FIFTHS):
                value = fifth_mean[k, f, column[gene.ensembl_id]]
                if np.isfinite(value):
                    rows.append(
                        {
                            "gene": gene.symbol,
                            "direction": gene.direction,
                            "median_rho": gene.median_rho,
                            "donors_positive": int(gene.n_donors_positive),
                            "n_donors": int(gene.n_donors),
                            "donor": donor,
                            "group": group_of[donor],
                            "fifth": f + 1,
                            "n_nuclei": int(fifth_n[k, f]),
                            "mean_z": float(value),
                        }
                    )
    write(pd.DataFrame(rows), "pseudotime_fifth_expression_by_donor.tsv", index=False, float_format="%.4f")

    # ---- bin means over donors (bins with fewer than three donors are left empty)
    for label in labels:
        mean = bin_sum[label] / np.maximum(bin_n[label], 1)[:, None]
        mean[bin_n[label] < rules["min_donors_per_bin"]] = np.nan
        table = pd.DataFrame(mean.T, index=genes, columns=[f"bin{b + 1}" for b in range(n_bins)])
        table.insert(0, "symbol", symbols)
        write(table, f"pseudotime_bin_expression_{label}.tsv.gz", float_format="%.4f", index_label="ensembl_id")

    # ---- program scores, density and median pseudotime per donor
    by_bin = nuclei.groupby(["donor", "group", "bin"])
    program_scores = by_bin.agg(
        n=("stress", "size"),
        stress=("stress", "mean"),
        stress_new_members=("stress_offlist", "mean"),
        stress_listed=("stress_listed", "mean"),
        homeostatic=("homeostatic", "mean"),
        natriuretic=("natriuretic", "mean"),
        pseudotime=("pseudotime", "mean"),
    ).reset_index()
    enough = program_scores["n"] >= rules["min_nuclei_per_bin"]
    write(program_scores[enough], "pseudotime_program_scores_by_donor_bin.tsv", index=False, float_format="%.4f")
    density = by_bin.size().rename("n").reset_index()
    density["fraction"] = density["n"] / density.groupby("donor")["n"].transform("sum")
    write(density, "pseudotime_density_by_donor_bin.tsv", index=False, float_format="%.5f")
    donor_median = nuclei.groupby(["donor", "group"])["pseudotime"].median().reset_index()
    write(donor_median, "pseudotime_donor_median.tsv", index=False, float_format="%.4f")
    print(donor_median.groupby("group")["pseudotime"].agg(["median", "min", "max", "size"]).round(3).to_string())
    log("done")


if __name__ == "__main__":
    main()
