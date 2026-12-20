#!/usr/bin/env python
"""Display-level tables of the single-nucleus atlas (no new inference).

  atlas       natural-proportion sample of all nuclei with a floor for rare lineages; nuclei per lineage
  flows       nuclei by disease group and lineage; cardiomyocyte nuclei by group and program class
  lineages    level of the two programs in every lineage of every donor (members minus matched random genes)
  composition share of cardiomyocyte nuclei dominated by either program or by neither, per donor
  markers     program scores of nuclei with and without a transcript of NPPB, NPPA or CORIN
  shift       difference between donor groups split into a shift inside states and a change of state composition
  hotspot     local autocorrelation of each member with the other members of its program
  plane       sample of main-state nuclei in the plane of the two scores

One random number generator serves the whole script, in the order above, so the tables are reproduced exactly.

Requires: display_tables/cm_nuclei_scores.tsv.gz (03_nuclei_scores.py)
Outputs: program_tables/*.tsv[.gz]
"""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from hcmprog.annotation import CHROMOSOMES, load_annotation
from hcmprog.config import input_path, param, result_path, seed
from hcmprog.genesets import HOMEOSTATIC, STRESS, STRESS_NEW, all_program_genes, load_programs
from hcmprog.log import make_logger
from hcmprog.matching import deciles, matched_sets
from hcmprog.scoring import program_class

LEVEL_SETS = (STRESS, STRESS_NEW, HOMEOSTATIC)
SHIFT_SCORES = (
    ("stress_offlist", "Mechano-stress program, new members"),
    ("homeostatic", "Homeostatic program"),
)


def write(table: pd.DataFrame, name: str, **options) -> None:
    table.to_csv(result_path("program_tables", name), sep="\t", **options)


def atlas_tables(rng, scores: pd.DataFrame, log) -> None:
    """Sample of the atlas embedding, lineage summary and the two flow tables."""
    rules = param("atlas")
    atlas = pd.read_csv(input_path("discovery.atlas_umap"), sep="\t", index_col=0)
    atlas = atlas[~atlas["coarse"].isin(rules["unassigned_labels"]) & atlas["coarse"].notna()]
    fraction = rules["sample_size"] / len(atlas)
    picked = []
    for _, nuclei in atlas.groupby("coarse"):
        n = int(min(len(nuclei), max(round(len(nuclei) * fraction), rules["min_per_lineage"])))
        picked += list(rng.choice(nuclei.index.values, n, replace=False))
    sample = atlas.loc[picked, ["UMAP1", "UMAP2", "donor_id", "disease", "coarse"]]
    write(sample, "atlas_umap_sample.tsv.gz", float_format="%.3f", index_label="cell")
    summary = atlas.groupby("coarse").agg(
        n_nuclei=("coarse", "size"),
        n_donors=("donor_id", "nunique"),
        UMAP1=("UMAP1", "median"),
        UMAP2=("UMAP2", "median"),
    )
    write(summary, "atlas_lineage_summary.tsv")
    log(
        "atlas nuclei with a lineage",
        len(atlas),
        "| sampled",
        len(picked),
        "| lineages",
        atlas["coarse"].nunique(),
    )

    by_lineage = atlas.groupby(["disease", "coarse"]).size().rename("n").reset_index()
    by_class = scores.groupby(["group", "program_class"]).size().rename("n").reset_index()
    write(by_lineage, "flow_disease_lineage.tsv", index=False)
    write(by_class.rename(columns={"group": "disease"}), "flow_cardiomyocyte_program_class.tsv", index=False)


def lineage_levels(rng, annotation, sets, log) -> None:
    """Mean log2 expression of the members in the pseudobulk of a lineage minus that of matched random genes."""
    reference = ad.read_h5ad(input_path("discovery.reference_nuclei"))
    meta = pd.read_csv(input_path("discovery.reference_nuclei_meta"), sep="\t", index_col=0)
    has_ids = "ensembl_id" in reference.var
    ensembl = (reference.var["ensembl_id"] if has_ids else reference.var_names).astype(str).values
    unit = (meta["donor_id"].astype(str) + "|" + meta["cell_type"].astype(str)).values
    units, unit_of = np.unique(unit, return_inverse=True)
    membership = sp.csr_matrix((np.ones(len(unit)), (unit_of, np.arange(len(unit)))), shape=(len(units), len(unit)))
    pseudobulk = np.asarray((membership @ reference.X.tocsr()).todense())
    n_nuclei = np.asarray(membership.sum(1)).ravel()
    level = np.log2(pseudobulk / pseudobulk.sum(1, keepdims=True) * 1e6 + 1)

    chromosome = annotation["chr"].reindex(ensembl).astype(str).values
    usable = np.isin(chromosome, CHROMOSOMES)
    mean_level = level.mean(0)
    decile = np.full(len(ensembl), -1)
    decile[usable] = deciles(mean_level[usable])
    eligible = usable & ~np.isin(ensembl, list(all_program_genes(sets))) & (mean_level > 0)
    column = {gene: i for i, gene in enumerate(ensembl)}
    rows = []
    for name in LEVEL_SETS:
        members = np.array([column[gene] for gene in sets[name] if gene in column and usable[column[gene]]])
        random_sets = matched_sets(members, chromosome, decile, eligible, param("null_sets.display_score"), rng)
        excess = level[:, members].mean(1) - np.mean([level[:, columns].mean(1) for columns in random_sets], axis=0)
        for i, label in enumerate(units):
            donor, lineage = label.split("|")
            rows.append((name, donor, lineage, int(n_nuclei[i]), excess[i]))
    table = pd.DataFrame(rows, columns=["gene_set", "donor", "lineage", "n_nuclei", "level_log2"])
    table = table[table["n_nuclei"] >= param("atlas.min_nuclei_per_lineage")]
    table["group"] = table["donor"].map(meta.drop_duplicates("donor_id").set_index("donor_id")["disease"])
    write(table, "lineage_program_level.tsv", index=False, float_format="%.4f")
    log("lineage levels done")


def donor_composition(scores: pd.DataFrame) -> None:
    """Fractions of the three program classes among the cardiomyocyte nuclei of each donor."""
    counts = scores.groupby(["donor", "group"])["program_class"].value_counts(normalize=True)
    table = counts.unstack(fill_value=0).reset_index()
    table["n_nuclei"] = scores.groupby("donor").size().reindex(table["donor"]).values
    write(table, "donor_program_class_fractions.tsv", index=False, float_format="%.4f")


def marker_positive_nuclei(rng, annotation, scores: pd.DataFrame) -> None:
    """Scores of nuclei with against nuclei without a transcript of a load marker, per donor, and a sample."""
    rules = param("marker_positive")
    atlas = ad.read_h5ad(input_path(param("cohorts.discovery.counts")))
    symbols = annotation["symbol"].reindex(atlas.var["ensembl_id"].astype(str).values).values
    assert list(atlas.obs_names.astype(str)) == list(scores.index)
    nuclei = scores[["donor", "group", "state", "stress_offlist", "stress", "homeostatic"]].copy()
    for gene in rules["flagged_genes"]:
        column = np.flatnonzero(symbols == gene)
        nuclei["pos_" + gene] = (np.asarray(atlas.X[:, column[0]].todense()).ravel() > 0) if len(column) else False

    rows = []
    for gene in rules["tested_genes"]:
        for donor, of_donor in nuclei.groupby("donor"):
            positive, negative = of_donor[of_donor["pos_" + gene]], of_donor[~of_donor["pos_" + gene]]
            if len(positive) >= rules["min_nuclei"] and len(negative) >= rules["min_nuclei"]:
                rows.append(
                    (
                        gene,
                        donor,
                        of_donor["group"].iloc[0],
                        len(positive),
                        len(negative),
                        positive["stress_offlist"].mean() - negative["stress_offlist"].mean(),
                        positive["homeostatic"].mean() - negative["homeostatic"].mean(),
                    )
                )
    columns = ["marker", "donor", "group", "n_positive", "n_negative"]
    columns += ["delta_new_member_score", "delta_homeostatic_score"]
    write(
        pd.DataFrame(rows, columns=columns),
        "marker_positive_delta_by_donor.tsv",
        index=False,
        float_format="%.4f",
    )

    # for display: up to `sample_size` nuclei with and without a transcript, for each of the two markers shown
    size = rules["sample_size"]
    drawn = []
    for gene in rules["sampled_genes"]:
        positive = nuclei["pos_" + gene].values
        for mask in (positive, ~positive):
            drawn.append(rng.choice(np.flatnonzero(mask), min(size, int(mask.sum())), replace=False))
    sample = nuclei.iloc[np.unique(np.concatenate(drawn))]
    write(sample, "marker_positive_nuclei_sample.tsv.gz", float_format="%.3f", index_label="cell")


def shift_decomposition(rng, nuclei: pd.DataFrame, score: str, group: str, reference: str, n_bootstrap: int):
    """Difference of two group means as a shift inside states plus a change of state composition.

    difference = sum_s mean(p_s) * (mu_s1 - mu_s0)  [within state]  +  sum_s mean(mu_s) * (p_s1 - p_s0)  [composition]
    where mu_s is the mean score of state s in a donor and p_s its share of nuclei. Intervals are percentiles of
    bootstrap samples of donors inside each group.
    """
    states = sorted(nuclei["state"].unique())
    mean_score = nuclei.groupby(["donor", "state"])[score].mean().unstack("state").reindex(columns=states)
    n = nuclei.groupby(["donor", "state"]).size().unstack("state", fill_value=0).reindex(columns=states, fill_value=0)
    share = n.div(n.sum(1), axis=0)
    group_of = nuclei.drop_duplicates("donor").set_index("donor")["group"]
    donors_1, donors_0 = (
        group_of.index[group_of == group].values,
        group_of.index[group_of == reference].values,
    )

    def terms(sample_1, sample_0):
        mu_1, mu_0 = mean_score.loc[sample_1].mean(0), mean_score.loc[sample_0].mean(0)
        p_1, p_0 = share.loc[sample_1].mean(0), share.loc[sample_0].mean(0)
        both = mu_1.notna() & mu_0.notna()
        within = float((((p_1 + p_0) / 2) * (mu_1 - mu_0))[both].sum())
        composition = float((((mu_1.fillna(mu_0) + mu_0.fillna(mu_1)) / 2) * (p_1 - p_0)).fillna(0).sum())
        return within, composition, within + composition

    observed = terms(donors_1, donors_0)
    resampled = np.array(
        [
            terms(
                rng.choice(donors_1, len(donors_1), replace=True),
                rng.choice(donors_0, len(donors_0), replace=True),
            )
            for _ in range(n_bootstrap)
        ]
    )
    names = ("within_state", "composition", "total")
    return [
        (name, observed[i], np.quantile(resampled[:, i], 0.025), np.quantile(resampled[:, i], 0.975))
        for i, name in enumerate(names)
    ]


def shift_table(rng, scores: pd.DataFrame) -> None:
    rules, groups = param("shift_decomposition"), param("groups")
    columns = ["donor", "group", "state", "stress_offlist", "stress", "homeostatic"]
    # equal weight of the donors: at most `max_nuclei_per_donor` nuclei each
    capped = (
        scores[columns]
        .groupby("donor", group_keys=False)
        .apply(lambda d: d.sample(min(len(d), rules["max_nuclei_per_donor"]), random_state=seed()))
    )
    rows = []
    for score, label in SHIFT_SCORES:
        for group in groups["disease"]:
            parts = shift_decomposition(rng, capped, score, group, groups["reference"], rules["n_bootstrap"])
            rows += [(label, f"{group} minus non-failing", *part) for part in parts]
    table = pd.DataFrame(rows, columns=["program", "contrast", "term", "estimate", "ci_low", "ci_high"])
    write(table, "kitagawa_decomposition.tsv", index=False, float_format="%.4f")
    print(table.round(3).to_string())


def hotspot_members(annotation, symbol, markers) -> None:
    """Median over donors of the local correlation of a member with the other members of its program."""
    rules = param("hotspot")
    pairs = pd.read_csv(input_path("discovery.hotspot_pairs"), sep="\t")
    pairs = pairs[
        (pairs["setting"] == rules["setting"])
        & (pairs["model"] == rules["model"])
        & pairs["MP"].isin([STRESS, HOMEOSTATIC])
    ]
    columns = ["patient", "MP", "gene", "z"]
    long = pd.concat(
        [pairs.rename(columns={"gene_a": "gene"})[columns], pairs.rename(columns={"gene_b": "gene"})[columns]]
    )
    per_donor = long.groupby(["MP", "gene", "patient"])["z"].mean().reset_index()
    table = per_donor.groupby(["MP", "gene"])["z"].agg(
        median_z="median", n_donors="size", frac_positive=lambda z: (z > 0).mean()
    )
    table = table.reset_index()
    table["symbol"] = table["gene"].map(lambda gene: symbol.get(gene, annotation["symbol"].get(gene, gene)))
    table["on_marker_list"] = table["gene"].isin(markers)
    write(table, "hotspot_member_local_correlation.tsv", index=False, float_format="%.4f")


def program_plane(scores: pd.DataFrame) -> None:
    """Main-state nuclei of each donor group (at most `sample_size` per group) in the plane of the two scores."""
    size = param("program_plane.sample_size")
    main_state = scores[scores["state"] == param("states.main")]
    sample = main_state.groupby("group", group_keys=False).apply(
        lambda d: d.sample(min(len(d), size), random_state=seed())
    )
    columns = ["donor", "group", "stress", "stress_offlist", "stress_listed", "homeostatic"]
    write(sample[columns], "program_plane_sample.tsv.gz", float_format="%.3f", index_label="cell")


def main() -> None:
    log = make_logger()
    rng = np.random.default_rng(seed())
    annotation = load_annotation()
    sets, symbol, markers, _ = load_programs()
    scores = pd.read_csv(result_path("display_tables", "cm_nuclei_scores.tsv.gz"), sep="\t", index_col=0)
    scores["program_class"] = program_class(scores["stress"], scores["homeostatic"])
    log("program classes of cardiomyocyte nuclei:", dict(scores["program_class"].value_counts()))

    atlas_tables(rng, scores, log)
    lineage_levels(rng, annotation, sets, log)
    donor_composition(scores)
    marker_positive_nuclei(rng, annotation, scores)
    shift_table(rng, scores)
    hotspot_members(annotation, symbol, markers)
    program_plane(scores)
    log("done")


if __name__ == "__main__":
    main()
