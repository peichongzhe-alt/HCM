#!/usr/bin/env python
"""Donor-integrated manifold of cardiomyocyte nuclei, built without any program gene.

Discovery atlas, up to 1,200 nuclei per donor (the nuclei of the regulon analysis are always kept). Features:
3,000 highly variable genes chosen after removing the members of all eight recurrent programs, the published
state and stress markers, and housekeeping, mitochondrial and sex-linked genes. Library size, exonic fraction,
mitochondrial fraction and the scores of the two positional programs are regressed out before scaling; 30 principal
components are integrated over donors with Harmony.

The script also writes the raw counts of a gene panel for a subsample balanced over donors (input of tradeSeq):
variable genes chosen without excluding program members, the members of the two programs, the published markers
and a list of regulators. The programs did not shape the manifold, so their genes can be tested along it.

Requires: display_tables/cm_nuclei_scores.tsv.gz (02_program_axis/03_nuclei_scores.py)
Outputs (trajectory/): cm_manifold_stage1.tsv.gz, harmony_pcs.npy, manifold_features.tsv, ts_counts_{i,j,x}.bin,
                       ts_genes.tsv, ts_cells.tsv, manifold.json
"""

from __future__ import annotations

import json

import anndata as ad
import harmonypy
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

from hcmprog.annotation import load_annotation
from hcmprog.compat import patch_sparse_arrays
from hcmprog.config import input_path, param, resource_path, result_path, seed
from hcmprog.genesets import (
    HOMEOSTATIC,
    POSITIONAL_CHR4,
    POSITIONAL_GC_RICH,
    STRESS,
    all_program_genes,
    load_programs,
)
from hcmprog.io import write_triplets
from hcmprog.log import make_logger

EXCLUDED_CHROMOSOMES = ("MT", "Y")


def choose_nuclei(cells, donors, forced: set[str], rng, max_per_donor: int) -> np.ndarray:
    """Up to `max_per_donor` nuclei of every donor; nuclei in `forced` are always among them."""
    kept = []
    for donor in pd.unique(donors):
        of_donor = np.flatnonzero(donors == donor)
        always = [i for i in of_donor if cells[i] in forced]
        others = np.setdiff1d(of_donor, always)
        n_more = max(0, min(max_per_donor, len(of_donor)) - len(always))
        kept += list(always) + list(rng.choice(others, n_more, replace=False))
    return np.sort(np.array(kept))


def gene_class(gene: str, sets: dict, program_genes: set[str], markers: set[str]) -> str:
    if gene in set(sets[STRESS]):
        return "mechano-stress"
    if gene in set(sets[HOMEOSTATIC]):
        return "homeostatic"
    if gene in program_genes:
        return "other program"
    return "published marker" if gene in markers else "other"


def main() -> None:
    patch_sparse_arrays()
    log = make_logger()
    rng = np.random.default_rng(seed())
    rules = param("trajectory")
    annotation = load_annotation()
    sets, _, markers, _ = load_programs()
    program_genes = all_program_genes(sets)

    atlas = ad.read_h5ad(input_path(param("cohorts.discovery.counts")))
    log("counts", atlas.shape)
    ensembl, cells = atlas.var["ensembl_id"].astype(str).values, atlas.obs_names.astype(str).values
    scores = pd.read_csv(result_path("display_tables", "cm_nuclei_scores.tsv.gz"), sep="\t", index_col=0)
    assert set(cells) == set(scores.index), "score table and count matrix must hold the same nuclei"
    scores = scores.loc[cells]
    regulon_nuclei = pd.read_csv(input_path("discovery.regulon_nuclei"), sep="\t")
    forced = set(regulon_nuclei["cell_id"].astype(str)) & set(cells)
    kept = choose_nuclei(cells, scores["donor"].astype(str).values, forced, rng, rules["max_nuclei_per_donor"])
    log("nuclei kept", len(kept), "| always kept", len(forced))

    all_counts = atlas.X.tocsr()
    counts = all_counts[kept].astype(np.float32)
    total = np.asarray(all_counts[kept].sum(1)).ravel().astype(float)
    obs = atlas.obs
    del atlas
    meta = scores.iloc[kept].copy()
    meta["exon_prop"] = obs["exon_prop"].values[kept].astype(float)
    meta["mito"] = obs["cellranger_percent_mito"].values[kept].astype(float)
    meta["total_umi"] = total
    expression = sp.diags(1e4 / total) @ counts
    expression.data = np.log1p(expression.data)
    expression = expression.tocsc()
    detection = np.asarray((counts > 0).mean(0)).ravel()
    column = {gene: i for i, gene in enumerate(ensembl)}
    symbols = annotation["symbol"].reindex(ensembl).values

    def set_score(genes: list[str]) -> np.ndarray:
        """Mean standardised expression of the genes of a set detected in at least 1% of the nuclei."""
        columns = [column[g] for g in genes if g in column and detection[column[g]] >= rules["min_detection"]]
        dense = expression[:, columns].toarray()
        return ((dense - dense.mean(0)) / (dense.std(0) + 1e-9)).mean(1)

    meta["positional_1"] = set_score(sets[POSITIONAL_GC_RICH])
    meta["positional_2"] = set_score(sets[POSITIONAL_CHR4])
    for gene in rules["marker_genes"]:
        found = np.flatnonzero(symbols == gene)
        meta["expr_" + gene] = expression[:, found[0]].toarray().ravel() if len(found) else np.nan
    meta["natriuretic"] = meta[["expr_" + gene for gene in rules["natriuretic_genes"]]].mean(1)

    # ---- features of the manifold: variable genes outside all programs and marker lists
    excluded = set(pd.read_csv(resource_path("excluded_genes.tsv"), sep="\t")["ensembl_id"])
    barred = program_genes | set(markers) | excluded
    on_used_chromosome = np.array([annotation["chr"].get(g, "MT") not in EXCLUDED_CHROMOSOMES for g in ensembl])
    eligible = np.array([g not in barred for g in ensembl]) & on_used_chromosome & (detection >= rules["min_detection"])
    candidates = ad.AnnData(expression[:, eligible].tocsr())
    candidates.var_names = ensembl[eligible]
    candidates.obs_names = cells[kept]
    candidates.obs["donor"] = meta["donor"].astype(str).values
    sc.pp.highly_variable_genes(candidates, flavor="seurat", n_top_genes=rules["n_variable_genes"], batch_key="donor")
    features = candidates[:, candidates.var["highly_variable"]].copy()
    log("variable genes", features.n_vars)
    feature_table = pd.DataFrame(
        {"ensembl_id": features.var_names, "symbol": annotation["symbol"].reindex(features.var_names).values}
    )
    feature_table.to_csv(result_path("trajectory", "manifold_features.tsv"), sep="\t", index=False)

    # ---- technical covariates out, scaling, principal components, integration over donors
    dense = features.X.toarray().astype(np.float64)
    covariates = ["log10_umi", "exon_prop", "mito", "positional_1", "positional_2"]
    design = np.column_stack([np.ones(len(meta))] + [meta[name] for name in covariates])
    dense -= design @ np.linalg.lstsq(design, dense, rcond=None)[0]
    features.X = dense
    sc.pp.scale(features, max_value=10)
    sc.tl.pca(features, n_comps=rules["n_components"], svd_solver="arpack", random_state=seed())
    log("principal components done")
    harmony = harmonypy.run_harmony(
        features.obsm["X_pca"],
        features.obs,
        "donor",
        max_iter_harmony=rules["harmony_max_iterations"],
        random_state=seed(),
    )
    integrated = np.asarray(harmony.Z_corr)
    integrated = integrated.T if integrated.shape[0] != features.n_obs else integrated
    log("Harmony done", integrated.shape)
    table = meta.copy()
    for k in range(rules["n_components_in_table"]):
        table[f"hPC{k + 1}"] = integrated[:, k]
    table.index.name = "cell"
    table.to_csv(result_path("trajectory", "cm_manifold_stage1.tsv.gz"), sep="\t", float_format="%.5g")
    np.save(result_path("trajectory", "harmony_pcs.npy"), integrated.astype(np.float32))

    # ---- gene panel of tradeSeq: variable genes chosen without excluding program members
    panel_detection = rules["panel_min_detection"]
    panel_eligible = (
        np.array([g not in excluded for g in ensembl]) & on_used_chromosome & (detection >= panel_detection)
    )
    panel_candidates = ad.AnnData(expression[:, panel_eligible].tocsr())
    panel_candidates.var_names = ensembl[panel_eligible]
    panel_candidates.obs["donor"] = meta["donor"].astype(str).values
    sc.pp.highly_variable_genes(
        panel_candidates, flavor="seurat", n_top_genes=rules["panel_n_variable_genes"], batch_key="donor"
    )

    def detected(gene: str) -> bool:
        return gene in column and detection[column[gene]] >= panel_detection

    panel = set(panel_candidates.var_names[panel_candidates.var["highly_variable"]])
    panel |= {gene for gene in sets[STRESS] + sets[HOMEOSTATIC] if detected(gene)}
    panel |= {gene for gene in markers if detected(gene)}
    for name in rules["panel_regulators"]:
        found = np.flatnonzero(symbols == name)
        if len(found) and detection[found[0]] >= panel_detection:
            panel.add(ensembl[found[0]])
    panel_columns = np.array(sorted(column[gene] for gene in panel))
    log("tradeSeq gene panel", len(panel_columns))

    donors = meta["donor"].astype(str).values
    subsample = []
    for donor in pd.unique(donors):
        of_donor = np.flatnonzero(donors == donor)
        n = min(rules["tradeseq_nuclei_per_donor"], len(of_donor))
        subsample += list(rng.choice(of_donor, n, replace=False))
    subsample = np.sort(np.array(subsample))
    nnz = write_triplets(counts[subsample][:, panel_columns], result_path("trajectory", "ts_counts"))
    panel_genes = ensembl[panel_columns]
    gene_table = pd.DataFrame(
        {
            "ensembl_id": panel_genes,
            "symbol": symbols[panel_columns],
            "detection": detection[panel_columns],
            "class": [gene_class(gene, sets, program_genes, markers) for gene in panel_genes],
            "in_manifold_features": np.isin(panel_genes, features.var_names),
        }
    )
    gene_table.to_csv(result_path("trajectory", "ts_genes.tsv"), sep="\t", index=False)
    pd.DataFrame({"cell": cells[kept][subsample]}).to_csv(
        result_path("trajectory", "ts_cells.tsv"), sep="\t", index=False
    )
    summary = {
        "n_nuclei": int(len(kept)),
        "n_donors": int(len(pd.unique(meta["donor"]))),
        "n_features": int(features.n_vars),
        "barred_genes": int(len(barred)),
        "n_tradeseq_nuclei": int(len(subsample)),
        "n_tradeseq_genes": int(len(panel_columns)),
        "nnz": nnz,
        "seed": seed(),
        "scanpy": sc.__version__,
    }
    with open(result_path("trajectory", "manifold.json"), "w") as handle:
        json.dump(summary, handle, indent=1)
    log("done")


if __name__ == "__main__":
    main()
