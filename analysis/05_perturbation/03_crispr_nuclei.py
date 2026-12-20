#!/usr/bin/env python
"""In vivo CRISPR perturbation of mouse cardiomyocytes: does disrupting a cardiomyopathy gene move the programs
in the nuclei that carry the guide?

Per nucleus: counts scaled to 10,000 and log-transformed, residual on log10 total count within the sample,
standardised per gene; the score of a program is the mean over the mouse orthologues of its members (the
targeted genes are left out of the score of their own test). Over nuclei that carry one to eight guides:

    score ~ sample + log10 total count + log(number of guides) + carries a guide of the target (or class)

Two independent calibrations of the t statistic of the last term:
  matched sets   the same model for 300 random gene sets matched on detection tenth
  permutation    2,000 permutations of the guide sets between nuclei of the same sample (classes of targets only)

Requires: perturbation/orthologues.tsv (01_contrast_effects.R)
Outputs (perturbation/): perturbseq_nucleus_level.tsv, perturbseq_nuclei_scores.tsv.gz
"""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd

from hcmprog.config import input_path, param, result_path, seed
from hcmprog.genesets import STRESS, load_programs
from hcmprog.log import make_logger, wide_console
from hcmprog.matching import deciles
from hcmprog.scoring import zscore
from hcmprog.stats import empirical_p


class GuideModel:
    """Linear model of a per-nucleus score on sample, depth and number of guides, plus one indicator."""

    def __init__(self, sample: np.ndarray, log_depth: np.ndarray, n_guides: np.ndarray):
        samples = pd.get_dummies(sample).values.astype(float)
        log_guides = np.log(n_guides)
        self.base = np.column_stack([samples, log_depth - log_depth.mean(), log_guides - log_guides.mean()])
        self.projector = np.linalg.pinv(self.base)
        self.df = len(sample) - self.base.shape[1] - 1

    def residual(self, values: np.ndarray) -> np.ndarray:
        """Residual of a vector, or of every column of a matrix, on the base design."""
        return values - self.base @ (self.projector @ values)

    def indicator_t(self, residual_scores: np.ndarray, indicator: np.ndarray):
        """Coefficient and t statistic of the indicator for every column of residualised scores."""
        r = indicator - self.base @ (self.projector @ indicator)
        ss = r @ r
        beta = (r @ residual_scores) / ss
        rss = (residual_scores * residual_scores).sum(0) - beta * beta * ss
        return beta, beta / np.sqrt(rss / self.df / ss)


def gene_symbol_case(target: str) -> str:
    """Mouse gene symbol of a guide target (targets are written in mixed case in the guide table)."""
    return target[:1].upper() + target[1:].lower()


def residual_expression(counts, total, sample, log_depth, kept) -> np.ndarray:
    """Standardised residual of log expression on log10 total count, within each sample."""
    z = np.zeros((counts.shape[0], len(kept)), np.float32)
    for name in np.unique(sample):
        rows = sample == name
        expression = np.log1p(counts[rows][:, kept].toarray() / total[rows, None] * 1e4)
        design = np.column_stack([np.ones(rows.sum()), log_depth[rows] - log_depth[rows].mean()])
        expression -= design @ np.linalg.lstsq(design, expression, rcond=None)[0]
        spread = expression.std(0)
        z[rows] = expression / np.where(spread > 0, spread, 1)
    return z


def main() -> None:
    log = make_logger()
    rng = np.random.default_rng(seed())
    rules = param("crispr")
    n_sets, n_permutations = param("null_sets.crispr"), rules["n_permutations"]
    sets, _, _, _ = load_programs()
    orthologues = pd.read_csv(result_path("perturbation", "orthologues.tsv"), sep="\t")
    best = orthologues.sort_values("support_n", ascending=False).drop_duplicates("human_ensembl")
    mouse_of = best.set_index("human_ensembl")["mouse"]

    # ---- nuclei and guides
    adata = ad.read_h5ad(input_path("perturbation.crispr_counts"))
    counts = adata.X.tocsr().astype(np.float32)
    genes, cells = np.array(adata.var_names.astype(str)), np.array(adata.obs_names.astype(str))
    sample_all = np.array([cell.split("_")[0] for cell in cells])
    total_all = np.asarray(counts.sum(1)).ravel()
    guides = pd.read_csv(input_path("perturbation.crispr_guides"))
    guides["target"] = guides["gRNA"].str.split("-").str[0].str.rsplit("_", n=1).str[0]
    guides = guides[guides["name"].isin(set(cells))].drop_duplicates(["name", "target"])
    n_guides_all = guides.groupby("name")["gRNA"].size().reindex(cells).fillna(0).values
    used = np.flatnonzero((n_guides_all >= 1) & (n_guides_all <= rules["max_guides"]))
    log("nuclei", counts.shape, "| with 1 to", rules["max_guides"], "guides:", len(used))

    # ---- expression of the used nuclei
    sample, n_guides, log_depth = sample_all[used], n_guides_all[used], np.log10(total_all[used])
    detection = np.asarray((counts[used] > 0).mean(0)).ravel()
    kept = np.flatnonzero(detection >= rules["min_detection"])
    z = residual_expression(counts[used], total_all[used], sample, log_depth, kept)
    kept_genes = genes[kept]
    column = {gene: j for j, gene in enumerate(kept_genes)}
    decile = deciles(detection[kept])

    # ---- program members as mouse orthologues, and matched random sets
    members = {}
    for name in rules["scored_sets"]:
        mouse = [mouse_of.get(gene) for gene in sets[name]]
        members[name] = np.array(sorted({column[g] for g in mouse if isinstance(g, str) and g in column}), dtype=int)
        log(name, "orthologues scored", len(members[name]))
    eligible = np.ones(len(kept_genes), bool)
    eligible[np.unique(np.concatenate(list(members.values())))] = False

    def matched_random_sets(columns: np.ndarray) -> list[np.ndarray]:
        drawn = [rng.choice(np.flatnonzero(eligible & (decile == decile[c])), n_sets) for c in columns]
        return [np.unique(row) for row in np.column_stack(drawn)]

    random_sets = {name: matched_random_sets(columns) for name, columns in members.items()}

    # ---- model
    model = GuideModel(sample, log_depth, n_guides)
    position = {cell: i for i, cell in enumerate(cells[used])}
    targeted = guides[guides["name"].isin(position)]
    nuclei_of = targeted.groupby("target")["name"].apply(lambda names: np.array(sorted({position[n] for n in names})))
    log("targets with nuclei", len(nuclei_of))
    null_scores = {
        name: model.residual(np.column_stack([zscore(z[:, columns].mean(1)) for columns in random_sets[name]]))
        for name in members
    }
    program_scores = {name: model.residual(zscore(z[:, columns].mean(1)))[:, None] for name, columns in members.items()}

    def score_without(name: str, left_out: set[str]) -> tuple[np.ndarray, int]:
        """Residualised score of a program without the targeted genes, and the number of genes scored."""
        columns = np.array([c for c in members[name] if kept_genes[c] not in left_out])
        if len(columns) == len(members[name]):
            return program_scores[name], len(columns)
        return model.residual(zscore(z[:, columns].mean(1)))[:, None], len(columns)

    def permuted(indicator: np.ndarray) -> np.ndarray:
        """Indicator with the guide sets exchanged between nuclei of the same sample."""
        shuffled = indicator.copy()
        for name in np.unique(sample):
            rows = np.flatnonzero(sample == name)
            shuffled[rows] = indicator[rows][rng.permutation(len(rows))]
        return shuffled

    rows = []

    def test(label: str, kind: str, nuclei: np.ndarray, left_out: set[str]) -> None:
        indicator = np.zeros(len(used))
        indicator[nuclei] = 1.0
        if indicator.sum() < rules["min_nuclei"]:
            return
        permutations = [permuted(indicator) for _ in range(n_permutations)] if kind == "class" else []
        for name in members:
            scores, n_genes = score_without(name, left_out)
            beta, t = (float(v[0]) for v in model.indicator_t(scores, indicator))
            null_t = model.indicator_t(null_scores[name], indicator)[1]
            row = {
                "label": label,
                "kind": kind,
                "n_nuclei": int(indicator.sum()),
                "gene_set": name,
                "n_genes": n_genes,
                "beta_sd": beta,
                "t": t,
                "null_sets_mean_t": null_t.mean(),
                "null_sets_sd_t": null_t.std(),
                "z_vs_matched_sets": (t - null_t.mean()) / null_t.std(),
                "p_matched_sets": empirical_p(t, null_t),
            }
            if kind == "class":
                permuted_t = np.array([float(model.indicator_t(scores, p)[1][0]) for p in permutations])
                row.update(
                    perm_mean_t=permuted_t.mean(),
                    perm_sd_t=permuted_t.std(),
                    p_permutation=empirical_p(t, permuted_t),
                )
            rows.append(row)

    # ---- classes of targets, then single targets
    classes = {}
    for label, targets in rules["target_classes"].items():
        present = [target for target in targets if target in nuclei_of.index]
        if present:
            nuclei = np.unique(np.concatenate([nuclei_of[target] for target in present]))
            classes[label] = (nuclei, {gene_symbol_case(target) for target in present})
    for label, (nuclei, left_out) in classes.items():
        log("class", label, "| nuclei", len(nuclei))
        test(label, "class", nuclei, left_out)
    for target, nuclei in nuclei_of.items():
        if len(nuclei) >= rules["min_nuclei"]:
            test(target, "target", nuclei, {gene_symbol_case(target)})
    table = pd.DataFrame(rows)
    table.insert(0, "max_guides", rules["max_guides"])
    table.to_csv(
        result_path("perturbation", "perturbseq_nucleus_level.tsv"),
        sep="\t",
        index=False,
        float_format="%.4f",
    )

    # ---- per-nucleus mechano-stress score, residual on the base design, with the class indicator (for display)
    per_nucleus = []
    for label, (nuclei, left_out) in classes.items():
        scores, n_genes = score_without(STRESS, left_out)
        carries = np.zeros(len(used), bool)
        carries[nuclei] = True
        per_nucleus.append(
            pd.DataFrame(
                {
                    "target_class": label,
                    "nucleus": cells[used],
                    "sample": sample,
                    "n_guides": n_guides.astype(int),
                    "carries_guide": carries,
                    "score_residual": scores[:, 0],
                    "n_genes_scored": n_genes,
                }
            )
        )
    pd.concat(per_nucleus).to_csv(
        result_path("perturbation", "perturbseq_nuclei_scores.tsv.gz"),
        sep="\t",
        index=False,
        float_format="%.4f",
    )

    wide_console()
    print("\n===== classes of targets")
    print(table[table.kind == "class"].round(3).to_string(index=False))
    log("[done]")


if __name__ == "__main__":
    main()
