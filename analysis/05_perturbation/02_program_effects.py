#!/usr/bin/env python
"""Response of the programs to a pathogenic sarcomere variant, myosin inhibition and calcium-channel blockade.

The effect of a gene set in a contrast is the mean moderated t of its measured members (mouse series: of their
orthologues). It is compared with 2,000 random gene sets in which every member is replaced by a non-program gene of
the same tenth of average expression (human organoids: of the same chromosome as well). Besides the programs, the
functional modules, the published markers outside the mechano-stress program and the contraction module without
program genes are tested as comparators.

Requires: perturbation/effects.tsv.gz, orthologues.tsv (01_contrast_effects.R)
Outputs (perturbation/): program_effects.tsv, member_effects.tsv
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from hcmprog.annotation import load_annotation, symbol_to_chromosome
from hcmprog.config import param, result_path, seed
from hcmprog.genesets import HOMEOSTATIC, STRESS, all_program_genes, load_programs
from hcmprog.log import make_logger, wide_console
from hcmprog.matching import deciles, matched_sets
from hcmprog.stats import empirical_p

MEMBER_COLUMNS = ["human", "symbol", "logFC", "t", "P.Value", "adj.P.Val", "AveExpr"]
REVERSAL_PAIRS = (
    ("knockin_vs_wildtype_18wk", "mavacamten_vs_untreated_knockin"),
    ("knockin_vs_wildtype_24wk", "mavacamten_vs_untreated_knockin"),
    ("knockin_vs_wildtype_18wk", "knockin_vs_wildtype_24wk"),
    ("knockin_vs_wildtype_18wk", "knockin_vs_wildtype_3wk"),
    ("organoid_mavacamten_vs_DMSO", "organoid_nifedipine_vs_DMSO"),
)


def tested_sets(sets, markers, modules, rules) -> dict[str, list[str]]:
    """Gene sets as Ensembl identifiers: programs, modules and the two comparator sets."""
    program_genes = all_program_genes(sets)
    tested = {name: sets[name] for name in rules["gene_sets"]}
    tested.update(modules)
    tested["markers_outside_MP5"] = [gene for gene in markers if gene not in set(sets[STRESS])]
    contraction = modules[rules["contraction_module"]]
    tested["M1_without_program_genes"] = [gene for gene in contraction if gene not in program_genes]
    return tested


def main() -> None:
    log = make_logger()
    rng = np.random.default_rng(seed())
    rules = param("perturbation")
    annotation = load_annotation()
    sets, symbol, markers, modules = load_programs()
    symbol_of = annotation["symbol"].to_dict()

    def to_symbol(gene: str) -> str:
        return symbol_of.get(gene, symbol.get(gene, gene))

    set_symbols = {
        name: [to_symbol(g) for g in genes] for name, genes in tested_sets(sets, markers, modules, rules).items()
    }
    program_symbols = {to_symbol(gene) for gene in all_program_genes(sets)}
    marker_symbols = {symbol_of.get(gene, gene) for gene in markers}
    chromosome_of = symbol_to_chromosome(annotation)

    effects = pd.read_csv(result_path("perturbation", "effects.tsv.gz"), sep="\t")
    orthologues = pd.read_csv(result_path("perturbation", "orthologues.tsv"), sep="\t")
    mouse_to_human = orthologues.dropna(subset=["mouse", "human"]).drop_duplicates("mouse").set_index("mouse")["human"]

    rows, member_tables = [], []
    for contrast, genes in effects.groupby("contrast", sort=False):
        genes = genes.dropna(subset=["symbol", "t"]).drop_duplicates("symbol").reset_index(drop=True)
        is_mouse = genes["gene_id"].astype(str).str.startswith("ENSMUSG").all()
        genes["human"] = genes["symbol"].map(mouse_to_human) if is_mouse else genes["symbol"]
        genes = genes.dropna(subset=["human"]).drop_duplicates("human").reset_index(drop=True)
        human, t = genes["human"].values, genes["t"].values
        decile = deciles(genes["AveExpr"].values)
        eligible = ~np.isin(human, list(program_symbols))
        # mouse series: random sets are matched on expression only
        if is_mouse:
            chromosome = np.array(["all"] * len(human))
        else:
            chromosome = chromosome_of.reindex(human).fillna("NA").astype(str).values
        row_of = {gene: i for i, gene in enumerate(human)}
        fdr = genes["adj.P.Val"].values
        for name, symbols in set_symbols.items():
            measured = np.array(sorted({row_of[s] for s in symbols if s in row_of}))
            if len(measured) < rules["min_measured"]:
                continue
            observed = t[measured].mean()
            random_sets = matched_sets(
                measured, chromosome, decile, eligible, param("null_sets.perturbation"), rng, not is_mouse
            )
            null = np.array([t[columns].mean() for columns in random_sets])
            rows.append(
                {
                    "contrast": contrast,
                    "species": "mouse" if is_mouse else "human",
                    "gene_set": name,
                    "n_members": len(symbols),
                    "n_measured": len(measured),
                    "mean_t": observed,
                    "null_mean": null.mean(),
                    "null_sd": null.std(),
                    "z": (observed - null.mean()) / null.std(),
                    "p_matched": empirical_p(observed, null),
                    "n_up": int((t[measured] > 0).sum()),
                    "n_fdr05_up": int(((fdr[measured] < 0.05) & (t[measured] > 0)).sum()),
                    "n_fdr05_down": int(((fdr[measured] < 0.05) & (t[measured] < 0)).sum()),
                }
            )
            if name in (STRESS, HOMEOSTATIC):
                members = genes.iloc[measured][MEMBER_COLUMNS].copy()
                members.insert(0, "gene_set", name)
                members.insert(0, "contrast", contrast)
                members["published_marker"] = members["human"].isin(marker_symbols)
                member_tables.append(members)
        log(contrast, "genes with a human symbol", len(genes))

    program_effects, member_effects = pd.DataFrame(rows), pd.concat(member_tables)
    program_effects.to_csv(
        result_path("perturbation", "program_effects.tsv"), sep="\t", index=False, float_format="%.5g"
    )
    member_effects.to_csv(result_path("perturbation", "member_effects.tsv"), sep="\t", index=False, float_format="%.5g")
    report(program_effects, member_effects, list(set_symbols), list(effects["contrast"].drop_duplicates()))
    log("[done]")


def report(program_effects, member_effects, set_order, contrast_order) -> None:
    """Console summary: z per gene set and contrast, and the correlation of member effects between contrasts."""
    wide_console()
    z = program_effects.pivot(index="gene_set", columns="contrast", values="z").reindex(set_order)[contrast_order]
    print("\nz of the gene-set effect against matched random sets (rows: gene sets; columns: contrasts)")
    print(z.round(1).to_string())
    by_member = member_effects.pivot_table(index=["gene_set", "human"], columns="contrast", values="t")
    for name in (STRESS, HOMEOSTATIC):
        for a, b in REVERSAL_PAIRS:
            pair = by_member.loc[name][[a, b]].dropna()
            if len(pair) >= 8:
                rho, p_value = spearmanr(pair[a], pair[b])
                print(
                    f"{name}: Spearman across members, {a} versus {b}: "
                    f"rho = {rho:.3f} (P = {p_value:.3g}, n = {len(pair)})"
                )


if __name__ == "__main__":
    main()
