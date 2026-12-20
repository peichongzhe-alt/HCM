#!/usr/bin/env python
"""Is the disease difference a shift inside one cardiomyocyte state, or a change in state composition?

Discovery atlas: mean log expression of every gene per donor in three strata (all cardiomyocyte nuclei, nuclei
of the main state only, nuclei of the stressed state only). Genes are standardised across donors inside a stratum
and a gene-set score is the mean over its members. Differences between donor groups (Cohen's d) are compared with
1,000 random gene sets matched on chromosome and expression tenth, and re-estimated with sex and age as covariates.

Outputs (disease_shift/): donor_meta.tsv, group_effects.tsv, donor_scores.tsv
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import statsmodels.api as sm

from hcmprog.annotation import load_annotation
from hcmprog.config import input_path, param, result_path, seed
from hcmprog.genesets import all_program_genes, load_programs
from hcmprog.log import make_logger, wide_console
from hcmprog.matching import deciles, matched_sets
from hcmprog.nuclei import load_counts
from hcmprog.stats import cohen_d, empirical_p


def donor_table(nuclei, donors, states) -> pd.DataFrame:
    """One row per donor: group, sex, age, ejection fraction, nuclei, share of the stressed and main states."""
    meta = nuclei.obs.groupby("donor_id", observed=True).agg(
        group=("group", "first"),
        sex=("sex", "first"),
        age=("age", "first"),
        lvef=("lvef", "first"),
        n_cm=("group", "size"),
    )
    meta.index = meta.index.astype(str)
    meta["frac_stressed"] = pd.Series(states == param("states.stressed")).groupby(donors).mean()
    meta["frac_vCM1"] = pd.Series(states == param("states.main")).groupby(donors).mean()
    return meta


def donor_profiles(nuclei, donors, states, donor_ids, strata):
    """Mean log expression, detection rate and number of nuclei per stratum and donor."""
    mean, detection, n_nuclei = ({s["name"]: {} for s in strata} for _ in range(3))
    for donor in donor_ids:
        of_donor = np.flatnonzero(donors == donor)
        expression = nuclei.counts[of_donor].astype(np.float32).tocsr(copy=True)
        expression = expression.multiply((1e4 / nuclei.total[of_donor])[:, None]).tocsr()
        expression.data = np.log1p(expression.data)
        state = states[of_donor]
        for stratum in strata:
            in_stratum = np.ones(len(of_donor), bool) if stratum["state"] is None else (state == stratum["state"])
            if in_stratum.sum() < stratum["min_nuclei"]:
                continue
            subset = expression[in_stratum]
            mean[stratum["name"]][donor] = np.asarray(subset.mean(0)).ravel()
            detection[stratum["name"]][donor] = np.asarray((subset > 0).mean(0)).ravel()
            n_nuclei[stratum["name"]][donor] = int(in_stratum.sum())
    return mean, detection, n_nuclei


def adjusted_effects(score: np.ndarray, donors: pd.DataFrame, disease_groups) -> tuple[dict, int]:
    """Group coefficients (in residual standard deviations) of a linear model with sex and age."""
    design = pd.DataFrame({"const": 1.0}, index=donors.index)
    for group in disease_groups:
        if (donors["group"] == group).any():
            design[group] = (donors["group"] == group).astype(float)
    design["male"] = (donors["sex"].astype(str).str.lower() == "male").astype(float)
    design["age"] = pd.to_numeric(donors["age"], errors="coerce")
    complete = design.notna().all(1).values
    fit = sm.OLS(score[complete], design[complete]).fit()
    effects = {g: (fit.params[g] / np.sqrt(fit.scale), fit.pvalues[g]) for g in disease_groups if g in design}
    return effects, int(complete.sum())


def main() -> None:
    log = make_logger()
    rng = np.random.default_rng(seed())
    rules, groups = param("within_state"), param("groups")
    reference, disease_groups = groups["reference"], groups["disease"]
    contrasts = [(group, reference) for group in disease_groups] + [tuple(disease_groups)]
    sets, _, _, modules = load_programs()
    gene_sets = {name: sets[name] for name in rules["gene_sets"]}
    gene_sets.update(modules)

    nuclei = load_counts(input_path(param("cohorts.discovery.counts")), load_annotation())
    in_any_program = np.isin(nuclei.ensembl, list(all_program_genes(sets)))
    donors, states = nuclei.text("donor_id"), nuclei.text(param("cohorts.discovery.state_column"))
    meta = donor_table(nuclei, donors, states)
    mean, detection, n_nuclei = donor_profiles(nuclei, donors, states, meta.index, rules["strata"])
    meta.to_csv(result_path("disease_shift", "donor_meta.tsv"), sep="\t", float_format="%.5f")

    rows, score_tables = [], []
    for stratum in (s["name"] for s in rules["strata"]):
        donor_ids = [donor for donor in meta.index if donor in mean[stratum]]
        profile = np.vstack([mean[stratum][donor] for donor in donor_ids])
        detected = np.vstack([detection[stratum][donor] for donor in donor_ids])
        kept = np.flatnonzero((detected.mean(0) >= rules["min_detection"]) & nuclei.usable)
        z = profile[:, kept]
        expression, spread = z.mean(0), z.std(0)
        z = (z - z.mean(0)) / np.where(spread > 0, spread, 1)
        chromosome, decile, eligible = nuclei.chromosome[kept], deciles(expression), ~in_any_program[kept]
        of_stratum = meta.loc[donor_ids]
        group = of_stratum["group"].values
        log(
            "stratum",
            stratum,
            "donors",
            len(donor_ids),
            dict(pd.Series(group).value_counts()),
            "genes",
            len(kept),
        )

        scores = pd.DataFrame(index=donor_ids)
        for name, genes in gene_sets.items():
            members = np.flatnonzero(np.isin(nuclei.ensembl[kept], genes))
            if len(members) < rules["min_genes"]:
                continue
            score = z[:, members].mean(1)
            scores[name] = score
            random_sets = matched_sets(members, chromosome, decile, eligible, param("null_sets.donor_effect"), rng)
            null_scores = np.vstack([z[:, columns].mean(1) for columns in random_sets])
            for a, b in contrasts:
                if (group == a).sum() < rules["min_donors_per_group"] or (group == b).sum() < rules[
                    "min_donors_per_group"
                ]:
                    continue
                observed = cohen_d(score[group == a], score[group == b])
                null = np.array([cohen_d(v[group == a], v[group == b]) for v in null_scores])
                rows.append(
                    {
                        "stratum": stratum,
                        "gene_set": name,
                        "n_genes": len(members),
                        "contrast": f"{a} vs {b}",
                        "n_a": int((group == a).sum()),
                        "n_b": int((group == b).sum()),
                        "cohen_d": observed,
                        "null_mean": null.mean(),
                        "null_q025": np.quantile(null, 0.025),
                        "null_q975": np.quantile(null, 0.975),
                        "p_matched": empirical_p(observed, null),
                    }
                )
            effects, n_model = adjusted_effects(score, of_stratum, disease_groups)
            for g, (effect, p_value) in effects.items():
                rows.append(
                    {
                        "stratum": stratum,
                        "gene_set": name,
                        "n_genes": len(members),
                        "contrast": f"{g} vs {reference}, adjusted for sex and age",
                        "n_a": int((group == g).sum()),
                        "n_b": int((group == reference).sum()),
                        "cohen_d": effect,
                        "p_matched": np.nan,
                        "p_model": p_value,
                        "n_model": n_model,
                    }
                )
        scores.insert(0, "group", group)
        scores.insert(1, "n_nuclei", [n_nuclei[stratum][donor] for donor in donor_ids])
        scores.insert(2, "frac_stressed", of_stratum["frac_stressed"].values)
        scores.insert(0, "stratum", stratum)
        scores.index.name = "donor"
        score_tables.append(scores.reset_index())

    effects = pd.DataFrame(rows)
    effects.to_csv(result_path("disease_shift", "group_effects.tsv"), sep="\t", index=False, float_format="%.5g")
    pd.concat(score_tables).to_csv(
        result_path("disease_shift", "donor_scores.tsv"), sep="\t", index=False, float_format="%.5f"
    )

    wide_console()
    shown = effects[effects.gene_set.isin(rules["gene_sets"]) & ~effects.contrast.str.contains("adjusted")]
    print(shown.drop(columns=["p_model", "n_model"], errors="ignore").round(3).to_string(index=False))
    log("[done]")


if __name__ == "__main__":
    main()
