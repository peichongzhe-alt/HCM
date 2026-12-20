# Resources

Small tables that the analysis reads from the repository. All of them are also part of the supplementary tables
of the paper.

| File | Content |
|---|---|
| `recurrent_programs.tsv` | The eight recurrent programs, 50 genes each, in rank order (`MP`, `ensembl_id`, `rank`, `symbol`). `MP_5` is the mechano-stress program and `MP_4` the homeostatic program; `MP_1` and `MP_2` are the two positional programs. |
| `published_markers.tsv` | The 110 published markers of cardiomyocyte states and stress, with their sources (state markers of two atlases and ten canonical stress markers). |
| `functional_modules.tsv` | Nine functional modules fixed before the analysis (Reactome pathways and two short marker lists), used as comparator gene sets. |
| `gwas_prioritised_genes.tsv` | Genes prioritised at common-variant loci of hypertrophic cardiomyopathy (Tadros et al. 2025). |
| `excluded_genes.tsv` | Cytosolic ribosomal, mitochondrial and sex-linked genes that cannot become features of the manifold. |
| `datasets.tsv` | The public data sets used and their role in the study (Supplementary Table 1). `cohort_key` is the key of a tissue cohort in `config/`; `register_id` is the prefix that sample identifiers of some input tables carry. |
