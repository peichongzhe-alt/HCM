# Pipeline

Every step is one script, run from the repository root. Steps are numbered in run order inside a stage, and the
stages are run in order ([`workflow/run_pipeline.sh`](../workflow/run_pipeline.sh)). Result directories are relative to
the results root (`results/` by default) and are declared in [`config/paths.yaml`](../config/paths.yaml).

## Steps

### 01 Chromosomal position of the programs &rarr; `positional/`

| Script | What it does | Writes |
|---|---|---|
| `01_member_chromosomes.py` | Chromosome and cytogenetic band of every member of the eight programs | `member_chromosomes.tsv` |
| `02_candidate_positional.py` | Candidates whose genes share a chromosome; recurrent programs obtained without them | `candidate_chromosome_counts.tsv`, `recluster_without_positional.tsv` |
| `03_member_covariation.py` | Mean pairwise correlation of the members inside each donor against random sets matched on chromosome and expression, and on expression only | `member_covariation.tsv` |
| `04_chromosome_arm_covariation.py` | Correlation between the scores of chromosome arms in cardiomyocytes, fibroblasts and endothelial cells | `arm_correlation_<cell type>.tsv`, `positional_program_covariation.tsv` |

### 02 Structure of the two programs &rarr; `program_axis/`, `display_tables/`, `program_tables/`

| Script | What it does | Writes |
|---|---|---|
| `01_axis_structure.py` | Within-donor scores in both cohorts: anticorrelation, gene-by-gene correlation, continuity, association of every gene with the scores | `program_axis/<cohort>_donor_axis.tsv`, `_cells.tsv.gz`, `_member_gene_gene_r.tsv`, `_gene_association.tsv`, `_marker_contrast.tsv`, `_state_by_score_decile.tsv` |
| `02_member_gradient.py` | Each gene along a score that does not contain it; robustness of the anticorrelation to nuclear quality | `program_axis/<cohort>_gene_by_score_decile.tsv`, `_axis_robustness.tsv` |
| `03_nuclei_scores.py` | Scores of every cardiomyocyte nucleus that are comparable between donors | `display_tables/cm_nuclei_scores.tsv.gz` |
| `04_single_nucleus_tables.py` | Atlas sample, program classes, lineage levels, marker-positive nuclei, shift decomposition, local autocorrelation | `program_tables/*.tsv` |
| `05_program_recurrence.py` | Robust per-donor programs and the donors that carry each member | `program_tables/robust_program_annotation.tsv`, `member_by_donor_recurrence.tsv` |
| `06_go_enrichment.R` | Gene Ontology terms of the two programs | `program_tables/go_enrichment_*.tsv`, `go_enrichment_objects.rds` |
| `07_state_class_flow.py` | Nuclei by donor group, annotated state and program class | `program_tables/flow_cardiomyocyte_group_state_class.tsv` |

### 03 Manifold, pseudotime and differential abundance &rarr; `trajectory/`

| Script | What it does | Writes |
|---|---|---|
| `01_manifold.py` | Donor-integrated manifold without program genes; counts of the gene panel for a balanced subsample | `cm_manifold_stage1.tsv.gz`, `harmony_pcs.npy`, `ts_counts_*.bin`, `ts_genes.tsv`, `ts_cells.tsv` |
| `02_graph_embedding.py` | Neighbour graph, UMAP, diffusion map, Leiden clusters, PAGA | `cm_manifold_cells.tsv.gz`, `paga_connectivities.tsv`, `knn_graph.npz` |
| `03_phate.py` | PHATE embedding | adds columns to `cm_manifold_cells.tsv.gz` |
| `04_cluster_resolutions.py` | Leiden clusters at further resolutions | adds columns to `cm_manifold_cells.tsv.gz` |
| `05_slingshot_tradeseq.R` | Principal curve from low to high natriuretic peptide expression; genes associated with pseudotime; cascade modules | `lineage_cluster_qc.tsv`, `slingshot_*.tsv`, `tradeseq_association.tsv`, `tradeseq_smoothers_log1p.tsv.gz` |
| `06_tradeseq_conditions.R` | One smoother per donor group; condition test | `tradeseq_condition_test.tsv`, `tradeseq_condition_smoothers.tsv.gz`, `tradeseq_conditions_fit.rds` |
| `07_differential_abundance.R` | Neighbourhood abundance between donor groups | `milo_da.tsv`, `milo_object.rds` |
| `08_pseudotime_gene_trends.py` | Donor-level trend of every gene given library size; bin means; program scores along the path | `pseudotime_gene_donor_trend.tsv.gz`, `pseudotime_*_by_donor*.tsv`, `pseudotime_bin_expression_*.tsv.gz` |
| `09_pseudotime_regulon_trends.py` | Donor-level trend of regulon activity | `pseudotime_regulon_trend.tsv` |

### 04 Disease shift in donors and tissue &rarr; `disease_shift/`, `pressure_overload/`, `load_marker/`

| Script | What it does | Writes |
|---|---|---|
| `01_within_state_effects.py` | Group differences of the program scores in all nuclei and inside states, against matched random sets | `group_effects.tsv`, `donor_scores.tsv`, `donor_meta.tsv` |
| `02_pseudobulk_export.py` | Donor pseudobulk counts per stratum | `pseudobulk_<stratum>.tsv.gz`, `pseudobulk_donors.tsv` |
| `03_geneset_tests.R` | voom, camera and fry in the donor pseudobulk and in four tissue cohorts; random-effects estimate per gene | `geneset_tests.tsv`, `member_gene_level.tsv`, `gene_level_all.tsv.gz`, `sample_scores.tsv`, `tissue_meta_gene_level.tsv.gz` |
| `04_tissue_pooled_sets.R` | Gene-set tests on the pooled tissue estimate | `tissue_pooled_set_tests.tsv` |
| `05_pressure_overload.R` | Donor hearts, aortic stenosis and hypertrophic cardiomyopathy in one cohort | `pressure_overload/*.tsv` |
| `06_load_marker.R` | Program scores against *NPPB* and *NPPA* inside patients | `load_marker/sample_table.tsv`, `correlations.tsv` |

### 05 Perturbation series &rarr; `perturbation/`

| Script | What it does | Writes |
|---|---|---|
| `01_contrast_effects.R` | Gene-level effects of seven contrasts (knock-in at three ages, mavacamten in mice, two drugs in organoids); orthologues | `effects.tsv.gz`, `expression_*.tsv.gz`, `samples*.tsv`, `orthologues.tsv` |
| `02_program_effects.py` | Mean effect of every gene set per contrast against matched random sets | `program_effects.tsv`, `member_effects.tsv` |
| `03_crispr_nuclei.py` | Program scores of nuclei that carry guides against classes of genes, with two calibrations | `perturbseq_nucleus_level.tsv`, `perturbseq_nuclei_scores.tsv.gz` |

### 06 Regulators &rarr; `regulation/`

| Script | What it does | Writes |
|---|---|---|
| `01_motif_enrichment.py` | cisTarget recovery of the gene sets, calibrated against matched random sets | `cistarget_top_motifs.tsv`, `cistarget_coverage.tsv` |
| `02_target_activity.py` | Activity of curated target sets and pathway footprints along the programs and in every perturbation contrast | `collectri_*.tsv`, `progeny_*.tsv` |

### 07 Cell-cell communication &rarr; `communication/`, `ligand_activity/`

| Script | What it does | Writes |
|---|---|---|
| `01_database_genes.R` | Genes of the ligand-receptor database | `communication/input/db_genes.txt` |
| `02_export_reference.py` | Reference nuclei with cardiomyocytes split into thirds of the program score | `communication/input/` |
| `03_cellchat.R donor` / `pooled` | One model per donor (inference) and per disease group (display) | `communication/per_donor/`, `communication/pooled/` |
| `04_cellchat_summary.R` | Paired tests, top against bottom third, across donors | `incoming_lr_high_vs_low.tsv`, `incoming_pathway_*.tsv` |
| `05_cellchat_views.R` | Merged views of the pooled models | `views_<group>.rds`, `information_flow_*.tsv`, `signalling_role_*.tsv` |
| `06_ligand_activity.R` | Ligand activities for the programs against matched random sets | `ligand_activity/*.tsv` |

### 08 Spatial niche &rarr; `spatial/`, `spatial_multiview/`

| Script | What it does | Writes |
|---|---|---|
| `01_program_scores.py` | Scores of spots from cardiomyocyte-restricted members; neighbourhood, distance profile, autocorrelation | `spot_scores.tsv.gz`, `section_summary.tsv`, `neighbourhood_association.tsv`, `distance_to_fibroblast_rich.tsv`, `member_cell_type_specificity.tsv` |
| `02_patient_summary.py` | The same statistics with the patient as the unit | `patient_summary.tsv` |
| `03_gene_level.py` | Gradient towards fibroblast-rich spots of every cardiomyocyte-restricted gene | `gene_spatial.tsv` |
| `04_niche_genes.py` | Lineages and genes in the neighbourhood of stress-high myocardium | `neighbourhood_by_score_bin.tsv`, `gene_score_association_in_situ.tsv.gz`, `receptor_ligand_in_situ.tsv` |
| `05_spatial_profiling.py` | Program scores against histological grades of cardiomyocyte areas | `geomx_grade_association.tsv`, `geomx_area_scores.tsv` |
| `06_multiview.R` | Multi-view model of the program score from lineage abundances | `spatial_multiview/*.tsv` |

### 09 Genetics &rarr; `curated_genes/`, `gwas/`

| Script | What it does | Writes |
|---|---|---|
| `01_curated_gene_sets.py` | Overlap of the programs with curated cardiomyopathy and myopathy genes and with genes prioritised at common-variant loci | `reference_gene_sets.tsv`, `overlap_tests.tsv`, `clingen_rows_of_program_members.tsv` |
| `02_gwas_tables.py` | Gene-based association with program membership; variants at the *FLNC* locus | `magma_genes_annotated.tsv`, `flnc_region_variants.tsv.gz` |

### 10 Synthesis &rarr; `member_evidence/`, `display_tables/`

| Script | What it does | Writes |
|---|---|---|
| `01_member_evidence.py` | One row per member with eight lines of evidence | `member_evidence/member_evidence.tsv` |
| `02_display_gene_tables.py` | Gene-level statistics of every system side by side | `display_tables/gene_table_all_systems.tsv.gz`, `clingen_reference_sets.tsv` |
| `03_spot_gene_expression.py` | Expression of selected genes in every spot | `display_tables/visium_gene_expression.tsv.gz` |

## What each figure reads

### Figure 1 &middot; [`figures/main/fig1.R`](../figures/main/fig1.R)

- `program_axis/` `liu_cells.tsv.gz`
- `program_tables/` `atlas_lineage_summary.tsv`, `atlas_umap_sample.tsv.gz`, `flow_cardiomyocyte_group_state_class.tsv`, `go_enrichment_objects.rds`, `lineage_program_level.tsv`, `member_by_donor_recurrence.tsv`, `program_plane_sample.tsv.gz`, `robust_program_annotation.tsv`
- inputs (`config/paths.yaml`): `programs.similarity`

### Figure 2 &middot; [`figures/main/fig2.R`](../figures/main/fig2.R)

- `disease_shift/` `donor_scores.tsv`
- `positional/` `member_covariation.tsv`
- `program_axis/` `discovery_member_gene_gene_r.tsv`
- `program_tables/` `donor_program_class_fractions.tsv`, `hotspot_member_local_correlation.tsv`, `marker_positive_delta_by_donor.tsv`, `marker_positive_nuclei_sample.tsv.gz`, `program_plane_sample.tsv.gz`
- also: `resources/recurrent_programs.tsv`

### Figure 3 &middot; [`figures/main/fig3.R`](../figures/main/fig3.R)

- `program_tables/` `kitagawa_decomposition.tsv`
- `trajectory/` `cm_manifold_cells.tsv.gz`, `lineage_cluster_qc.tsv`, `milo_da.tsv`, `milo_object.rds`, `pseudotime_donor_median.tsv`, `pseudotime_fifth_expression_by_donor.tsv`, `pseudotime_gene_donor_trend.tsv.gz`, `slingshot_curves.tsv`, `slingshot_pseudotime.tsv.gz`, `tradeseq_association.tsv`, `tradeseq_condition_test.tsv`, `tradeseq_conditions_fit.rds`, `tradeseq_smoothers_log1p.tsv.gz`

### Figure 4 &middot; [`figures/main/fig4.R`](../figures/main/fig4.R)

- `disease_shift/` `geneset_tests.tsv`, `member_gene_level.tsv`, `member_logcpm.tsv.gz`, `pseudobulk_donors.tsv`, `sample_scores.tsv`, `tissue_meta_gene_level.tsv.gz`, `tissue_pooled_set_tests.tsv`
- `load_marker/` `correlations.tsv`, `sample_table.tsv`
- `member_evidence/` `member_evidence.tsv`
- `pressure_overload/` `gene_level_all.tsv.gz`, `geneset_tests.tsv`
- also: `resources/recurrent_programs.tsv`

### Figure 5 &middot; [`figures/main/fig5.R`](../figures/main/fig5.R)

- `communication/` `incoming_lr_by_donor.tsv.gz`, `incoming_lr_high_vs_low.tsv`, `incoming_pathway_total_high_vs_low.tsv`, `information_flow_to_cardiomyocyte_thirds_HCM.tsv`, `pooled/<group>/cellchat.rds`, `views_HCM.rds`
- `display_tables/` `gene_table_all_systems.tsv.gz`
- `regulation/` `collectri_activity_summary.tsv`, `progeny_activity_summary.tsv`
- `trajectory/` `pseudotime_bin_expression_all.tsv.gz`, `pseudotime_gene_donor_trend.tsv.gz`
- inputs (`config/paths.yaml`): `priors.collectri`
- also: `resources/recurrent_programs.tsv`

### Figure 6 &middot; [`figures/main/fig6.R`](../figures/main/fig6.R)

- `communication/` `incoming_lr_high_vs_low.tsv`
- `spatial/` `distance_to_fibroblast_rich.tsv`, `gene_score_association_in_situ.tsv.gz`, `gene_spatial.tsv`, `neighbourhood_by_score_bin.tsv`, `section_summary.tsv`, `spot_scores.tsv.gz`
- `spatial_multiview/` `importances.tsv`, `improvements.tsv`

### Figure 7 &middot; [`figures/main/fig7.R`](../figures/main/fig7.R)

- `gwas/` `flnc_region_variants.tsv.gz`, `magma_genes_annotated.tsv`
- `member_evidence/` `member_evidence.tsv`
- `perturbation/` `effects.tsv.gz`, `expression_knockin_mavacamten.tsv.gz`, `orthologues.tsv`, `perturbseq_nuclei_scores.tsv.gz`, `perturbseq_nucleus_level.tsv`, `samples_knockin_mavacamten.tsv`
- inputs (`config/paths.yaml`): `in_silico_deletion.excess_shift`, `in_silico_deletion.program_summary`
- also: `resources/functional_modules.tsv`, `resources/recurrent_programs.tsv`

### Supplementary Figure 1 &middot; [`figures/supplementary/figS1.R`](../figures/supplementary/figS1.R)

- `positional/` `arm_correlation_<cell type>.tsv`, `member_chromosomes.tsv`, `member_covariation.tsv`

### Supplementary Figure 2 &middot; [`figures/supplementary/figS2.R`](../figures/supplementary/figS2.R)

- `member_evidence/` `member_evidence.tsv`
- `program_axis/` `discovery_axis_robustness.tsv`, `discovery_gene_by_score_decile.tsv`, `liu_axis_robustness.tsv`, `liu_gene_by_score_decile.tsv`

### Supplementary Figure 3 &middot; [`figures/supplementary/figS3.R`](../figures/supplementary/figS3.R)

- `trajectory/` `cm_manifold_cells.tsv.gz`, `lineage_cluster_qc.tsv`, `pseudotime_density_by_donor_bin.tsv`, `pseudotime_donor_median.tsv`, `pseudotime_gene_donor_trend.tsv.gz`, `pseudotime_member_rho_by_donor.tsv`, `pseudotime_program_scores_by_donor_bin.tsv`, `slingshot_curves.tsv`, `slingshot_lineages.tsv`, `slingshot_pseudotime.tsv.gz`

### Supplementary Figure 4 &middot; [`figures/supplementary/figS4.R`](../figures/supplementary/figS4.R)

- `disease_shift/` `geneset_tests.tsv`, `member_gene_level.tsv`, `sample_scores.tsv`
- `member_evidence/` `member_evidence.tsv`
- also: cohort names (`config/analysis.yaml`), sample tables of the tissue cohorts (`tissue.<cohort>.samples`)

### Supplementary Figure 5 &middot; [`figures/supplementary/figS5.R`](../figures/supplementary/figS5.R)

- `regulation/` `collectri_activity_summary.tsv`, `collectri_donor_scores_MP5_offlist.tsv`, `collectri_donor_scores_matched_null_MP5_offlist.tsv`, `progeny_activity_summary.tsv`
- `trajectory/` `pseudotime_gene_donor_trend.tsv.gz`

### Supplementary Figure 6 &middot; [`figures/supplementary/figS6.R`](../figures/supplementary/figS6.R)

- `communication/` `incoming_lr_high_vs_low.tsv`, `incoming_pathway_high_vs_low.tsv`, `incoming_pathway_total_by_donor.tsv`, `incoming_pathway_total_high_vs_low.tsv`

### Supplementary Figure 7 &middot; [`figures/supplementary/figS7.R`](../figures/supplementary/figS7.R)

- `display_tables/` `visium_gene_expression.tsv.gz`
- `spatial/` `gene_spatial.tsv`, `patient_summary.tsv`, `receptor_ligand_in_situ.tsv`, `section_summary.tsv`, `spot_scores.tsv.gz`
- `spatial_multiview/` `improvements.tsv`

### Supplementary Figure 8 &middot; [`figures/supplementary/figS8.R`](../figures/supplementary/figS8.R)

- `curated_genes/` `overlap_tests.tsv`
- `disease_shift/` `gene_level_all.tsv.gz`
- `display_tables/` `clingen_reference_sets.tsv`, `gene_table_all_systems.tsv.gz`

### Supplementary Figure 9 &middot; [`figures/supplementary/figS9.R`](../figures/supplementary/figS9.R)

- `member_evidence/` `member_evidence.tsv`
- `perturbation/` `expression_knockin_mavacamten.tsv.gz`, `expression_organoid.tsv.gz`, `program_effects.tsv`, `samples_knockin_mavacamten.tsv`, `samples_organoid.tsv`

## Tables

| Script | Reads | Writes (`tables/`) |
|---|---|---|
| `tables/01_table1.py` | `member_evidence/`, `disease_shift/`, `trajectory/`, in silico deletion summary | `Table1.tsv`, `Table1.md` |
| `tables/02_supplementary_tables.py` | result tables of every stage, `resources/datasets.tsv`, source data of Supplementary Figs. 5a and 8b | `Supplementary_Tables_1_to_11.xlsx`, `SUPPLEMENTARY_TABLES_INDEX.tsv` |
| `tables/03_source_data.py` | `figures/main/source_data/`, `figures/supplementary/source_data/` | `Source_Data_Main_Figures.xlsx`, `Source_Data_Supplementary_Figures.xlsx` |

The table scripts copy values only. Identifiers in column names and cells are replaced by the names of the paper
([`src/hcmprog/public_names.py`](../src/hcmprog/public_names.py)), and every workbook is read back cell by cell
before it replaces an earlier one.
