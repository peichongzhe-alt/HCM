#!/usr/bin/env bash
# Run the steps of the analysis in order, from the repository root.
#
#   workflow/run_pipeline.sh              every step
#   workflow/run_pipeline.sh 04_          only the steps whose path contains "04_"
#   workflow/run_pipeline.sh figures/     only the figures
#
# Interpreters are taken from PYTHON and RSCRIPT (default: python, Rscript). Several steps need a machine with
# tens of gigabytes of memory; on a cluster, submit one stage per job instead of running everything in one go.
set -euo pipefail

cd "$(dirname "$0")/.."
PYTHON="${PYTHON:-python}"
RSCRIPT="${RSCRIPT:-Rscript}"
PATTERN="${1:-}"
export PYTHONPATH="$PWD/src${PYTHONPATH:+:$PYTHONPATH}"

STEPS=(
  "analysis/01_positional/01_member_chromosomes.py"
  "analysis/01_positional/02_candidate_positional.py"
  "analysis/01_positional/03_member_covariation.py"
  "analysis/01_positional/04_chromosome_arm_covariation.py"
  "analysis/02_program_axis/01_axis_structure.py"
  "analysis/02_program_axis/02_member_gradient.py"
  "analysis/02_program_axis/03_nuclei_scores.py"
  "analysis/02_program_axis/04_single_nucleus_tables.py"
  "analysis/02_program_axis/05_program_recurrence.py"
  "analysis/02_program_axis/06_go_enrichment.R"
  "analysis/02_program_axis/07_state_class_flow.py"
  "analysis/03_trajectory/01_manifold.py"
  "analysis/03_trajectory/02_graph_embedding.py"
  "analysis/03_trajectory/03_phate.py"
  "analysis/03_trajectory/04_cluster_resolutions.py"
  "analysis/03_trajectory/05_slingshot_tradeseq.R"
  "analysis/03_trajectory/06_tradeseq_conditions.R"
  "analysis/03_trajectory/07_differential_abundance.R"
  "analysis/03_trajectory/08_pseudotime_gene_trends.py"
  "analysis/03_trajectory/09_pseudotime_regulon_trends.py"
  "analysis/04_disease_shift/01_within_state_effects.py"
  "analysis/04_disease_shift/02_pseudobulk_export.py"
  "analysis/04_disease_shift/03_geneset_tests.R"
  "analysis/04_disease_shift/04_tissue_pooled_sets.R"
  "analysis/04_disease_shift/05_pressure_overload.R"
  "analysis/04_disease_shift/06_load_marker.R"
  "analysis/05_perturbation/01_contrast_effects.R"
  "analysis/05_perturbation/02_program_effects.py"
  "analysis/05_perturbation/03_crispr_nuclei.py"
  "analysis/06_regulation/01_motif_enrichment.py"
  "analysis/06_regulation/02_target_activity.py"
  "analysis/07_communication/01_database_genes.R"
  "analysis/07_communication/02_export_reference.py"
  "analysis/07_communication/03_cellchat.R donor"
  "analysis/07_communication/03_cellchat.R pooled"
  "analysis/07_communication/04_cellchat_summary.R"
  "analysis/07_communication/05_cellchat_views.R"
  "analysis/07_communication/06_ligand_activity.R"
  "analysis/08_spatial/01_program_scores.py"
  "analysis/08_spatial/02_patient_summary.py"
  "analysis/08_spatial/03_gene_level.py"
  "analysis/08_spatial/04_niche_genes.py"
  "analysis/08_spatial/05_spatial_profiling.py"
  "analysis/08_spatial/06_multiview.R"
  "analysis/09_genetics/01_curated_gene_sets.py"
  "analysis/09_genetics/02_gwas_tables.py"
  "analysis/10_synthesis/01_member_evidence.py"
  "analysis/10_synthesis/02_display_gene_tables.py"
  "analysis/10_synthesis/03_spot_gene_expression.py"
  "figures/main/fig1.R"
  "figures/main/fig2.R"
  "figures/main/fig3.R"
  "figures/main/fig4.R"
  "figures/main/fig5.R"
  "figures/main/fig6.R"
  "figures/main/fig7.R"
  "figures/supplementary/figS1.R"
  "figures/supplementary/figS2.R"
  "figures/supplementary/figS3.R"
  "figures/supplementary/figS4.R"
  "figures/supplementary/figS5.R"
  "figures/supplementary/figS6.R"
  "figures/supplementary/figS7.R"
  "figures/supplementary/figS8.R"
  "figures/supplementary/figS9.R"
  "tables/01_table1.py"
  "tables/02_supplementary_tables.py"
  "tables/03_source_data.py"
)

for step in "${STEPS[@]}"; do
  [[ "$step" == *"$PATTERN"* ]] || continue
  read -r script arguments <<<"$step"
  echo "===== $step  $(date '+%H:%M:%S')"
  # steps that fit models in parallel worker processes use one linear-algebra thread per worker
  run=(env)
  [[ "$script" == *tradeseq* ]] && run=(env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1)
  case "$script" in
    *.py) "${run[@]}" "$PYTHON" "$script" $arguments ;;
    *.R) "${run[@]}" "$RSCRIPT" "$script" $arguments ;;
  esac
done
echo "[done] $(date)"
