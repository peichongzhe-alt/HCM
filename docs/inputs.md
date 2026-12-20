# Inputs

Every input is declared in [`config/paths.yaml`](../config/paths.yaml) under `inputs` and is looked up by its key
(for example `discovery.cardiomyocyte_counts`). Paths are relative to the data root, `data/` by default; set
`HCMPROG_DATA` to use another root, or `HCMPROG_PATHS` to use a private copy of the file.

All data are public. Accession numbers and references are listed in
[`resources/datasets.tsv`](../resources/datasets.tsv) (Supplementary Table 1 of the paper).

There are two kinds of inputs:

- **Downloads** are used as deposited.
- **Processed inputs** are produced from the public data by the steps that precede this repository: quality control
  and cell-type annotation of the atlas, per-donor factorisation and clustering into recurrent programs, cell-type
  deconvolution of the spatial transcriptomes, gene-based association, and in silico deletion. The Methods of the
  paper describe these steps; the tables below give the content that the scripts expect.

## Reference (`reference.*`)

| Key | Kind | Content |
|---|---|---|
| `ensembl_gtf` | download | Ensembl release 98 gene annotation (`Homo_sapiens.GRCh38.98.gtf.gz`). Chromosome, position, symbol and biotype of every gene are read from it. |
| `ncbi_gene_info` | download | NCBI Gene table of *Homo sapiens* (`Homo_sapiens.gene_info.gz`): symbol, chromosome, cytogenetic band, Ensembl cross-reference. |
| `gene_master` | processed | One row per Ensembl gene with the columns `ensembl_id` and `display_symbol` (one unambiguous symbol per gene). |

## Discovery atlas (`discovery.*`)

Single-nucleus RNA sequencing of the left ventricle of 16 non-failing, 15 hypertrophic and 11 dilated hearts
(Chaffin et al. 2022).

| Key | Content |
|---|---|
| `cardiomyocyte_counts` | `.h5ad`, raw counts (corrected for ambient RNA) of the cardiomyocyte nuclei. `var`: `ensembl_id`. `obs`: `donor_id`, `group` (`NF`, `HCM`, `DCM`), `state_primary` (state assigned by the reference classifier: `vCM1`, `vCM2`, `vCM3_stressed`, ..., `Unknown`), `sex`, `age`, `lvef`, `exon_prop`, `cellranger_percent_mito`, `ambient_score_cb`, `cellranger_doublet_scores`. |
| `stromal_counts` | `.h5ad`, raw counts of fibroblast and endothelial nuclei. `var`: `ensembl_id`. `obs`: `donor_id`, `group`, `coarse` (`FB`, `EC`). |
| `atlas_umap` | Table of all nuclei indexed by nucleus: `UMAP1`, `UMAP2`, `donor_id`, `disease`, `coarse` (lineage). |
| `cardiomyocyte_umap` | Table of cardiomyocyte nuclei indexed by nucleus: `UMAP1`, `UMAP2`. |
| `reference_nuclei`, `reference_nuclei_meta` | `.h5ad` with raw counts of up to 500 nuclei per lineage and donor (`var`: `ensembl_id`), and its nucleus table (`donor_id`, `disease`, `cell_type`), in the same order. |
| `lineage_expression` | One row per donor, lineage and gene: `donor_id`, `disease`, `group` (lineage code such as `CM`, `FB`, `EC`, `PC`, `SMC`, `Myeloid`), `n_cells`, `symbol`, `ensembl_id`, `detection` (fraction of nuclei with a count), `mean_lnCP10k`. |
| `regulon_nuclei`, `regulon_activity` | The nuclei of the regulon analysis (column `cell_id`; 500 per donor) and their regulon activities (nuclei x regulons, AUCell). |
| `hotspot_pairs` | Local autocorrelation of pairs of program members on the nearest-neighbour graph of each donor (Hotspot): `patient`, `MP`, `gene_a`, `gene_b`, `z`, `setting`, `model`. |

## Recurrent programs (`programs.*`)

Output of the per-donor non-negative matrix factorisation and of the clustering into recurrent programs. The
resulting eight programs themselves are shipped in [`resources/recurrent_programs.tsv`](../resources/).

| Key | Content |
|---|---|
| `candidate_programs` | One row per candidate (one factor of one donor): `program`, `sample_key` (donor), `group`, `K` (rank), `robust_selected`. |
| `candidate_top_genes` | The 50 top genes of every candidate: `program`, `ensembl_id`, `rank`, `nmf_basis_score`, `symbol`. |
| `membership` | Robust candidates and the recurrent program they belong to: `program`, `sample_key`, `group`, `K`, `MP`. |
| `plot_order` | Order of the robust candidates in the similarity map: `program`, `plot_order`. |
| `similarity` | Overlap of every pair of robust candidates: `program1`, `program2`, `overlap_count`, `jaccard_percent`. |

## Second cohort (`second_cohort.*`)

Septal myectomy specimens and donor hearts (Liu et al. 2023): single nuclei and spatial transcriptomes.

| Key | Content |
|---|---|
| `cardiomyocyte_counts` | `.h5ad`, raw counts of cardiomyocyte nuclei. `var`: `ensembl_id`. `obs`: `donor_id`, `group`, `state`. |
| `visium` | `.h5ad`, raw counts of all spots of the eight sections. `var`: `gene_ids` (Ensembl identifiers); `obs` is indexed by spot identifier. |
| `visium_spots` | One row per spot: `spot_id`, `section`, `patient`, `array_row`, `array_col`, `x`, `y`, and for every lineage `abundance_<lineage>` and `share_<lineage>` (cell2location against the discovery atlas). |

## Tissue cohorts (`tissue.<cohort>.*`)

Bulk RNA sequencing of myocardium: three myectomy cohorts, one end-stage cohort and one cohort with aortic
stenosis. Each cohort has two files.

| Key | Content |
|---|---|
| `samples` | `sample_id`, `group` (`HCM`, a control label, or `AS` for aortic stenosis), `molecular_sex_call` (`M` or `F`; other values are excluded), `chaffin_overlap` (true for individuals who are also donors of the discovery atlas), `age`, `genotype`. |
| `counts` | Gene-level counts: `ensembl_id` and one column per sample. |

## Perturbation series (`perturbation.*`)

| Key | Kind | Content |
|---|---|---|
| `knockin_two_ages` | download | Normalised counts of hearts of cMyBP-C R502W knock-in and wild-type mice at 3 and 18 weeks (GSE326721). |
| `knockin_mavacamten` | download | Expected counts of the 24-week cohort: wild type, untreated and mavacamten-treated knock-in mice (GSE326720). |
| `organoid_mavacamten`, `organoid_vehicle_nifedipine` | download | Expected counts of human cardiac organoids after 8 h of mavacamten (GSE307013), and of vehicle and nifedipine from the same experiment (GSE270406). |
| `crispr_counts`, `crispr_guides` | download | In vivo CRISPR perturbation of mouse cardiomyocytes (Zenodo record 20495835): `combined_output.h5ad` and the nucleus-to-guide table `all_guides_cache.csv`. |

## Digital spatial profiling (`spatial_profiling.*`)

| Key | Kind | Content |
|---|---|---|
| `counts` | download | Whole-transcriptome counts of the areas of illumination (`InitialDataset.csv`: `TargetName`, `CodeClass`, one column per area). |
| `areas` | processed | One row per area: `aoi`, `set` (`primary` for cardiomyocyte areas), `patient`, `P_Fibrosis`, `P_Disarray`, `Echo_LVEF`. |
| `patient_stage` | processed | `row` (`patient`), `patient`, `stage_group` (contains `end_stage` for explanted hearts). |

## Genetics (`genetics.*`) and in silico deletion (`in_silico_deletion.*`)

| Key | Kind | Content |
|---|---|---|
| `gwas_summary` | download | Harmonised summary statistics of the genome-wide association study of hypertrophic cardiomyopathy (GWAS Catalog GCST90435254, GRCh38). |
| `magma_genes` | processed | Gene-based association computed with MAGMA from these summary statistics (`.genes.out`: `GENE`, `CHR`, `START`, `STOP`, `NSNPS`, `ZSTAT`, `P`). |
| `clingen_validity` | download | ClinGen gene-disease validity table (CSV export). |
| `program_summary` | processed | In silico deletion of every program member with a fine-tuned transcriptome foundation model: `program`, `target` (Ensembl identifier), `n_valid` (patients), `median_excess` (shift beyond matched control genes), ... |
| `excess_shift` | processed | The same per patient and member. |

## Prior knowledge (`priors.*`)

| Key | Source |
|---|---|
| `collectri` | CollecTRI regulons (`CollecTRI_regulons.csv`, Zenodo record 8192729): `source`, `target`, `weight`. |
| `progeny` | PROGENy footprints, the 500 most responsive genes per pathway, as returned by `decoupler.op.progeny(organism="human", top=500)` and saved as a tab-separated table. |
| `cistarget_*` | cisTarget hg38 motif rankings (collection v10, clustered) for the two regions around the transcription start site, and the motif-to-factor annotation table. |
| `nichenet_*` | NicheNet v2 human ligand-target matrix and ligand-receptor network (Zenodo record 7074291). |
| `dgidb_interactions` | Drug-gene interaction table of DGIdb (`interactions.tsv`). |
