<h1 align="center">A load-responsive Z-disc stress gene program<br/>in cardiomyocytes of hypertrophic cardiomyopathy</h1>

<p align="center">
  <em>Analysis and figure code for</em><br/>
  <strong>Multiscale transcriptomics reveals a load-responsive Z-disc stress gene program<br/>
  in cardiomyocytes of hypertrophic cardiomyopathy</strong>
</p>

<p align="center">
  <a href="LICENSE"><img alt="License: MIT" src="https://img.shields.io/badge/license-MIT-2B547E.svg"></a>
  <img alt="Python 3.10+" src="https://img.shields.io/badge/python-3.10%2B-2B547E.svg">
  <img alt="R 4.5" src="https://img.shields.io/badge/R-4.5-2B547E.svg">
  <img alt="Data: public" src="https://img.shields.io/badge/data-public-568170.svg">
</p>

---

## Overview

Hypertrophic cardiomyopathy places the cardiomyocyte under sustained contractile load. This repository contains the
code that follows cardiomyocyte gene programs from a single-nucleus atlas of 42 human hearts through tissue
cohorts, spatial transcriptomes, perturbation series and human genetics.

- **Two opposed programs.** Gene programs are derived inside each donor and kept if they recur across donors. A
  50-gene *mechano-stress program* of Z-disc and thin-filament genes (*FLNC*, *NRAP*, *ANKRD1*, *ACTA1* ...) opposes
  a *homeostatic program* in the cardiomyocytes of every donor.
- **A positional safeguard.** Two of the eight recurrent programs turn out to be sets of genes of the same
  chromosomes. Every gene-set statistic is therefore compared with random gene sets matched on chromosome and
  expression.
- **A continuous path.** Cardiomyocytes lie on one path between the two programs, and diseased hearts shift along
  it, mostly inside the annotated cell states.
- **Load, not cause.** The program is raised in myectomy and end-stage myocardium and in aortic stenosis, borders
  matrix-producing fibroblasts in tissue, contains cardiomyopathy genes, rises when Z-disc genes are disrupted in
  vivo and falls under myosin inhibition.

```mermaid
flowchart LR
    D[("Public data<br/>single nuclei · bulk tissue<br/>spatial · perturbation · GWAS")] --> P["Recurrent programs<br/>(per-donor factorisation)"]
    P --> S1["01 Chromosomal position"]
    P --> S2["02 Structure of the two programs"]
    S2 --> S3["03 Manifold and pseudotime"]
    S2 --> S4["04 Disease shift in donors and tissue"]
    S2 --> S5["05 Perturbation series"]
    S5 --> S6["06 Regulators"]
    S2 --> S7["07 Cell-cell communication"]
    S7 --> S8["08 Spatial niche"]
    S2 --> S9["09 Genetics"]
    S3 & S4 & S5 & S8 & S9 --> S10["10 Evidence per member"]
    S1 & S3 & S6 & S8 & S10 --> F["Figures 1-7 · Supplementary Figures 1-9<br/>Table 1 · Supplementary Tables 1-11 · Source data"]
```

## Repository layout

```
├── analysis/                 step scripts, one job per file, numbered in run order
│   ├── 01_positional/        chromosomal position of the programs
│   ├── 02_program_axis/      structure of the two programs inside donors
│   ├── 03_trajectory/        program-free manifold, pseudotime, differential abundance
│   ├── 04_disease_shift/     donor pseudobulk, tissue cohorts, pressure overload
│   ├── 05_perturbation/      knock-in mice, myosin inhibition, organoids, in vivo CRISPR
│   ├── 06_regulation/        motifs, curated target sets, pathway footprints
│   ├── 07_communication/     ligand-receptor inference, ligand activity
│   ├── 08_spatial/           spatial transcriptomes and digital spatial profiling
│   ├── 09_genetics/          curated disease genes, gene-based association
│   └── 10_synthesis/         evidence per member, tables shared by figures
├── figures/
│   ├── lib/                  theme, vocabularies and palettes, export, rule-based label placement
│   ├── main/                 fig1.R ... fig7.R
│   └── supplementary/        figS1.R ... figS9.R
├── tables/                   Table 1, supplementary tables, source-data workbooks
├── src/hcmprog/              Python library shared by the step scripts
├── R/                        R functions shared by the step and figure scripts
├── config/
│   ├── paths.yaml            where inputs are and where outputs go (relative paths)
│   └── analysis.yaml         seed, thresholds, numbers of random sets, gene panels, cohorts
├── resources/                program gene lists and other small tables read by the code
├── environment/              Python requirements, R package installer
├── workflow/run_pipeline.sh  runs every step in order
└── docs/                     inputs, pipeline, software environment
```

## Getting started

**1. Install**

```bash
git clone <repository-url> && cd <repository>
pip install -e ".[all]"                       # Python library and its dependencies
Rscript environment/install_r_packages.R      # R packages that are missing
```

**2. Point the code at the data**

All data are public; [`resources/datasets.tsv`](resources/datasets.tsv) lists the accession numbers and
[`docs/inputs.md`](docs/inputs.md) describes every input the scripts read. Most inputs are used as deposited; the
others are products of the processing that precedes this code (quality control and annotation of the atlas,
per-donor factorisation, deconvolution of the spatial spots, gene-based association, in silico deletion), described
in the Methods of the paper. Place the inputs under `data/` as laid out in [`config/paths.yaml`](config/paths.yaml),
or keep your own layout:

```bash
export HCMPROG_DATA=/path/to/data             # root of the inputs
export HCMPROG_RESULTS=/path/to/results       # root of the outputs (default: results/)
# or: export HCMPROG_PATHS=/path/to/my_paths.yaml   (a private copy of config/paths.yaml)
```

**3. Run**

Every script is run from the repository root and takes no path arguments.

```bash
python  analysis/02_program_axis/01_axis_structure.py      # one step
Rscript analysis/04_disease_shift/03_geneset_tests.R
Rscript figures/main/fig2.R                                 # one figure

workflow/run_pipeline.sh                                    # everything, in order
workflow/run_pipeline.sh 04_                                # one stage
```

Outputs are written to `results/<group>/` (tables), `results/figures/` (svg, pdf, png and tiff, with one
source-data table per panel) and `results/tables/`.

## Pipeline

| Stage | What it does | Main outputs |
|---|---|---|
| [`01_positional`](analysis/01_positional) | Chromosome of every program member; co-variation of members against random sets matched on chromosome and expression; correlation between chromosome arms in three cell types; recurrent programs without positional candidates | `positional/` |
| [`02_program_axis`](analysis/02_program_axis) | Within-donor scores of the two programs, their anticorrelation and continuity, gradients of individual members, robustness to nuclear quality; scores comparable between donors; program classes; functional annotation | `program_axis/`, `display_tables/`, `program_tables/` |
| [`03_trajectory`](analysis/03_trajectory) | Donor-integrated manifold built without program genes, principal curve from low to high natriuretic peptide expression, genes along pseudotime, differential abundance of neighbourhoods, donor-level trends | `trajectory/` |
| [`04_disease_shift`](analysis/04_disease_shift) | Shift of the programs inside cell states; competitive and self-contained gene-set tests in donor pseudobulk and four tissue cohorts with a random-effects estimate; aortic stenosis; load markers | `disease_shift/`, `pressure_overload/`, `load_marker/` |
| [`05_perturbation`](analysis/05_perturbation) | Gene-level effects in knock-in mice, under mavacamten and in organoids with composition-aware normalisation; program effects against matched random sets; in vivo CRISPR nuclei | `perturbation/` |
| [`06_regulation`](analysis/06_regulation) | Motif enrichment calibrated against matched random sets; activity of curated target sets and pathway footprints in human nuclei and in every perturbation contrast | `regulation/` |
| [`07_communication`](analysis/07_communication) | Ligand-receptor models per donor with cardiomyocytes split into thirds of the program score; paired tests across donors; ligand activity | `communication/`, `ligand_activity/` |
| [`08_spatial`](analysis/08_spatial) | Program scores of spots from cardiomyocyte-restricted genes; neighbourhood, distance to fibroblast-rich spots, autocorrelation; genes and cells of the niche; multi-view model; digital spatial profiling | `spatial/`, `spatial_multiview/` |
| [`09_genetics`](analysis/09_genetics) | Overlap with curated disease genes; gene-based association and the *FLNC* locus | `curated_genes/`, `gwas/` |
| [`10_synthesis`](analysis/10_synthesis) | Eight lines of evidence for every member; gene tables across systems | `member_evidence/`, `display_tables/` |

[`docs/pipeline.md`](docs/pipeline.md) lists every script with what it writes, and the result tables each figure
reads.

## Figures and tables

| Script | Output |
|---|---|
| [`fig1.R`](figures/main/fig1.R) | **Figure 1** Two opposed gene programs recur in the cardiomyocytes of human hearts |
| [`fig2.R`](figures/main/fig2.R) | **Figure 2** The two programs are coordinated modules that split the main cardiomyocyte state |
| [`fig3.R`](figures/main/fig3.R) | **Figure 3** Cardiomyocytes lie on a continuous path from the homeostatic to the mechano-stressed state |
| [`fig4.R`](figures/main/fig4.R) | **Figure 4** The program is raised in hypertrophic myocardium and under pressure overload |
| [`fig5.R`](figures/main/fig5.R) | **Figure 5** Targets of SRF and MITF follow the program, and stressed cardiomyocytes change their receptors |
| [`fig6.R`](figures/main/fig6.R) | **Figure 6** Mechano-stressed myocardium lies in fibroblast-rich, matrix-producing niches |
| [`fig7.R`](figures/main/fig7.R) | **Figure 7** Human genetics, in vivo editing and myosin inhibition converge on the program |
| [`01_table1.py`](tables/01_table1.py) | **Table 1** Members of the two programs with the broadest support |
| [`02_supplementary_tables.py`](tables/02_supplementary_tables.py) | **Supplementary Tables 1-11**, one workbook with one sheet per part of a table |
| [`03_source_data.py`](tables/03_source_data.py) | **Source data** of every figure panel, one workbook for the main and one for the supplementary figures |

<details>
<summary><strong>Supplementary figures</strong></summary>

| Script | Output |
|---|---|
| [`figS1.R`](figures/supplementary/figS1.R) | **Supplementary Figure 1** Two of the eight recurrent programs are sets of genes of the same chromosomes |
| [`figS2.R`](figures/supplementary/figS2.R) | **Supplementary Figure 2** All members along the axis in two cohorts, and technical robustness |
| [`figS3.R`](figures/supplementary/figS3.R) | **Supplementary Figure 3** Construction and robustness of the cardiomyocyte path |
| [`figS4.R`](figures/supplementary/figS4.R) | **Supplementary Figure 4** The programs in each myocardial cohort and in dilated cardiomyopathy |
| [`figS5.R`](figures/supplementary/figS5.R) | **Supplementary Figure 5** Transcription factors ranked across seven systems |
| [`figS6.R`](figures/supplementary/figS6.R) | **Supplementary Figure 6** Signals reaching stress-high and stress-low cardiomyocytes in every donor |
| [`figS7.R`](figures/supplementary/figS7.R) | **Supplementary Figure 7** The mechano-stress program in all myectomy sections |
| [`figS8.R`](figures/supplementary/figS8.R) | **Supplementary Figure 8** Curated disease genes in the two programs |
| [`figS9.R`](figures/supplementary/figS9.R) | **Supplementary Figure 9** Perturbation series in full |

</details>

Each figure is saved as `svg`, `pdf`, `png` and `tiff` (180 mm wide, 600 dpi) together with one source-data table
per panel. The table scripts run after the figures, because some supplementary tables reuse panel source data.

## Identifiers used in the code

The recurrent programs keep the identifiers they received when they were derived. Result tables use them in
column names and cell values; figures and exported tables translate them into the names of the paper
([`src/hcmprog/public_names.py`](src/hcmprog/public_names.py), [`figures/lib/style.R`](figures/lib/style.R)).

| Identifier | Meaning |
|---|---|
| `MP_5` | mechano-stress program (50 genes) |
| `MP5_listed` | its 16 members on the list of 110 published state and stress markers |
| `MP5_other` | its 34 members off that list: the *new members* |
| `MP_4` | homeostatic program |
| `MP_1`, `MP_2` | positional programs (chromosomes 1, 17, 19, 22; chromosome 4) |
| `MP_3`, `MP_6`, `MP_7`, `MP_8` | the other recurrent programs |
| `vCM1`, `vCM3_stressed` | main and stressed cardiomyocyte state of the reference annotation |
| `CM_low`, `CM_mid`, `CM_high` | cardiomyocytes of a donor by third of the mechano-stress score |
| `NF`, `HCM`, `DCM` | non-failing, hypertrophic and dilated hearts |

## Design principles

- **Configuration, not constants.** No script contains a path: data and result locations are declared once in
  `config/paths.yaml` (relative to the repository or to `HCMPROG_DATA` / `HCMPROG_RESULTS`), and the seed,
  thresholds, numbers of random sets, gene panels and cohorts in `config/analysis.yaml`. Only the page geometry of
  each figure stays in its script.
- **One file, one job.** Step scripts are short and numbered in run order; shared code lives in `src/hcmprog/` and
  `R/`, and scripts never import one another.
- **Matched random gene sets everywhere.** A gene-set statistic is reported next to random sets in which each
  member is replaced by a gene of the same chromosome and expression tenth (`hcmprog.matching`).
- **Reproducible draws.** One seed, one random number generator per script, a fixed order of draws.

## Reproducibility

Run with the package versions in [`docs/environment.md`](docs/environment.md), the scripts reproduce the result
tables behind the paper value for value, and the figure scripts redraw the published figures pixel for pixel. Two
points to know:

- The ligand-activity step (`07_communication/06_ligand_activity.R`) draws its random gene sets in parallel
  workers. The run behind the paper did so without fixed seeds; this code fixes one seed per comparison, so its
  z-scores are reproducible but differ slightly from those of Supplementary Table 11a (r = 0.998, median absolute
  difference 0.06). The ligand activities and their ranks, the senders and the receptors are identical.
- The two tradeSeq steps (`03_trajectory/05_slingshot_tradeseq.R`, `06_tradeseq_conditions.R`) start several worker
  processes. Run them with one linear-algebra thread per process (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1`), as
  `workflow/run_pipeline.sh` does; otherwise they are many times slower.

## Software

R 4.5 and Python 3.10 or later; package versions are listed in [`docs/environment.md`](docs/environment.md).
Rendering the figures needs `rsvg-convert` (librsvg) and the Arial font.

## Citation

If you use this code, please cite the paper (reference to be added on publication).

## License

Released under the [MIT License](LICENSE).
