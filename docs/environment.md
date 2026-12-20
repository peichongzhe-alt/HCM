# Software environment

The analysis was run on Linux (aarch64) with R 4.5.3 and Python 3.10 / 3.11. Rendering the figures also needs the
command-line tool `rsvg-convert` (librsvg) and the Arial font.

## Python

Two environments were used. All steps run in the first one except those that need `decoupler`, `pyarrow`,
`harmonypy` or `phate` (`analysis/03_trajectory/01_manifold.py`, `03_phate.py` and `analysis/06_regulation/*`),
which ran in the second.

| Package | Environment 1 (Python 3.10) | Environment 2 (Python 3.11) |
|---|---|---|
| numpy | 1.26.4 | 2.4.6 |
| pandas | 2.2.3 | 2.3.3 |
| scipy | 1.13.1 | 1.17.1 |
| anndata | 0.11.4 | 0.12.19 |
| scanpy | 1.11.5 | 1.11.5 |
| scikit-learn | 1.7.2 | 1.9.1 |
| statsmodels | 0.15.0 | 0.15.0 |
| igraph / leidenalg | 1.0.0 / 0.12.0 | 1.0.0 / 0.12.0 |
| umap-learn | 0.5.12 | 0.6.0 |
| openpyxl | 3.1.5 | |
| PyYAML | 6.0.5 | 6.0.4 |
| decoupler | | 2.2.0 |
| harmonypy | | 2.1.0 |
| pyarrow | | 26.0.1 |
| phate | | 2.0.0 |

A single environment with current releases of these packages works as well; `hcmprog.compat` covers the one known
incompatibility between scanpy 1.11 and SciPy 1.15 or later.

## R

| Purpose | Packages (version) |
|---|---|
| Gene-set tests | limma (3.66.0), edgeR (4.8.2), fgsea (1.36.2), clusterProfiler (4.18.4), enrichplot (1.30.5), org.Hs.eg.db (3.22.0), babelgene (22.9) |
| Trajectory | slingshot (2.18.0), tradeSeq (1.24.0), miloR (2.6.0), SingleCellExperiment (1.32.0), BiocParallel (1.44.0), mgcv (1.9.4) |
| Communication and niche | CellChat (2.2.0.9001), nichenetr (2.2.1.1), mistyR (1.18.0), future (1.70.0) |
| Tables | data.table (1.17.8), dplyr (1.2.1), Matrix (1.7.5), jsonlite (2.0.0), yaml (2.3.12), stringr (1.6.0), igraph (2.3.4) |
| Figures | ggplot2 (4.0.3), patchwork (1.3.2), cowplot (1.2.0), ggtext (0.1.2), ggrepel (0.9.8), ggforce (0.5.0), ggalluvial (0.12.6), ggbeeswarm (0.7.3), ggdensity (1.0.1), ggdist (3.3.3), ggridges (0.5.7), ggnewscale (0.5.2), ggside (0.4.1), ggtern (4.0.0), ggcorrplot (0.3.0), ggradar (0.2), ggraph (2.2.2), ComplexHeatmap (2.26.1), circlize (0.4.18), mascarade (0.4.4), topr (2.0.4), gridGraphics (0.5.1), scales (1.4.0), ragg (1.5.2), svglite (2.2.2), systemfonts (1.3.2) |

`environment/install_r_packages.R` installs the packages that are missing; `environment/requirements.txt` lists the
Python packages.

## Reproducibility

Every random step (subsampling of nuclei, random gene sets, permutations, bootstrap) uses the seed set in
`config/analysis.yaml`. Each script creates one generator and draws from it in a fixed order, so a script
reproduces its tables exactly on the same software versions. The embeddings and clusterings of
`analysis/03_trajectory` depend on the releases of scanpy, umap-learn and leidenalg.
