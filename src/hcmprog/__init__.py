"""Shared library of the analysis of cardiomyocyte gene programs in hypertrophic cardiomyopathy.

The step scripts under ``analysis/`` and ``tables/`` import this package; nothing in it runs on import.

Modules
-------
config       locations of inputs and outputs, analysis parameters (``config/*.yaml``)
annotation   Ensembl gene annotation, chromosomes and chromosome arms
genesets     recurrent programs, published markers, functional modules
matching     random gene sets matched on chromosome and expression
scoring      within-donor residual expression and program scores
nuclei       count matrices of single nuclei and per-donor subsampling
spatial      spot arrays of the spatial transcriptomes
stats        effect sizes, empirical P values, multiple testing
log          time-stamped console messages
public_names names used in the paper for the identifiers of the analysis tables
"""

__version__ = "1.0.0"
