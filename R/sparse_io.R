# Sparse matrices written by the Python steps (src/hcmprog/io.py): three flat binary files <prefix>_i.bin,
# <prefix>_j.bin (zero-based indices, 32-bit integers) and <prefix>_x.bin (values, 32-bit floats).

# Read the triplets as a list(i, j, x) with zero-based indices.
read_triplets <- function(prefix) {
  n <- file.size(paste0(prefix, "_x.bin")) / 4
  list(
    i = readBin(paste0(prefix, "_i.bin"), "integer", n = n, size = 4),
    j = readBin(paste0(prefix, "_j.bin"), "integer", n = n, size = 4),
    x = readBin(paste0(prefix, "_x.bin"), "numeric", n = n, size = 4)
  )
}

# Genes x nuclei matrix from triplets written as nuclei x genes (the orientation of the Python steps).
read_genes_by_nuclei <- function(prefix, genes, nuclei) {
  t <- read_triplets(prefix)
  Matrix::sparseMatrix(
    i = t$j + 1L, j = t$i + 1L, x = t$x,
    dims = c(length(genes), length(nuclei)), dimnames = list(genes, nuclei)
  )
}
