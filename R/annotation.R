# Gene annotation for the R steps: chromosome of every Ensembl gene, from the GTF file of the release used
# throughout (reads the compressed file with zcat and awk).

gene_chromosomes <- function(gtf = input_path("reference.ensembl_gtf")) {
  command <- paste0("zcat ", shQuote(gtf), " | awk -F'\\t' '$3==\"gene\"{print $1\"\\t\"$9}'")
  genes <- data.table::fread(cmd = command, header = FALSE, sep = "\t")
  ensembl_id <- sub('.*gene_id "([^"]+)".*', "\\1", genes$V2)
  stats::setNames(as.character(genes$V1), ensembl_id)
}
