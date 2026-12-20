# Gene sets of the study for the R scripts (counterpart of src/hcmprog/genesets.py).
#
# The recurrent programs keep the identifiers they received when they were derived (MP_1 to MP_8):
#   MP_5        mechano-stress program          MP5_listed  its members on the published marker list
#   MP_4        homeostatic program             MP5_other   its members off that list ("new members")
#   MP_1, MP_2  positional programs

STRESS <- "MP_5"
STRESS_LISTED <- "MP5_listed"
STRESS_NEW <- "MP5_other"
HOMEOSTATIC <- "MP_4"

# The 8 x 50 program members (columns MP, ensembl_id, rank, symbol).
load_program_table <- function() data.table::fread(resource_path("recurrent_programs.tsv"))

# Ensembl identifiers of the published cardiomyocyte state and stress markers.
load_marker_ids <- function() data.table::fread(resource_path("published_markers.tsv"))$ensembl_id

# Functional modules fixed before the analysis: name -> Ensembl identifiers, in file order.
load_modules <- function() {
  modules <- data.table::fread(resource_path("functional_modules.tsv"))
  split(modules$ensembl_id, factor(modules$module, levels = unique(modules$module)))
}

# The eight programs and the two halves of the mechano-stress program: name -> Ensembl identifiers.
load_program_sets <- function(programs = load_program_table(), markers = load_marker_ids()) {
  sets <- split(programs$ensembl_id, programs$MP)
  sets[[STRESS_LISTED]] <- intersect(sets[[STRESS]], markers)
  sets[[STRESS_NEW]] <- setdiff(sets[[STRESS]], markers)
  sets
}

# The two programs of the paper and the halves of the first, in the order used for displays.
focus_sets <- function(sets) sets[c(STRESS, STRESS_NEW, STRESS_LISTED, HOMEOSTATIC)]
