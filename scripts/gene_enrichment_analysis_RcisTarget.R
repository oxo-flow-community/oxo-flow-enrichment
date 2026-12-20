# Port of upstream workflow/scripts/gene_enrichment_analysis_RcisTarget.R.
# snakemake@input[["genes"|"background_genes"|"database"|"motif2tf"]],
# snakemake@output[["result"]], snakemake@wildcards[["gene_set"]],
# snakemake@config[["rcistarget_parameters"]] and snakemake@threads become
# positional CLI arguments:
# <genes> <background_genes> <database> <motif2tf> <result> <gene_set>
# <motifAnnot_highConfCat(comma-joined)> <motifAnnot_lowConfCat(comma-joined)>
# <nesThreshold> <aucMaxRank_factor> <geneErnMethod> <geneErnMaxRank> <cores>
# Empty-input/zero-overlap early exits keep upstream's intentional
# empty-result handling (write a zero-byte output plus explicit .empty marker
# and exit 0). Tool exceptions
# are fail-closed instead: upstream's tryCatch error handler created an empty
# result and exited 0; the port logs the diagnostics and exits 1 without
# writing a result file (see README Deviations from upstream).

# load libraries
library("RcisTarget")
library("data.table")

# Load the empty-result marker helpers relative to this script.
args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else "scripts"
source(file.path(script_dir, "empty_result.R"))

process_genes <- function(input) {
  # Split the input string into individual gene names
  genes <- unlist(strsplit(input, "; "))

  # Remove bracketed text ending with a dot
  genes <- gsub("\\s*\\([^\\)]+\\)\\.", "", genes)

  # Remove duplicate gene names
  unique_genes <- unique(genes)

  # Join the unique gene names back into a single string
  output <- paste(unique_genes, collapse = "; ")

  return(output)
}

# configs

# input
genes_file <- commandArgs(trailingOnly = TRUE)[1]
background_file <- commandArgs(trailingOnly = TRUE)[2]
database_path <- commandArgs(trailingOnly = TRUE)[3]
motif2tf_path <- commandArgs(trailingOnly = TRUE)[4]

# output
result_path <- commandArgs(trailingOnly = TRUE)[5]

# parameters
gene_set_name <- commandArgs(trailingOnly = TRUE)[6]
motifAnnot_highConfCat <- strsplit(commandArgs(trailingOnly = TRUE)[7], ",")[[1]]
motifAnnot_lowConfCat <- strsplit(commandArgs(trailingOnly = TRUE)[8], ",")[[1]]
nesThreshold <- as.numeric(commandArgs(trailingOnly = TRUE)[9])
aucMaxRank_factor <- as.numeric(commandArgs(trailingOnly = TRUE)[10])
geneErnMethod <- commandArgs(trailingOnly = TRUE)[11]
geneErnMaxRank <- as.numeric(commandArgs(trailingOnly = TRUE)[12])
cores_n <- as.numeric(commandArgs(trailingOnly = TRUE)[13])

# Remove any stale output/marker from an earlier run.
clear_output_and_marker(result_path)

# Validate GREAT-derived gene inputs: zero-byte is allowed only with a
# legitimate-empty marker (otherwise a truncated upstream write must fail).
validate_input_result(genes_file, "genes file")
validate_input_result(background_file, "background genes file")

# load query and background gene sets
geneSets <- list()
geneSets[[gene_set_name]] <- readLines(genes_file)

background <- readLines(background_file)

# quit early on empty input: with no usable background columns
# importRankings returns a degenerate object and reRank crashes downstream
# (tibble::add_column "New column has N rows, .data has 1 row"). Files that
# exist but hold no gene names (blank or whitespace-only lines) count as
# empty. Upstream behavior for tolerated empty results is to create the
# output and exit 0.
drop_blank <- function(x) x[nzchar(trimws(x))]
gene_set_genes <- drop_blank(geneSets[[gene_set_name]])
background_genes <- drop_blank(background)
if (length(gene_set_genes) == 0 || length(background_genes) == 0) {
  print("Empty gene set or background file; skipping RcisTarget analysis.")
  write_empty_result(result_path, "empty gene set or background file")
  quit(save = "no", status = 0)
}
geneSets[[gene_set_name]] <- gene_set_genes
background <- background_genes

# load database, filter for background and re-rank
rankingsDb <- importRankings(database_path, columns = background)
motifRankings <- reRank(rankingsDb)
ranking_df <- getRanking(motifRankings)

# subset gene list for supported genes
geneSets[[gene_set_name]] <- intersect(colnames(ranking_df), geneSets[[gene_set_name]])

# quit early if there is no overlap
if (length(geneSets[[gene_set_name]]) == 0) {
  print("No overlap between ranking database and query genes.")
  write_empty_result(result_path, "no overlap between ranking database and query genes")
  quit(save = "no", status = 0)
}

# load the motif to TF annotation
motifAnnot <- importAnnotations(motif2tf_path, motifsInRanking = ranking_df$features)

###### RcisTarget

# run RcisTarget with try/catch exception handling
tryCatch({
  motifEnrichmentTable_wGenes <- cisTarget(
    geneSets = geneSets,
    motifRankings = motifRankings,
    motifAnnot = motifAnnot,
    motifAnnot_highConfCat = c(motifAnnot_highConfCat),
    motifAnnot_lowConfCat = c(motifAnnot_lowConfCat),
    highlightTFs = NULL,
    nesThreshold = nesThreshold,
    aucMaxRank = aucMaxRank_factor * ncol(motifRankings),
    geneErnMethod = geneErnMethod,
    geneErnMaxRank = geneErnMaxRank,
    nCores = cores_n,
    verbose = TRUE
  )

  # format result table (tolerate a legitimate zero-row cisTarget result)
  if (nrow(motifEnrichmentTable_wGenes) > 0L) {
    motifEnrichmentTable_wGenes$description <- sapply(motifEnrichmentTable_wGenes$TF_highConf, process_genes)
    motifEnrichmentTable_wGenes$description <- paste0(motifEnrichmentTable_wGenes$motif, " (", motifEnrichmentTable_wGenes$description, ")")
  } else if (!"description" %in% colnames(motifEnrichmentTable_wGenes)) {
    motifEnrichmentTable_wGenes$description <- character(0)
  }
  motifEnrichmentTable_wGenes$name <- rep(gene_set_name, nrow(motifEnrichmentTable_wGenes))

  # save result table atomically; mark header-only zero-row results
  write_table_result(motifEnrichmentTable_wGenes, result_path,
                     reason="RcisTarget returned zero-row motif enrichment")
}, error = function(e) {
  message("ERROR: An error occurred during the cisTarget analysis.")
  overlap_percentage <- round(length(intersect(geneSets[[gene_set_name]], background)) / length(background) * 100, 2)
  message(paste("Overlap between query and background gene set might be too high with ", overlap_percentage, "%."))
  message(conditionMessage(e))
  quit(save = "no", status = 1)
})
