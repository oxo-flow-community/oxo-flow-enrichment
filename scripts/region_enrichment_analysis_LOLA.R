# load libraries
library("LOLA")
library("GenomicRanges")
library("data.table")

# Load the empty-result marker helpers relative to this script.
args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else "scripts"
source(file.path(script_dir, "empty_result.R"))

# Port of upstream workflow/scripts/region_enrichment_analysis_LOLA.R.
# snakemake@input[["regions"|"background"|"database"]],
# snakemake@output[["result"]], snakemake@wildcards[["database"|"region_set"]]
# and snakemake@config[["genome"]] become positional CLI arguments
# <regions> <background> <database> <result> <database_name> <genome> <region_set>.

# input
query_regions <- commandArgs(trailingOnly = TRUE)[1]
background_regions <- commandArgs(trailingOnly = TRUE)[2]
database_path <- commandArgs(trailingOnly = TRUE)[3]

# output
result_path <- commandArgs(trailingOnly = TRUE)[4]

# parameters
database_name <- commandArgs(trailingOnly = TRUE)[5]
genome <- commandArgs(trailingOnly = TRUE)[6] #"hg38" "mm10"
region_set <- commandArgs(trailingOnly = TRUE)[7]

# Remove any stale output/marker from an earlier run.
clear_output_and_marker(result_path)

# stop early for empty query or background input
if (file.size(query_regions) == 0L || file.size(background_regions) == 0L) {
    write_empty_result(result_path, "empty query or background region input")
    quit(save = "no", status = 0)
}

### load data

# load query region sets
regionSet_query <- readBed(query_regions)

# load background/universe region sets (e.g., consensus region set)
regionSet_background <- readBed(background_regions)

# requires resources downloaded from: https://databio.org/regiondb
# LOLA 1.32.0's readRegionSetAnnotation() ignores loadRegionDB(useCache=...) and
# writes simpleCache *_files.RData plus sizes.txt into each collection
# directory (even with useCache=FALSE); it also writes sizes.txt when
# refreshSizes=TRUE. Loading the reference database directly therefore races
# across concurrent LOLA instances and fails on read-only reference trees.
# Stage a per-process scratch DB: copy small metadata files and symlink region
# files, then let LOLA write any cache/sizes files only inside that scratch
# directory. The reference DB is never modified and each process is isolated.
cleanup_lola_scratch <- function(scratch) {
  if (!dir.exists(scratch)) return(invisible(NULL))
  # R's recursive unlink follows/chmods symlink targets on some platforms;
  # remove files/symlinks non-recursively first, then the empty directories.
  entries <- list.files(scratch, recursive = TRUE, full.names = TRUE,
                        all.files = TRUE, no.. = TRUE, include.dirs = FALSE)
  unlink(entries, recursive = FALSE)
  dirs <- list.dirs(scratch, recursive = TRUE, full.names = TRUE)
  for (d in rev(dirs)) {
    unlink(d, recursive = FALSE)
  }
  unlink(scratch, recursive = FALSE)
  invisible(NULL)
}

stage_lola_db <- function(database_path) {
  database_path <- normalizePath(database_path, mustWork = TRUE)
  scratch <- tempfile("lola-db-scratch-")
  dir.create(scratch, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(scratch)) {
    stop(sprintf("cannot create LOLA scratch directory '%s'", scratch))
  }
  collections <- list.dirs(database_path, full.names = FALSE, recursive = FALSE)
  if (length(collections) == 0L) {
    cleanup_lola_scratch(scratch)
    stop(sprintf("no collections found in LOLA database '%s'", database_path))
  }
  for (collection in collections) {
    src <- file.path(database_path, collection)
    dst <- file.path(scratch, collection)
    dir.create(dst, recursive = TRUE, showWarnings = FALSE)
    entries <- list.files(src, full.names = FALSE, recursive = FALSE)
    for (entry in entries) {
      if (entry == "regions" || entry == "sizes.txt" || grepl("\\.RData$", entry)) {
        next
      }
      src_entry <- file.path(src, entry)
      if (!file.info(src_entry)$isdir) {
        file.copy(src_entry, file.path(dst, entry), overwrite = TRUE)
      }
    }
    src_regions <- file.path(src, "regions")
    dst_regions <- file.path(dst, "regions")
    dir.create(dst_regions, recursive = TRUE, showWarnings = FALSE)
    if (dir.exists(src_regions)) {
      for (f in list.files(src_regions, full.names = FALSE, recursive = FALSE)) {
        file.symlink(normalizePath(file.path(src_regions, f)),
                     file.path(dst_regions, f))
      }
    }
  }
  scratch
}

database <- local({
  scratch_db <- stage_lola_db(file.path(database_path))
  on.exit(cleanup_lola_scratch(scratch_db), add = TRUE)
  loadRegionDB(scratch_db, useCache = FALSE)
})

###### LOLA

# run LOLA
res <- runLOLA(regionSet_query, regionSet_background, database, cores=1)

# make description more descriptive
if (database_name=='LOLACore'){
    res$description <- paste(res$description, res$cellType, res$antibody, sep='.')
}else{
    res$description <- paste(res$description, res$filename, sep='.')
}

# format description that values are unique
res$description <- make.names(res$description, unique=TRUE)

# determine raw p-value
res$pValue <- ('^'(10,-1*res[['pValueLog']]))

# runLOLA() already supplies oddsRatio as the conditional MLE from
# fisher.test(matrix(c(support, b, c, d), 2, 2), alternative="greater").
# Preserve it: b/c is not an odds ratio. Refuse to proceed if a future LOLA
# version stops providing the column instead of fabricating an effect size.
if (!"oddsRatio" %in% names(res)) {
    stop("LOLA runLOLA() result lacks the oddsRatio column")
}

# BH-adjusted p-value consumed downstream (upstream gets LOLA's qValue only
# when the optional qvalue package is installed; BH is deterministic here)
res$qValue <- p.adjust(res$pValue, method = "BH")

# save results atomically; mark header-only zero-row results
write_table_result(res, result_path,
                   reason="LOLA returned zero-row enrichment table")
