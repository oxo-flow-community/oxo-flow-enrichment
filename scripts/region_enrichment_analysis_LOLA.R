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
# Do NOT use LOLA's simpleCache cache: with the default useCache=TRUE each
# collection writes cache files inside the reference database directory, which
# (a) races when multiple region-set instances load the same read-only/staged
# database concurrently and (b) fails on read-only reference trees. Loading
# with useCache=FALSE reads the database directly and stays concurrency-safe.
database <- loadRegionDB(file.path(database_path), useCache = FALSE)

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

# save results
fwrite(as.data.frame(res), file=file.path(result_path), row.names=FALSE)
unlink(empty_marker_path(result_path))
