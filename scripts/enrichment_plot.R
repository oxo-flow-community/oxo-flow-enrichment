# load libraries
library("ggplot2")
library("svglite")
library("data.table")

# Port of upstream workflow/scripts/enrichment_plot.R.
# snakemake@input[["enrichment_result"]], snakemake@output[["enrichment_plot"]],
# snakemake@wildcards[["tool"|"db"|"feature_set"]], snakemake@params[["utils_path"]]
# and the config["column_names"] entries of the tool become positional CLI
# arguments:
# <enrichment_result> <enrichment_plot> <tool> <db> <feature_set> <utils_path>
# <top_n> <p_value> <adj_pvalue> <effect_size> <overlap> <term>

# source utility functions
# source("workflow/scripts/utils.R")
# snakemake@source("./utils.R") # does not work when loaded as module (https://github.com/snakemake/snakemake/issues/2205)
utils_path <- commandArgs(trailingOnly = TRUE)[6]
source(utils_path)
source(file.path(dirname(utils_path), "empty_result.R"))

# draw enrichment plot
do_enrichment_plot <- function(plot_data, title, x, y, size, colorBy, font.size, path, filename, top_n){
    plot_height <- max(80, 10 * top_n)

    enr_p <- ggplot(plot_data, aes_string(x=x, y=y, size=size, color=colorBy))  +
        geom_point() +
        scale_color_continuous(low="red", high="blue", name = colorBy, guide=guide_colorbar(reverse=TRUE)) +
        ggtitle(title) +
#         theme_dose(font.size) +
        scale_size(range=c(3, 8)) +
        scale_y_discrete(label=addline_format, limits=rev) +
        theme(axis.text.y=element_text(vjust=0.6))

    ggsave_new(filename = filename,
           results_path=path,
           plot=enr_p,
           width=200,
           height=plot_height,
              units = "mm")
}

# configs

# input
enrichment_result_path <- commandArgs(trailingOnly = TRUE)[1]

# output
enrichment_plot_path <- commandArgs(trailingOnly = TRUE)[2]

# parameters
tool <- commandArgs(trailingOnly = TRUE)[3]
database <- commandArgs(trailingOnly = TRUE)[4]
feature_set <- commandArgs(trailingOnly = TRUE)[5]
plot_context <- paste(tool, database, feature_set, sep = " | ")

top_n <- as.numeric(commandArgs(trailingOnly = TRUE)[7])
pval_col <- commandArgs(trailingOnly = TRUE)[8]
adjp_col <- commandArgs(trailingOnly = TRUE)[9]
effect_col <- commandArgs(trailingOnly = TRUE)[10]
overlap_col <- commandArgs(trailingOnly = TRUE)[11]
term_col <- commandArgs(trailingOnly = TRUE)[12]

# load enrichment result: a legitimate empty/zero-row result is accepted only
# with the producer's explicit .empty marker; unmarked zero-byte or
# header-only files fail closed as truncated/invalid writes.
if (has_legitimate_empty_marker(enrichment_result_path)){
    make_message_plot(enrichment_plot_path, "No results found\nenrichment result is legitimately empty", plot_context)
    quit(save = "no", status = 0)
}
if (file.size(enrichment_result_path) == 0L){
    stop(sprintf("enrichment result '%s' is zero bytes without a legitimate-empty marker (%s); possible truncated/failed write",
                 enrichment_result_path, empty_marker_path(enrichment_result_path)))
}
enrichment_result <- data.frame(fread(file.path(enrichment_result_path), header=TRUE))
required_cols <- c(pval_col, adjp_col, effect_col, overlap_col, term_col)
missing_cols <- setdiff(required_cols, names(enrichment_result))
if (length(missing_cols) > 0L){
    stop(sprintf("enrichment result '%s' lacks required column(s): %s (possible truncated/invalid write)",
                 enrichment_result_path, paste(missing_cols, collapse=", ")))
}
if (nrow(enrichment_result) == 0L){
    stop(sprintf("enrichment result '%s' is header-only without a legitimate-empty marker (%s); possible truncated/invalid write",
                 enrichment_result_path, empty_marker_path(enrichment_result_path)))
}

top_n <- min(top_n, nrow(enrichment_result))

# parse overlap/effect/ranks/order (GSEApy k/n overlap uses the numerator
# count k; see scripts/utils.R and README)
prepared_plot <- prepare_enrichment_plot_data(
    enrichment_result = enrichment_result,
    tool = tool,
    pval_col = pval_col,
    adjp_col = adjp_col,
    effect_col = effect_col,
    overlap_col = overlap_col,
    term_col = term_col,
    top_n = top_n
)

# plot top_n terms by mean_rnk
do_enrichment_plot(plot_data=prepared_plot$data,
               title=paste0(tool, ' results of ',feature_set,'\nin ',database),
               x=prepared_plot$effect_col,
               y=term_col,
               size=overlap_col,
               colorBy=adjp_col,
               font.size=10,
               path=file.path(dirname(enrichment_plot_path)),
               filename=paste0(feature_set,"_",database),
                   top_n = prepared_plot$top_n
              )
