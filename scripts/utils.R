### Utility Functions

# parse overlap values without eval(parse())
# GSEApy reports ORA `Overlap` and preranked `Tag` as "k/n" strings
# (k = overlapping / leading-edge genes, n = gene-set size); other tools
# report a numeric overlap count. Parse numerator and denominator explicitly
# and return the numerator count k for plotting/ranking (same count scale as
# LOLA support / GREAT observed hits / motif hits), plus denominator and ratio.
parse_overlap_values <- function(x){
    if (is.numeric(x)){
        x_num <- as.numeric(x)
        return(list(
            count = x_num,
            denominator = rep(NA_real_, length(x_num)),
            ratio = rep(NA_real_, length(x_num))
        ))
    }
    x_chr <- trimws(as.character(x))
    count <- rep(NA_real_, length(x_chr))
    denominator <- rep(NA_real_, length(x_chr))
    ratio <- rep(NA_real_, length(x_chr))
    for (i in seq_along(x_chr)){
        value <- x_chr[i]
        if (is.na(value) || !nzchar(value)){
            next
        }
        if (grepl("/", value, fixed=TRUE)){
            parts <- strsplit(value, "/", fixed=TRUE)[[1]]
            if (length(parts) != 2L){
                stop(sprintf("Cannot parse overlap value '%s' at row %d", value, i))
            }
            k <- suppressWarnings(as.numeric(trimws(parts[1])))
            n <- suppressWarnings(as.numeric(trimws(parts[2])))
            if (is.na(k) || is.na(n) || !is.finite(k) || !is.finite(n) || n <= 0){
                stop(sprintf("Cannot parse overlap value '%s' at row %d", value, i))
            }
            count[i] <- k
            denominator[i] <- n
            ratio[i] <- k / n
        } else {
            k <- suppressWarnings(as.numeric(value))
            if (is.na(k) || !is.finite(k)){
                stop(sprintf("Cannot parse overlap value '%s' at row %d", value, i))
            }
            count[i] <- k
        }
    }
    list(count = count, denominator = denominator, ratio = ratio)
}

parse_overlap_count <- function(x){
    parse_overlap_values(x)$count
}

# Prepare the enriched result table for plotting/ranking (shared by
# enrichment_plot.R and the offline plotting-data tests).
prepare_enrichment_plot_data <- function(enrichment_result, tool, pval_col, adjp_col, effect_col, overlap_col, term_col, top_n){
    top_n <- min(top_n, nrow(enrichment_result))

    # parse GSEApy "k/n" overlap explicitly; dot size and coverage rank use
    # the overlap count numerator k (ratio kept as a separate column)
    if (is.character(enrichment_result[[overlap_col]])){
        overlap_values <- parse_overlap_values(enrichment_result[[overlap_col]])
        enrichment_result[[overlap_col]] <- overlap_values$count
        enrichment_result[[paste0(overlap_col, "_ratio")]] <- overlap_values$ratio
    }

    # calculate comparable effect size either NES or odds-ratio/fold based
    effect_col_plot <- effect_col
    if (tool != "preranked_GSEApy" & tool != "pycisTarget" & tool != "RcisTarget"){
        effect_col_new <- paste0("log2_", effect_col)
        enrichment_result[[effect_col_new]] <- log2(enrichment_result[[effect_col]])
        effect_col_plot <- effect_col_new
    }

    # determine ranks
    enrichment_result$PValue_Rnk <- if (tool != "pycisTarget" & tool != "RcisTarget") rank(enrichment_result[[pval_col]]) else rank(-enrichment_result[[pval_col]])
    enrichment_result$Fold_Rnk <- rank(-abs(enrichment_result[[effect_col_plot]]))
    enrichment_result$Coverage_Rnk <- rank(-enrichment_result[[overlap_col]])
    enrichment_result$meanRnk <- rowMeans(enrichment_result[, c("PValue_Rnk", "Fold_Rnk", "Coverage_Rnk")])
    enrichment_result <- enrichment_result[order(enrichment_result$meanRnk, decreasing = FALSE), ]

    # format term column that order is kept and values are unique
    enrichment_result[[term_col]] <- make.unique(as.character(enrichment_result[[term_col]]), sep = "_")
    enrichment_result[[term_col]] <- factor(enrichment_result[[term_col]], levels = enrichment_result[[term_col]])

    list(
        data = enrichment_result[seq_len(top_n), , drop = FALSE],
        effect_col = effect_col_plot,
        top_n = top_n
    )
}

# extended ggsave
ggsave_new <- function(filename, results_path, plot, width=5, height=5, units="in"){
    # make result directory if not exist
    if (!dir.exists(results_path)){
        dir.create(results_path, recursive = TRUE)
    }
    
    for (format in c('png')){
        ggsave(
          paste0(filename,'.',format),
          plot = plot,
          device = format,
          path = file.path(results_path),
          scale = 1,
          dpi = 300,
            width = width,
            height = height,
          limitsize = FALSE,
            units=units
        )
    }
}

make_message_plot <- function(path, msg, context, filename = tools::file_path_sans_ext(basename(path))){
    center_msg <- paste0(msg, "\n", context)
    p <- ggplot() +
        annotate("label", x = 0.5, y = 0.5, label = center_msg, size = 3.4, hjust = 0.5, vjust = 0.5, label.size = 0.15, fill = "grey98", color = "grey20") +
        theme_void() +
        theme(plot.background = element_rect(fill = "white", color = NA))

    ggsave_new(
        filename = filename,
        results_path = dirname(path),
        plot = p,
        width = 6,
        height = 3
    )
}

# plot functions

# add new lines in text of plots
addline_format <- function(x,...){
    return(gsub('(.{1,40})(\\s|\\.|$|_)', '\\1\n', x))
}

# default plotting theme
clean_theme <- function(){
    
    # settings
    font <- "Arial"
    size <- 4
    
    theme_bw(
        base_size=size,
        base_family = font
    ) %+replace% 
    
    theme(
      #grid elements
#       panel.grid.major = element_blank(),    #strip major gridlines
#       panel.grid.minor = element_blank(),    #strip minor gridlines
#       axis.ticks = element_blank(),          #strip axis ticks
      
      #text elements
      plot.title = element_text(             #title
                   family = font,            #set font family
                   size = size,                #set font size
                   face = 'bold',            #bold typeface
                   hjust = 0.5,                #center align
                   vjust = 2),               #raise slightly
      
      plot.subtitle = element_text(          #subtitle
                   family = font,            #font family
                   size = size),               #font size
      
      plot.caption = element_text(           #caption
                   family = font,            #font family
                   size = size,                 #font size
                   hjust = 0.5),               #center align
      
      axis.title = element_text(             #axis titles
                   family = font,            #font family
                   size = size),               #font size
      
      axis.text = element_text(              #axis text
                   family = font,            #axis famuly
                   size = size),                #font size
      
#       axis.text.x = element_text(            #margin for axis text
#                     margin=margin(5, b = 10))
    )
}
