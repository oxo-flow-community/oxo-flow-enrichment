#!/usr/bin/env Rscript
# Offline regression test: GSEApy k/n overlap parsing for plotting data.
# Run from repository root: Rscript test/test_plot_overlap.R

root <- getwd()
source(file.path(root, "scripts", "utils.R"))

vals <- parse_overlap_values(c("10/100", "5/10", "0/7"))
stopifnot(identical(vals$count, c(10, 5, 0)))
stopifnot(identical(vals$denominator, c(100, 10, 7)))
stopifnot(isTRUE(all.equal(vals$ratio, c(0.1, 0.5, 0))))

num <- parse_overlap_values(c(3, 7))
stopifnot(identical(num$count, c(3, 7)))
stopifnot(identical(parse_overlap_count(c("12/80")), 12))

# Plotting contract: dot size and coverage rank use the numerator count k,
# not the fraction k/n.
df <- data.frame(Term = c("a", "b"), Overlap = c("10/100", "5/10"))
df$Overlap <- parse_overlap_count(df$Overlap)
stopifnot(identical(df$Overlap, c(10, 5)))
stopifnot(identical(rank(-df$Overlap), c(1, 2)))

ora <- data.frame(
    Term = c("Term A", "Term B", "Term C"),
    Overlap = c("10/100", "5/10", "0/20"),
    P_value = c(0.001, 0.01, 0.5),
    Adjusted_P_value = c(0.01, 0.02, 1),
    Odds_Ratio = c(4, 2, 1),
    stringsAsFactors = FALSE
)
prep <- prepare_enrichment_plot_data(ora, "ORA_GSEApy", "P_value",
                                     "Adjusted_P_value", "Odds_Ratio",
                                     "Overlap", "Term", 3)
stopifnot(nrow(prep$data) == 3)
stopifnot(identical(prep$effect_col, "log2_Odds_Ratio"))
stopifnot(all(c("log2_Odds_Ratio", "Overlap", "Overlap_ratio", "meanRnk") %in% names(prep$data)))
stopifnot(identical(sort(prep$data$Overlap), c(0, 5, 10)))
stopifnot(isTRUE(all.equal(sort(prep$data$Overlap_ratio), c(0, 0.1, 0.5))))
stopifnot(isTRUE(all.equal(sort(prep$data$log2_Odds_Ratio), log2(c(1, 2, 4)))))
stopifnot(is.factor(prep$data$Term))

pre <- data.frame(
    Term = c("Pathway A", "Pathway B"),
    Tag = c("3/20", "18/20"),
    NES = c(1.5, 2.5),
    NOM_p_val = c(0.01, 0.02),
    FDR_q_val = c(0.05, 0.1),
    stringsAsFactors = FALSE
)
prep2 <- prepare_enrichment_plot_data(pre, "preranked_GSEApy", "NOM_p_val",
                                      "FDR_q_val", "NES", "Tag", "Term", 2)
stopifnot(identical(prep2$effect_col, "NES"))
stopifnot(identical(prep2$data$Tag[order(prep2$data$Tag)], c(3, 18)))
stopifnot(isTRUE(all.equal(prep2$data$Tag_ratio[order(prep2$data$Tag)], c(0.15, 0.9))))

# pycisTarget numeric overlap branch (no log2 effect transform)
pci <- data.frame(Term = "Motif 1", Motif_hits = 5, AUC = 0.1, NES = 4,
                  stringsAsFactors = FALSE)
prep3 <- prepare_enrichment_plot_data(pci, "pycisTarget", "AUC", "NES", "NES",
                                      "Motif_hits", "Term", 1)
stopifnot(identical(prep3$effect_col, "NES"))
stopifnot(identical(prep3$data$Motif_hits, 5))
stopifnot(identical(prep3$data$Coverage_Rnk, 1))

# LOLA numeric overlap branch (log2 odds ratio)
lola <- data.frame(Term = c("L1", "L2"), support = c(10, 5),
                   pValue = c(0.001, 0.2), qValue = c(0.002, 0.2),
                   oddsRatio = c(4, 2), stringsAsFactors = FALSE)
prep4 <- prepare_enrichment_plot_data(lola, "LOLA", "pValue", "qValue",
                                      "oddsRatio", "support", "Term", 2)
stopifnot(identical(prep4$effect_col, "log2_oddsRatio"))
stopifnot(isTRUE(all.equal(sort(prep4$data$log2_oddsRatio), log2(c(2, 4)))))

bad <- tryCatch({ parse_overlap_values("not-a-fraction"); FALSE }, error = function(e) TRUE)
stopifnot(bad)

plot_src <- paste(readLines(file.path(root, "scripts", "enrichment_plot.R")), collapse = "\n")
stopifnot(!grepl("eval\\(parse\\(text", plot_src))
stopifnot(!grepl("evaltext", plot_src))
cat("overlap parsing plotting-data PASS\n")
