#!/usr/bin/env Rscript
# Offline regression test: LOLA odds ratio fixture and script guard.
# Run from repository root: Rscript test/test_lola_or.R

root <- getwd()
src <- paste(readLines(file.path(root, "scripts", "region_enrichment_analysis_LOLA.R")), collapse = "\n")
stopifnot(grepl("runLOLA\\(", src))
stopifnot(!grepl("res\\$oddsRatio\\s*<-", src))
stopifnot(!grepl("res\\$b\\s*/\\s*res\\$c", src))
stopifnot(grepl("useCache\\s*=\\s*FALSE", src))

# LOLA builds matrix(c(support, b, c, d), 2, 2) and runs a one-sided
# fisher.test; the synthetic contingency below has Fisher conditional-MLE
# OR ~8.76 while b/c = 0.25 and support*d/(b*c) = 9.
support <- 15
b <- 5
c <- 20
d <- 60
tbl <- matrix(c(support, b, c, d), 2, 2)
est <- unname(fisher.test(tbl, alternative = "greater")$estimate)
stopifnot(abs(est - 8.76375) < 1e-3)
stopifnot(abs(support * d / (b * c) - 9) < 1e-12)
stopifnot(abs(b / c - 0.25) < 1e-12)
stopifnot(abs(est - b / c) > 1)
cat(sprintf("LOLA odds-ratio fixture PASS: Fisher estimate=%.5f, b/c=%.2f\n", est, b / c))
