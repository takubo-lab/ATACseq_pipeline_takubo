# Run from the repository root. Deliberately include loci absent from pooled MACS3.
suppressPackageStartupMessages(library(data.table))
source("scripts/idr_counts.R")
params <- list(alpha = 0.05, fraction = 0.5, fold = 3)
groups <- c("HSC", "HSC", "HSC", "MPP", "MPP", "GMP")
calls <- data.table(peak_id = c(1, 1, 2, 2, 3, 4, 5),
                    group_id = c(rep("HSC", 5), "MPP", "MPP"),
                    pair_id = c(1, 2, 1, 2, 2, 4, 4),
                    neg_log10_global_idr = -log10(c(.001, .002, .01, .02, .001, .02, .05)))
pooled <- c(TRUE, FALSE, TRUE, TRUE, FALSE, TRUE)
qc <- classify_peaks(pooled, log2(c(7, 1.1, 1.2, 2, 1, 4)), groups, calls, params)
stopifnot(identical(qc$reason, c("Both", "IDR", "Rejected", "IDR", "Rejected", "Background")),
          identical(qc$dar, pooled), qc$master[2], !qc$dar[2],
          identical(qc$groups$required, c(2, 1, NA_real_)),
          all(is.na(qc$counts[, "GMP"])), sum(qc$sensitivity$primary) == 1,
          all(diff(qc$sensitivity$master) >= 0))
solo <- classify_peaks(c(TRUE, TRUE), log2(c(3, 4)), c("A", "B"), calls[0], params)
stopifnot(identical(solo$master, c(FALSE, TRUE)), all(is.na(solo$counts)))
cat("Peak selection tests passed.\n")
