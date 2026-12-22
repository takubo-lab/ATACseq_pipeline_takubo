# 群別 IDR と全サンプルの背景濃縮。IDR の結果で DAR 候補を絞り込まない。
idr_parameters <- function() {
  number <- function(key, lower, upper) {
    x <- suppressWarnings(as.numeric(Sys.getenv(paste0("PIPELINE_", key))))
    if (!is.finite(x) || x <= lower || x > upper) stop("Invalid ", key)
    x
  }
  bin <- number("BG_BIN_SIZE", 0, .Machine$integer.max)
  if (bin != as.integer(bin)) stop("BG_BIN_SIZE must be an integer")
  list(bin = as.integer(bin), fold = number("BG_FOLD", 0, Inf),
       alpha = number("IDR_THRESHOLD", 0, 1), fraction = number("IDR_PAIR_FRACTION", 0, 1))
}

# Each (peak_id, pair_id) has at most one row, even for multiple nearby summits.
classify_peaks <- function(pooled, enrichment, groups, evidence, settings) {
  n <- length(pooled)
  labels <- unique(groups)
  totals <- choose(tabulate(match(groups, labels)), 2)
  required <- ceiling(totals * settings$fraction)
  stopifnot(n == length(enrichment), all(is.finite(enrichment)),
            all(evidence$peak_id %in% seq_len(n)), all(evidence$group_id %in% labels),
            !anyDuplicated(evidence, by = c("peak_id", "pair_id")))
  background <- pooled & enrichment > log2(settings$fold)
  thresholds <- sort(unique(c(0.01, 0.05, 0.10, settings$alpha)))
  sensitivity <- vector("list", length(thresholds))
  for (j in seq_along(thresholds)) {
    alpha <- thresholds[j]
    counts <- matrix(0L, nrow = n, ncol = length(labels), dimnames = list(NULL, labels))
    hits <- evidence[neg_log10_global_idr > -log10(alpha)]
    for (i in which(totals > 0)) {
      counts[, i] <- tabulate(hits$peak_id[hits$group_id == labels[i]], nbins = n)
    }
    passed <- sweep(counts, 2, pmax(1, required), ">=")
    any_idr <- rowSums(passed) > 0
    sensitivity[[j]] <- data.frame(idr = alpha, idr_pass = sum(any_idr),
                                   rescued = sum(any_idr & !background),
                                   master = sum(any_idr | background), primary = alpha == settings$alpha)
    if (alpha == settings$alpha) {
      support <- counts
      supported <- passed
      accepted <- any_idr
    }
  }
  by_group <- data.frame(group = labels, pairs = totals, required = required,
                         passed = colSums(supported), rescued = colSums(supported & !background),
                         row.names = NULL)
  by_group[totals == 0, c("required", "passed", "rescued")] <- NA
  support[, totals == 0] <- NA_integer_
  reason <- ifelse(background, ifelse(accepted, "Both", "Background"),
                   ifelse(accepted, "IDR", "Rejected"))
  list(master = accepted | background, dar = pooled, background = background, reason = reason,
       counts = support, passed = supported, groups = by_group, sensitivity = rbindlist(sensitivity))
}

write_idr_results <- function(peaks, counts, sample_names, groups, logcpm, enrichment,
                              settings, peak_dir, run_dir) {
  save_qc <- function(x, name) {
    path <- file.path(peak_dir, name)
    fwrite(x, path, sep = "\t", na = "NA", quote = FALSE)
    if (nzchar(run_dir) && !file.copy(path, run_dir)) stop("Cannot archive ", name)
  }
  evidence <- fread(file.path(peak_dir, "idr_support.tsv"), sep = "\t", na.strings = NULL,
                    colClasses = c(group_id = "character", neg_log10_global_idr = "numeric"))
  pairs <- fread(file.path(peak_dir, "idr_pairs.tsv"), sep = "\t", colClasses = "character",
                 na.strings = NULL)
  expected <- choose(as.numeric(table(groups)), 2)
  if (!identical(as.numeric(table(factor(pairs$group_id, levels = names(table(groups))))), expected) ||
      !all(evidence$group_id == pairs$group_id[evidence$pair_id])) {
    stop("IDR ペア情報が一致しません。Step 2 からやり直してください。")
  }
  selected <- classify_peaks(as.logical(peaks$pooled), enrichment, groups, evidence, settings)
  coords <- as.data.frame(peaks[, .(chr = chrom, start, end)])
  qc <- data.frame(peak_id = seq_len(nrow(peaks)), coords, pooled = selected$dar,
                   aveLogCPM = logcpm, background_fold = 2^enrichment,
                   background_pass = selected$background, master = selected$master,
                   reason = selected$reason)
  membership <- rep("", nrow(qc))
  for (i in seq_len(ncol(selected$passed))) {
    group <- colnames(selected$passed)[i]
    qc[[paste0("pairs_pass_", group)]] <- selected$counts[, i]
    ok <- selected$passed[, i]
    membership[ok] <- paste0(membership[ok], ifelse(nzchar(membership[ok]), ",", ""), group)
  }
  qc$idr_groups <- membership
  save_qc(qc, "peak_qc.tsv")
  save_qc(selected$groups, "idr_groups.tsv")
  save_qc(selected$sensitivity, "idr_sensitivity.tsv")
  if (nzchar(run_dir)) file.copy(file.path(peak_dir, "idr_pairs.tsv"), run_dir)
  combos <- as.data.table(qc)[nzchar(idr_groups), .(peaks = .N), by = idr_groups]
  save_qc(combos[order(-peaks, idr_groups)], "idr_intersections.tsv")
  bg_plot <- ggplot(qc, aes(x = log2(background_fold))) +
    geom_histogram(bins = 60, fill = "#147d76", colour = "white") +
    geom_vline(xintercept = log2(settings$fold), linetype = 2, colour = "#b8341d") +
    labs(title = "Global background enrichment", x = "log2 fold over background", y = "Candidates") +
    theme_bw()
  img <- file.path(peak_dir, "background.png")
  ggsave(img, bg_plot, width = 7, height = 4, dpi = 160)
  if (nzchar(run_dir) && !file.copy(img, run_dir)) stop("Cannot archive background.png")
  record_event("3b", "result", c("背景基準を通過", "IDR で追加", "Master", "DAR 候補", "Master から除外"),
               c(sum(selected$background), sum(selected$reason == "IDR"), sum(selected$master),
                 sum(selected$dar), sum(!selected$master)))
  record_event("3b", "result", selected$groups$group,
               with(selected$groups, ifelse(pairs == 0, "IDR 評価不可（反復 1）",
                    paste0("IDR 通過 ", passed, " · 背景基準外 ", rescued, " · 必要ペア ", required, "/", pairs))))
  # BED is 0-based, half-open. Both matrices use exactly the same coordinates as their BED.
  colnames(counts) <- sample_names
  output <- data.frame(coords, width = coords$end - coords$start, strand = "*", counts,
                       check.names = FALSE)
  for (name in c("Master", "DAR")) {
    keep <- if (name == "Master") selected$master else selected$dar
    path <- file.path(peak_dir, paste0(name, "_counts.tsv"))
    fwrite(output[keep, ], path, sep = "\t")
    fwrite(coords[keep, ], file.path(peak_dir, paste0(name, ".bed")), sep = "\t", col.names = FALSE)
    record_event("3b", "result", paste0(name, " 行列 MD5"), unname(tools::md5sum(path)))
    if (!any(keep)) record_event("3b", "warning", name, "対象ピーク 0 件。対応する下流解析は実行できません。")
  }
}
