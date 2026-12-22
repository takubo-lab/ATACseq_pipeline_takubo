#!/usr/bin/env Rscript
# =============================================================================
#  Step 3: Peak Counts & Threshold Filtering
#
#  処理内容:
#    1. Peak_250bp_noBL.bed の各ピークについて、全サンプル BAM の
#       リード数を csaw::regionCounts でカウント
#    2. aveLogCPM ヒストグラムを出力 → 低シグナルピーク除去の閾値を確認
#    3. aveLogCPM で除去 (none の場合は全ピークを出力)
#    4. フィルタ後ピーク BED と生カウント行列を出力
#
#  環境変数 (run_pipeline.sh から自動 export):
#    PIPELINE_DIR, PIPELINE_SAMPLES, PIPELINE_BLACKLIST,
#    PIPELINE_THREADS, PIPELINE_THRESHOLD,
#    PIPELINE_PEAK_DIR, PIPELINE_BAM_DIR,
#    PIPELINE_FROM_SUBSTEP  ("" = full run, "b" = skip csaw; load RDS)
#
#  出力:
#    Peak_nomodel/Histogram_peaks.png
#    Peak_nomodel/Peaks_250bp_th0.bed   (フィルタ後 peak BED)
#    Peak_nomodel/PeakCounts_th0.txt    (フィルタ後 raw counts)
# =============================================================================
suppressPackageStartupMessages({
  library(GenomicRanges)
  library(csaw)
  library(edgeR)
  library(ggplot2)
  library(tidyverse)
  library(data.table)
  library(BiocParallel)
})

# --- 環境変数から設定読み込み ---
dir_proj      <- Sys.getenv("PIPELINE_DIR",      unset = getwd())
samples_tsv   <- Sys.getenv("PIPELINE_SAMPLES",  unset = file.path(dir_proj, "samples.tsv"))
blacklist_path <- Sys.getenv("PIPELINE_BLACKLIST", unset = "")
n_threads     <- as.integer(Sys.getenv("PIPELINE_THREADS", unset = "4"))
peak_dir      <- Sys.getenv("PIPELINE_PEAK_DIR", unset = file.path(dir_proj, "Peak_nomodel"))
bam_dir       <- Sys.getenv("PIPELINE_BAM_DIR",  unset = file.path(dir_proj, "BAM"))
threshold_raw <- Sys.getenv("PIPELINE_THRESHOLD", unset = "")
from_sub      <- Sys.getenv("PIPELINE_FROM_SUBSTEP", unset = "")

run_dir <- Sys.getenv("PIPELINE_RUN_DIR")
record_event <- function(...) invisible(NULL)  # Rscript 単独での実行
if (nzchar(run_dir)) source(file.path(Sys.getenv("PIPELINE_ROOT"), "scripts", "run_log.R"))

idr_mode <- Sys.getenv("PIPELINE_PEAK_MODE", "legacy") == "idr"
if (idr_mode) {
  source(file.path(Sys.getenv("PIPELINE_ROOT"), "scripts", "idr_counts.R"))
  settings <- idr_parameters()
  record_event(3, "param", c("BG_BIN_SIZE", "BG_FOLD", "IDR_THRESHOLD", "IDR_PAIR_FRACTION"),
               unlist(settings, use.names = FALSE))
  threshold_raw <- "none"
}

# none は Step 3 で絞り込まず、DAR の低カウント除外を Step 5 に任せる。
threshold_option <- tolower(trimws(threshold_raw))
THRESHOLD_MODE <- if (!nzchar(threshold_option)) {
  "interactive"
} else if (threshold_option %in% c("auto", "none")) {
  threshold_option
} else {
  "fixed"
}
if (!idr_mode) record_event(3, "param", "PEAK_LOGCPM_THRESHOLD", threshold_raw)
record_event(3, "param", c("csaw", "edgeR"),
             c(as.character(packageVersion("csaw")), as.character(packageVersion("edgeR"))))
threshold <- NA_real_
if (THRESHOLD_MODE == "fixed") {
  threshold <- suppressWarnings(as.numeric(threshold_raw))
  if (!is.finite(threshold)) stop("無効な PEAK_LOGCPM_THRESHOLD: ", threshold_raw)
}

BPPARAM <- MulticoreParam(n_threads)

# --- ピークファイル読み込み ---
peak_bed <- file.path(peak_dir, if (idr_mode) "candidates.bed" else "Peak_250bp_noBL.bed")
stopifnot(file.exists(peak_bed))
if (idr_mode) {
  peaks_dt <- fread(peak_bed, sep = "\t", header = FALSE, col.names = c("chrom", "start", "end", "pooled"))
  all.peaks <- makeGRangesFromDataFrame(peaks_dt, starts.in.df.are.0based = TRUE)
} else {
  peaks_dt <- fread(peak_bed, sep = "\t", header = FALSE, select = 1:3,
                    col.names = c("chrom", "start", "end"))
  all.peaks <- GRanges(peaks_dt)
}
message("Peaks loaded: ", length(all.peaks))

# --- ブラックリスト読み込み ---
blacklist <- GRanges()
if (nzchar(blacklist_path) && file.exists(blacklist_path)) {
  bl_dt <- fread(blacklist_path, header = FALSE, select = 1:3, col.names = c("chrom", "start", "end"))
  if (idr_mode) {
    blacklist <- makeGRangesFromDataFrame(bl_dt, starts.in.df.are.0based = TRUE)
  } else {
    blacklist <- GRanges(bl_dt[start > 0])
  }
}

# --- サンプルシートからBAMファイル取得 ---
samples_df <- read.table(samples_tsv, header = TRUE, sep = "\t",
                         comment.char = "#", stringsAsFactors = FALSE,
                         colClasses = if (idr_mode) "character" else NA,
                         na.strings = if (idr_mode) character() else "NA",
                         quote = if (idr_mode) "" else "\"'")
colnames(samples_df) <- c("sample_name", "group")

bam_files <- file.path(bam_dir,
  paste0(samples_df$sample_name, ".noDup.noMT.filt.sorted.bam"))

# BAMファイル存在確認
missing <- bam_files[!file.exists(bam_files)]
if (from_sub != "b" && length(missing) > 0) {
  stop("BAM files not found:\n", paste(missing, collapse = "\n"))
}
message("BAM files: ", length(bam_files))

# --- csaw regionCounts ---
# ゲノムの標準染色体を制限対象に設定
is_human <- any(grepl("hg|human|GRCh", Sys.getenv("PIPELINE_GENOME", "hg38")))
chrom_numbers <- if (is_human) c(1:22, "X") else c(1:19, "X")
standard_chr <- paste0("chr", chrom_numbers)
if (idr_mode) {
  standard_chr <- strsplit(Sys.getenv("PIPELINE_CHROMS"), ",", fixed = TRUE)[[1]]
  inputs <- file.path(peak_dir, "step2.tsv")
  checks <- fread(inputs, header = FALSE, sep = "\t", colClasses = "character")
  if (!identical(checks$V2, c(unname(tools::md5sum(c(samples_tsv, blacklist_path, peak_bed,
                                file.path(peak_dir, c("idr_support.tsv", "idr_pairs.tsv"))))),
                             Sys.getenv("PIPELINE_HALFWIDTH"), Sys.getenv("PIPELINE_CHROMS")))) {
    stop("Step 2 の入力・出力または設定が変更されました。--steps 2 から再実行してください。")
  }
}

param <- readParam(
  max.frag = 1000,
  pe = "both",          # paired-end: use fragment (insert) for counting
  discard = blacklist,
  restrict = standard_chr
)

# --- csaw regionCounts (substep a) ---
rds_file <- file.path(peak_dir, "peak_counts.rds")

if (from_sub == "b") {
  if (!file.exists(rds_file)) {
    stop("RDS not found: ", rds_file,
         "\n  Run step 3 from the beginning first:  ./run_pipeline.sh --from 3")
  }
  message("[a] Skipped — loading cached peak counts from: ", rds_file)
  peak.counts <- readRDS(rds_file)
  # サンプルやピークの並び替え後に古いカウントを別の行・列に割り当てない。
  cached <- SummarizedExperiment::rowRanges(peak.counts)
  if (!identical(unname(basename(peak.counts$bam.files)), basename(bam_files)) ||
      !identical(as.character(seqnames(cached)), as.character(seqnames(all.peaks))) ||
      !identical(start(cached), start(all.peaks)) || !identical(end(cached), end(all.peaks))) {
    stop("キャッシュとサンプル名・ピーク座標の順序が一致しません。Step 3a から再実行してください。")
  }
  if (idr_mode && (!identical(metadata(peak.counts)$bin_size, settings$bin) ||
                   !identical(metadata(peak.counts)$inputs, checks$V2))) {
    stop("背景 bin 幅または Step 2 の入力が変わりました。Step 3a を再実行してください。")
  }
  record_event("3a", "reuse", "csaw", rds_file)
} else {
  message("[a] Counting reads in peaks (csaw)...")
  record_event("3a", "param", c("csaw::regionCounts", "restrict", "discard"),
               c(paste0("pe=", param$pe, ", max.frag=", param$max.frag),
                 paste(standard_chr, collapse = ", "), if (length(blacklist)) blacklist_path else "なし"))
  peak.counts <- regionCounts(bam_files, all.peaks, param = param, BPPARAM = BPPARAM)
  if (idr_mode) {
    binned <- windowCounts(bam_files, bin = TRUE, width = settings$bin, filter = 0,
                           param = param, BPPARAM = BPPARAM)
    metadata(peak.counts)$enrichment <- filterWindowsGlobal(peak.counts, background = binned)$filter
    metadata(peak.counts)$inputs <- checks$V2
    metadata(peak.counts)$bin_size <- settings$bin
    rm(binned)
  }
  saveRDS(peak.counts, rds_file)
  message("    Cached to: ", rds_file)
}
record_event("3a", "result", "入力ピーク数", nrow(peak.counts))
peak.abundances <- aveLogCPM(asDGEList(peak.counts))

# --- ヒストグラム出力 (常に実行) ---
message("Plotting aveLogCPM histogram...")
hist_png <- file.path(peak_dir, "Histogram_peaks.png")

# aveLogCPM 分布を TSV でも保存 (閾値検討用)
logcpm_tsv <- file.path(peak_dir, "peak_logcpm.tsv")
fwrite(data.frame(peak_id = seq_along(peak.abundances),
                  aveLogCPM = round(peak.abundances, 4)),
       logcpm_tsv, sep = "\t")

df_hist <- data.frame(aveLogCPM = peak.abundances)

# auto モード: histogram の最初の valley を検出
if (THRESHOLD_MODE == "auto") {
  h <- hist(peak.abundances, breaks = 60, plot = FALSE)
  dens <- h$counts
  valley_idx <- which(diff(sign(diff(dens))) == 2)[1]
  if (!is.na(valley_idx) && length(valley_idx) > 0) {
    threshold <- h$breaks[valley_idx + 1]
    message("Auto threshold (histogram valley): ", round(threshold, 3))
  } else {
    record_event("3b", "warning", "auto", "谷を検出できなかったため既定値 −1 を使用")
    threshold <- -1
    message("Auto threshold detection failed. Using default: ", threshold)
  }
}

# プロット描画 (interactive のときは threshold ラインなし)
vline_val <- threshold
p_hist <- ggplot(df_hist, aes(x = aveLogCPM)) +
  geom_histogram(binwidth = 0.2, fill = "#00DDAA", alpha = 0.6, color = "white") +
  { if (!is.na(vline_val))
      list(
        geom_vline(xintercept = vline_val, color = "red", linetype = "dashed", linewidth = 1),
        annotate("text", x = vline_val + 0.1, y = Inf, hjust = 0, vjust = 1.5,
                 label = paste0("threshold = ", round(vline_val, 2)),
                 color = "red", size = 4)
      )
  } +
  labs(title = "Peak Signal Distribution (aveLogCPM)",
       x = "Average log2 CPM", y = "Number of peaks") +
  theme_bw()
ggsave(hist_png, p_hist, width = 7, height = 5, dpi = 300)
message("Histogram saved: ", hist_png)
if (nzchar(run_dir)) invisible(file.copy(hist_png, run_dir))

# =============================================================================
#  INTERACTIVE モード: 閾値を確認してから再実行するよう促して終了
# =============================================================================
if (idr_mode) {
  write_idr_results(peaks_dt, SummarizedExperiment::assay(peak.counts, "counts"),
                    samples_df$sample_name, as.character(samples_df$group), peak.abundances,
                    metadata(peak.counts)$enrichment, settings, peak_dir, run_dir)
  message("Step 3 complete. Master and DAR peak sets: ", peak_dir)
  quit(save = "no", status = 0)
}

if (THRESHOLD_MODE == "interactive") {
  record_event("3b", "result", "aveLogCPM", "未設定 · フィルタは未実行")
  message("Step 3 paused. PEAK_LOGCPM_THRESHOLD に数値、auto、または none を設定し、--from 3b で再開してください。")
  quit(save = "no", status = 99)
}

if (THRESHOLD_MODE == "none") {
  keep <- rep(TRUE, length(peak.abundances))
  record_event("3b", "result", "aveLogCPM", "none · 全ピークを出力")
  message("No aveLogCPM prefilter. DAR filtering is performed in Step 5.")
} else {
  keep <- peak.abundances >= threshold
  record_event("3b", "result", "aveLogCPM", paste0("≥ ", threshold, " (", THRESHOLD_MODE, ")"))
}
record_event("3b", "result", "通過 / 除外", paste(sum(keep), "/", sum(!keep)))
if (!any(keep)) stop("Step 3 で通過したピークがありません。閾値と入力を確認してください。")
message("Peaks before filter: ", length(keep))
message("Peaks after  filter: ", sum(keep))
message("Peaks removed      : ", sum(!keep))

peak.counts.filt <- peak.counts[keep, ]
peaks.filt <- all.peaks[keep]

# --- カウント行列出力 ---
count_mat <- peak.counts.filt@assays@data$counts
sample_names <- samples_df$sample_name

out_counts <- data.frame(
  chr    = as.character(seqnames(peaks.filt)),
  start  = start(peaks.filt),
  end    = end(peaks.filt),
  width  = width(peaks.filt),
  strand = as.character(strand(peaks.filt)),
  as.data.frame(count_mat)
)
colnames(out_counts)[6:ncol(out_counts)] <- sample_names

counts_out <- file.path(peak_dir, "PeakCounts_th0.txt")
fwrite(out_counts, counts_out, sep = "\t")
message("Count matrix saved: ", counts_out)
if (nzchar(run_dir)) record_event("3b", "result", "出力行列 MD5", unname(tools::md5sum(counts_out)))

# --- フィルタ後 peak BED 出力 ---
peaks_out <- file.path(peak_dir, "Peaks_250bp_th0.bed")
peaks_bed_df <- data.frame(
  chr   = as.character(seqnames(peaks.filt)),
  start = start(peaks.filt),
  end   = end(peaks.filt)
)
fwrite(peaks_bed_df, peaks_out, sep = "\t", col.names = FALSE)
message("Filtered peak BED saved: ", peaks_out)

message("")
message("Step 3 complete.")
message("  Histogram   : ", hist_png)
message("  Peak BED    : ", peaks_out)
message("  Count matrix: ", counts_out)
