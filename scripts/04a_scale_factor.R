#!/usr/bin/env Rscript
# Step 4b. 群別・サンプル別とも同じピーク集合、先頭群のピーク CPM を使う。
# 群別の scale_factors.tsv は 2 列のまま維持する。
suppressPackageStartupMessages({
  library(GenomicRanges)
  library(csaw)
  library(data.table)
  library(BiocParallel)
})

# --- 環境変数読み込み ---
dir_proj       <- Sys.getenv("PIPELINE_DIR",          unset = getwd())
samples_tsv    <- Sys.getenv("PIPELINE_SAMPLES",      unset = file.path(dir_proj, "samples.tsv"))
blacklist_path <- Sys.getenv("PIPELINE_BLACKLIST",    unset = "")
n_threads      <- as.integer(Sys.getenv("PIPELINE_THREADS", unset = "4"))
peak_dir       <- Sys.getenv("PIPELINE_PEAK_DIR",    unset = file.path(dir_proj, "Peak_nomodel"))
merged_bam_dir <- Sys.getenv("PIPELINE_MERGED_BAM_DIR", unset = file.path(dir_proj, "MergedBAM"))

BPPARAM <- MulticoreParam(n_threads)
record_event <- function(...) invisible(NULL)
if (nzchar(Sys.getenv("PIPELINE_RUN_DIR"))) {
  source(file.path(Sys.getenv("PIPELINE_ROOT"), "scripts", "run_log.R"))
}

# --- ピークファイル読み込み ---
idr_mode <- Sys.getenv("PIPELINE_PEAK_MODE", "legacy") == "idr"
peak_bed <- file.path(peak_dir, if (idr_mode) "Master.bed" else "Peaks_250bp_th0.bed")
if (!idr_mode && !file.exists(peak_bed)) {
  # フィルタ前のファイルを試みる
  peak_bed <- file.path(peak_dir, "Peak_250bp_noBL.bed")
}
if (!file.exists(peak_bed) || !file.size(peak_bed)) stop("Missing or empty peak BED: ", peak_bed)

peaks_dt <- fread(peak_bed, sep = "\t", header = FALSE, select = 1:3,
                  col.names = c("chrom", "start", "end"))
all.peaks <- makeGRangesFromDataFrame(peaks_dt, starts.in.df.are.0based = idr_mode)
message("Peaks for scale factor computation: ", length(all.peaks))

# --- ブラックリスト読み込み ---
blacklist <- GRanges()
if (nzchar(blacklist_path) && file.exists(blacklist_path)) {
  bl_dt <- fread(blacklist_path, select = 1:3, col.names = c("chrom", "start", "end"))
  if (!idr_mode) bl_dt[start == 0L, start := 1L]
  blacklist <- makeGRangesFromDataFrame(bl_dt, starts.in.df.are.0based = idr_mode)
}

# --- MergedBAM グループ一覧 ---
samples_df <- read.table(samples_tsv, header = TRUE, sep = "\t",
                         comment.char = "#", colClasses = "character",
                         na.strings = character(), quote = "")
if (!identical(names(samples_df), c("sample_name", "group")) || !nrow(samples_df) ||
    anyDuplicated(samples_df$sample_name)) stop("Invalid samples.tsv")
groups <- unique(samples_df$group)
sample_bam_dir <- Sys.getenv("PIPELINE_SAMPLE_BAM_DIR")

# --- csaw カウント ---
is_human <- any(grepl("hg|human|GRCh", Sys.getenv("PIPELINE_GENOME", "hg38")))
chrom_numbers <- if (is_human) c(1:22, "X") else c(1:19, "X")
standard_chr <- paste0("chr", chrom_numbers)
if (idr_mode) standard_chr <- strsplit(Sys.getenv("PIPELINE_CHROMS"), ",", fixed = TRUE)[[1]]

param <- readParam(
  max.frag = 1000,
  pe = "both",
  discard = blacklist,
  restrict = standard_chr
)

# csaw は paired-end のフラグメントを領域ごとに数える。分母は従来どおり
# blacklist 除去後の BAM の alignment 数。重なるピークはそれぞれに加算する。
peak_stats <- function(bams, ids, reference_cpm = NULL) {
  if (!all(file.exists(bams))) stop("Missing BAM: ", paste(bams[!file.exists(bams)], collapse = ", "))
  counted <- regionCounts(bams, all.peaks, param = param, BPPARAM = BPPARAM)
  peak_count <- colSums(SummarizedExperiment::assay(counted, "counts"))
  total_reads <- vapply(bams, function(path) {
    n <- system2("samtools", c("view", "-c", shQuote(path)), stdout = TRUE)
    if (length(n) != 1L || !is.null(attr(n, "status"))) stop("samtools view failed: ", path)
    as.numeric(n)
  }, numeric(1), USE.NAMES = FALSE)
  invalid <- !is.finite(total_reads) | total_reads <= 0 | !is.finite(peak_count) | peak_count <= 0
  if (any(invalid)) {
    record_event("4b", "warning", ids[invalid], "総リード数またはピーク内カウントが 0 または無効")
    stop("Cannot scale bigWig. Empty BAM or no reads in peaks: ", paste(ids[invalid], collapse = ", "))
  }
  peak_cpm <- peak_count / total_reads * 1e6
  if (is.null(reference_cpm)) reference_cpm <- peak_cpm[1]
  scale_factor <- round(reference_cpm / peak_cpm, 6)
  if (any(!is.finite(scale_factor) | scale_factor <= 0)) stop("Invalid bigWig scale factor")
  data.frame(scale_factor, peak_count, total_reads, peak_cpm, row.names = NULL)
}

group_bams <- file.path(merged_bam_dir, paste0(groups, ".noBL.filtered.sorted.bam"))
group_stats <- peak_stats(group_bams, groups)
message("Reference group: ", groups[1])
for (i in seq_along(groups)) {
  message(sprintf("  %-20s  total_reads=%.0f  peak_count=%.0f  scale=%.6f",
                  groups[i], group_stats$total_reads[i], group_stats$peak_count[i],
                  group_stats$scale_factor[i]))
}

if (nzchar(sample_bam_dir)) {
  ids <- samples_df$sample_name
  bams <- file.path(sample_bam_dir, paste0(ids, ".bam"))
  stats <- peak_stats(bams, ids, group_stats$peak_cpm[1])
  for (i in seq_along(groups)) {
    rows <- samples_df$group == groups[i]
    if (sum(stats$total_reads[rows]) != group_stats$total_reads[i] ||
        sum(stats$peak_count[rows]) != group_stats$peak_count[i]) {
      note <- "群別 BAM の集計と個別の合計が一致しません。入力 BAM、マージ結果、リード名の重複を確認してください。"
      record_event("4b", "warning", groups[i], note)
      warning(groups[i], " · ", note)
    }
  }
  sample_table <- data.frame(sample_name = ids, scale_factor = stats$scale_factor,
                             group = samples_df$group, peak_count = stats$peak_count,
                             total_reads = stats$total_reads, peak_cpm = stats$peak_cpm,
                             reference_group = groups[1], reference_peak_cpm = group_stats$peak_cpm[1])
  fwrite(sample_table, file.path(peak_dir, "sample_scale_factors.tsv"), sep = "\t", quote = FALSE)
}

out_tsv <- file.path(peak_dir, "scale_factors.tsv")
write.table(data.frame(group = groups, scale_factor = group_stats$scale_factor),
            out_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
if (nzchar(Sys.getenv("PIPELINE_RUN_DIR"))) {
  record_event("4b", "param", c("ピーク BED", "基準グループ", "基準ピーク CPM", "csaw::regionCounts"),
               c(peak_bed, groups[1], group_stats$peak_cpm[1],
                 paste0("pe=", param$pe, ", max.frag=", param$max.frag)))
  record_event("4b", "result", paste("群", groups),
               with(group_stats, paste0("ピーク内 ", peak_count, " · 総リード ", total_reads,
                                        " · scale_factor=", scale_factor)))
}
