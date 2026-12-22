#!/usr/bin/env bash
# 実行例: conda activate atacseq_takubo && bash tests/test_run_log.sh
set -euo pipefail
cd "$(dirname "$0")/.."
export RENV_CONFIG_AUTOLOADER_ENABLED=FALSE
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
project="$work/test <ATAC> & counts"
bash init_project.sh "$project" >/dev/null
python3 tests/make_inputs.py "$project"
cfg="$project/settings.sh"
mv "$project/config.sh" "$cfg"
cat >> "$cfg" <<'CONFIG'
BLACKLIST="$DIR/empty-regions.bed"
MACS3_ENV=""
THREADS=1
CONFIG

run_case() {
  local expected="$1" rc=0
  shift
  ./run_pipeline.sh --config "$cfg" "$@" </dev/null > "$work/console" 2>&1 || rc=$?
  if (( rc != expected )); then cat "$work/console"; exit 1; fi
  report=$(sed -n 's/^ Report : //p' "$work/console" | tail -1)
  run_dir=${report%/*}
  test -s "$report"
  test ! -e "$project/.pipeline.lock"
  grep -Fq 'test &lt;ATAC&gt; &amp; counts' "$report"
  grep -Fq "$(sha256sum < "$cfg" | cut -d' ' -f1)" "$run_dir/provenance.yml"
  cmp "$project/provenance.yml" "$run_dir/provenance.yml"
}

run_case 0 --steps 3,5
paused="$run_dir"
grep -Fq $'3\tend\tpaused\t99' "$paused/events.tsv"
test -s "$paused/Histogram_peaks.png"
test ! -e "$project/Peak_nomodel/PeakCounts_th0.txt"

echo 'PEAK_LOGCPM_THRESHOLD="none"' >> "$cfg"
run_case 0 --steps 3b,5
grep -Fq $'3a\treuse\tcsaw' "$run_dir/events.tsv"
grep -Fq $'5\tend\tcomplete\t0' "$run_dir/events.tsv"
grep -Fq '低カウント除外の感度分析' "$report"
grep -Fq '一時停止' "$paused/report.html"
test -s "$paused/Histogram_peaks.png"
test "$paused" != "$run_dir"
cmp "$project/Peak_nomodel/edgeR/filter_sensitivity.tsv" "$run_dir/filter_sensitivity.tsv"
# 主解析と感度表を edgeR 本体の判定に照合。
Rscript --vanilla - "$project/Peak_nomodel" <<'RSCRIPT'
suppressPackageStartupMessages(library(edgeR))
p <- commandArgs(TRUE)[1]
d <- read.delim(file.path(p, "PeakCounts_th0.txt"))
g <- rep(c("A", "B"), each = 3)
y <- DGEList(d[, 6:11], group = g)
tab <- read.delim(file.path(p, "edgeR/filter_sensitivity.tsv"))
dar <- read.delim(file.path(p, "edgeR/A_vs_B_DA_edgeR_Results.tsv"))
stopifnot(nrow(d) == 200, all(tab$min_count == c(5, 10, 15)),
          identical(tab$primary, c(FALSE, TRUE, FALSE)),
          all(tab$retained == sapply(tab$min_count, function(n) sum(filterByExpr(y, group=g, min.count=n)))),
          identical(sort(dar$start), sort(d$start[filterByExpr(y, group=g)])))
RSCRIPT

echo 'PEAK_LOGCPM_THRESHOLD="auto"' >> "$cfg"
run_case 0 --steps 3b
grep -Eq '≥ .+ \(auto\)' "$report"
echo 'PEAK_LOGCPM_THRESHOLD="12"' >> "$cfg"
run_case 0 --from 3b --to 3
grep -Fq '≥ 12 (fixed)' "$report"
test "$(wc -l < "$project/Peak_nomodel/Peaks_250bp_th0.bed")" -lt 200

echo 'PEAK_LOGCPM_THRESHOLD="bad"' >> "$cfg"
run_case 1 --steps 3b
grep -Fq $'3\tend\tfailed\t1' "$run_dir/events.tsv"
test ! -e "$run_dir/Histogram_peaks.png"
test ! -e "$run_dir/filter_sensitivity.tsv"
echo "Run log tests passed."
