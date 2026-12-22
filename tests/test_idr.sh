#!/usr/bin/env bash
# IDR_BIN=/path/to/idr bash tests/test_idr.sh   (atacseq_takubo)
set -euo pipefail
cd "$(dirname "$0")/.."
export RENV_CONFIG_AUTOLOADER_ENABLED=FALSE OPENBLAS_NUM_THREADS=1
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
project="$work/project"
bash init_project.sh "$project" >/dev/null
python3 tests/make_inputs.py "$project"
cfg="$project/config.sh"
printf 'IDR_BIN=%q\n' "$(command -v "${IDR_BIN:-idr}")" >> "$cfg"
cat >> "$cfg" <<'CONFIG'
BLACKLIST="$DIR/empty-regions.bed"
THREADS=1
MACS3_ENV=""
# The synthetic genome is almost entirely signal. Leave some reads outside
# Master peaks so an unscaled CPM track would fail the bigWig comparison.
BG_FOLD=12
CONFIG
p="$project/Peak_nomodel/idr"
run() {
  ./run_pipeline.sh --config "$cfg" "$@" > "$work/log" 2>&1 || {
    tail -60 "$work/log"
    exit 1
  }
  report=$(sed -n 's/^ Report : //p' "$work/log" | tail -1)
  test -s "$report"
}

# Old configurations, and ask without a terminal, must stay on legacy.
run --steps 3 </dev/null
grep -q '一時停止' "$report"
sed -i '/^PEAK_MODE=/d' "$cfg"
echo 'PEAK_LOGCPM_THRESHOLD="none"' >> "$cfg"
run --steps 3b
cp "$project/Peak_nomodel/PeakCounts_th0.txt" "$work/old.tsv"

run --peak-mode idr --steps 2,3,4,5
python3 -B tests/check_bigwig.py "$project" idr
test ! -e "$project/bw_for_deeptools/samples"
grep -q 'サンプル別 bigWig の補正係数' "$report"
cmp "$p/sample_scale_factors.tsv" "$(dirname "$report")/sample_scale_factors.tsv"
grep -q 'UpSet' "$report"
test "$(wc -l < "$p/idr_pairs.tsv")" -eq 7
test -s "$p/edgeR/DAR_tested.bed"
cp "$p/DAR_counts.tsv" "$work/baseline.tsv"
cp "$p/edgeR/DAR_tested.bed" "$work/baseline.bed"
cp "$p/Master.bed" "$work/master.bed"
# Stress-test the rescue branch with a deliberately unattainable fold cutoff.
echo 'PEAK_MODE="idr"
BG_FOLD=1000000
IDR_THRESHOLD=0.01' >> "$cfg"
run --steps 3b,5
cmp "$work/baseline.tsv" "$p/DAR_counts.tsv"
cmp "$work/baseline.bed" "$p/edgeR/DAR_tested.bed"
test -s "$p/Master.bed"
if cmp -s "$work/master.bed" "$p/Master.bed"; then exit 1; fi
cmp "$work/old.tsv" "$project/Peak_nomodel/PeakCounts_th0.txt"
grep -q $'\tIDR\t' "$p/peak_qc.tsv"
grep -q '0.01' "$report"
test -s "$(dirname "$report")/peak_qc.tsv"
cp "$project/samples.tsv" "$work/samples.tsv"
sed -i 's/\tB$/\tC/' "$project/samples.tsv"
if ./run_pipeline.sh --config "$cfg" --steps 5 > "$work/log" 2>&1; then exit 1; fi
grep -q 'サンプルシートが変更' "$work/log"
cp "$work/samples.tsv" "$project/samples.tsv"
echo 'BG_BIN_SIZE=5000' >> "$cfg"
if ./run_pipeline.sh --config "$cfg" --steps 3b > "$work/log" 2>&1; then exit 1; fi
grep -q 'Step 3a' "$work/log"
echo "IDR integration tests passed."
