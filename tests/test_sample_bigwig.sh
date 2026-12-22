#!/usr/bin/env bash
# Legacy, overlapping sample and group names, blacklist, resume, opt-out and failure.
set -euo pipefail
cd "$(dirname "$0")/.."
export RENV_CONFIG_AUTOLOADER_ENABLED=FALSE OPENBLAS_NUM_THREADS=1
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
project="$work/track project"
bash init_project.sh "$project" >/dev/null
python3 tests/make_inputs.py "$project"
cfg="$project/config.sh"
sed -i '/^WRITE_SAMPLE_BIGWIG=/d' "$cfg"
cat >> "$cfg" <<'CONFIG'
PEAK_MODE="legacy"
MACS3_ENV=""
BLACKLIST="$DIR/empty-regions.bed"
THREADS=1
PEAK_LOGCPM_THRESHOLD="none"
CONFIG
sed -i 's/\tA$/\ttest_A1/' "$project/samples.tsv"
printf 'chr1\t15000\t15500\n' > "$project/empty-regions.bed"
p="$project/Peak_nomodel"
bw="$project/bw_for_deeptools"
sed -i '10,$d' "$p/Peak_250bp_noBL.bed"

run() {
  ./run_pipeline.sh --config "$cfg" "$@" </dev/null > "$work/log" 2>&1 || {
    tail -45 "$work/log"
    exit 1
  }
  report=$(sed -n 's/^ Report : //p' "$work/log" | tail -1)
  test -s "$report"
}
run --steps 3,4
python3 -B tests/check_bigwig.py "$project" legacy
test -s "$bw/test_A1.bw"
test -s "$bw/samples/test_A1.bw"
cmp "$p/sample_scale_factors.tsv" "$(dirname "$report")/sample_scale_factors.tsv"
cp "$bw/samples/test_A1.bw" "$work/original.bw"
rm "$bw/samples/test_A1.bw"
run --steps 4c
cmp "$bw/samples/test_A1.bw" "$work/original.bw"
grep -q $'4c\treuse\tsample test_A2' "$(dirname "$report")/events.tsv"
test "$(grep -c $'4c\tcommand\tbamCoverage' "$(dirname "$report")/events.tsv")" -eq 1
printf 'chr1\t400000\t400250\n' > "$p/Peaks_250bp_th0.bed"
if ./run_pipeline.sh --config "$cfg" --steps 4c > "$work/log" 2>&1; then exit 1; fi
grep -q 'Step 4 inputs changed' "$work/log"
if ./run_pipeline.sh --config "$cfg" --steps 4b --force > "$work/log" 2>&1; then exit 1; fi
grep -q 'no reads in peaks' "$work/log"
cmp "$bw/samples/test_A1.bw" "$work/original.bw"
test -z "$(find "$project/MergedBAM" -name '.step4.*')"
mv "$project/BAM/test_A1.noDup.noMT.filt.sorted.bam" "$work/missing.bam"
if ./run_pipeline.sh --config "$cfg" --steps 4 > "$work/log" 2>&1; then exit 1; fi
grep -q 'Missing sample BAM' "$work/log"
mv "$work/missing.bam" "$project/BAM/test_A1.noDup.noMT.filt.sorted.bam"
echo 'WRITE_SAMPLE_BIGWIG=false' >> "$cfg"
run --steps 3b,4b --force
test ! -e "$(dirname "$report")/sample_scale_factors.tsv"
test "$(grep -c $'4c\tcommand\tbamCoverage' "$(dirname "$report")/events.tsv")" -eq 2
echo 'Individual bigWig integration tests passed.'
