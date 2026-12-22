#!/usr/bin/env bash
# Step 4. 群のマージ済み BAM と個別 BAM に同じ補正と表示設定を適用する。
# 群別     BW_DIR/{group}.bw
# 個別     BW_DIR/samples/{sample_name}.bw
set -euo pipefail
_cfg="${PIPELINE_CONFIG_FILE:-$(dirname "$0")/../config.sh}"
source "${_cfg}"
source "$(dirname "$0")/run_log.sh"

# --- Substep support ---
FROM_SUB="${PIPELINE_FROM_SUBSTEP:-}"
FORCE="${PIPELINE_FORCE:-false}"
should_run_sub() { local sub="$1"; [[ -z "${FROM_SUB}" || ! "${sub}" < "${FROM_SUB}" ]]; }
if [[ -n "${FROM_SUB}" ]]; then
  echo "  Substep start: ${FROM_SUB}"
fi

MERGE_DIR="${PIPELINE_MERGED_BAM_DIR:-${DIR}/${DIR_MERGEDBAM}}"
BAM_DIR="${DIR}/${DIR_BAM}"
BW_DIR="${PIPELINE_BW_DIR:-${DIR}/${DIR_BW}}"
PEAK_DIR="${PIPELINE_PEAK_DIR:-${DIR}/${DIR_PEAKS}}"
SCRIPT_DIR_SELF="$(dirname "$0")"

mkdir -p "${MERGE_DIR}" "${BW_DIR}"

WRITE_SAMPLE_BIGWIG="${WRITE_SAMPLE_BIGWIG:-true}"
case "$WRITE_SAMPLE_BIGWIG" in
  true|false) ;;
  *) echo "ERROR: WRITE_SAMPLE_BIGWIG must be true or false"; exit 1 ;;
esac
record_params 4 WRITE_SAMPLE_BIGWIG
SCALE_TSV="$PEAK_DIR/scale_factors.tsv"
SAMPLE_TSV="$PEAK_DIR/sample_scale_factors.tsv"
SAMPLE_BW_DIR="$BW_DIR/samples"
work=$(mktemp -d "$MERGE_DIR/.step4.XXXXXXXX")
partial_bw=""
cleanup_step4() {
  if [[ -n "$partial_bw" ]]; then rm -f -- "$partial_bw"; fi
  rm -rf -- "$work"
}
trap cleanup_step4 EXIT

# Use the same sample order as R. Keep IDs as strings, including leading zeroes.
awk -F'\t' '
  { sub(/\r$/, "") }
  /^#/ || !NF {next}
  !header && $1=="sample_name" && $2=="group" {header=1; next}
  !header || NF!=2 || $1=="" || $2=="" || $0~/\// || seen[$1]++ {bad=1; exit}
  {print $1 "\t" $2; n++}
  END {if (bad || !n) exit 1}
' "$SAMPLES_TSV" > "$work/samples.tsv" || { echo "ERROR: Invalid samples.tsv"; exit 1; }

# Fail before merging a partial group when individual tracks are requested.
if [[ "$WRITE_SAMPLE_BIGWIG" == true ]]; then
  while IFS=$'\t' read -r sample group; do
    bam="$BAM_DIR/$sample.noDup.noMT.filt.sorted.bam"
    if [[ ! -s "$bam" ]]; then
      record_event 4 warning "sample $sample" "入力 BAM がありません"
      echo "ERROR: Missing sample BAM: $bam"
      exit 1
    fi
  done < "$work/samples.tsv"
fi

get_groups() {
  cut -f2 "$work/samples.tsv" | sort -u
}

get_samples_in_group() {
  awk -F'\t' -v g="$1" '("x" $2) == ("x" g) {print $1}' "$work/samples.tsv"
}

# The input BAM is coordinate-sorted. Intersect -v preserves the order, so no
# second sort is needed. Use the identical filtered BAM for csaw and bamCoverage.
prepare_sample_bam() {
  local id="$1" src="$BAM_DIR/$1.noDup.noMT.filt.sorted.bam" dest="$work/$1.bam"
  if [[ ! -s "$dest.bai" ]]; then
    echo "  [$id] Removing blacklist regions..."
    run_logged 4 bedtools intersect -v -a "$src" -b "$BLACKLIST" > "$dest"
    run_logged 4 samtools index -@ "$THREADS" "$dest"
  fi
}

# =============================================================================
#  [a] グループごとに BAM マージ → blacklist 除去 → sort → index
# =============================================================================
if should_run_sub a; then
echo "--- [a] Merging BAM files per group ---"
while IFS= read -r group; do
  OUT_BASE="${MERGE_DIR}/${group}.noBL.filtered.sorted"
  MERGED_BAM="${OUT_BASE}.bam"

  if [[ "$FORCE" != true && -s "${MERGED_BAM}" && -s "${MERGED_BAM}.bai" ]]; then
    record_event 4a reuse "$group" "$MERGED_BAM"
    echo "  [${group}] Merged BAM already exists. Skipping."
    continue
  fi

  # グループ内の sample BAM 収集
  bam_list=()
  while IFS= read -r sample; do
    bam="${BAM_DIR}/${sample}.noDup.noMT.filt.sorted.bam"
    if [[ -f "$bam" ]]; then
      bam_list+=("$bam")
    else
      record_event 4a skip "$sample" "BAM なし"
      echo "  WARNING: BAM not found for sample '${sample}': ${bam}"
    fi
  done < <(get_samples_in_group "${group}")

  if [[ ${#bam_list[@]} -eq 0 ]]; then
    record_event 4a skip "$group" "BAM なし"
    echo "  ERROR: No BAM files for group '${group}'. Skipping."
    continue
  fi

  echo "  [${group}] Merging ${#bam_list[@]} BAM(s)..."

  TEMP_MERGED="${MERGE_DIR}/${group}.tmp_merged.bam"

  if [[ ${#bam_list[@]} -eq 1 ]]; then
    # 単一サンプルのグループは入力をコピー
    cp "${bam_list[0]}" "${TEMP_MERGED}"
  else
    run_logged 4a samtools merge -f -@ "${THREADS}" "${TEMP_MERGED}" "${bam_list[@]}"
  fi

  # Blacklist 除去
  echo "  [${group}] Removing blacklist regions..."
  TEMP_NOBL="${MERGE_DIR}/${group}.tmp_noBL.bam"
  run_logged 4a bedtools intersect -v \
    -a "${TEMP_MERGED}" \
    -b "${BLACKLIST}" \
    > "${TEMP_NOBL}"
  rm -f "${TEMP_MERGED}"

  # Sort & index
  run_logged 4a samtools sort -@ "${THREADS}" -o "${MERGED_BAM}" "${TEMP_NOBL}"
  run_logged 4a samtools index -@ "${THREADS}" "${MERGED_BAM}"
  rm -f "${TEMP_NOBL}"

  echo "  [${group}] Done: ${MERGED_BAM}"
done < <(get_groups)
fi  # end substep a

# 4b. Use the same first merged group as the reference for both sets of tracks.
# 4c may reuse cached factors only for the same samples, peaks and blacklist.
sample_signature() {
  local bed="$PEAK_DIR/Peaks_250bp_th0.bed" id group
  if [[ "${PIPELINE_PEAK_MODE:-legacy}" == idr ]]; then
    bed="$PEAK_DIR/Master.bed"
  elif [[ ! -e "$bed" ]]; then
    bed="$PEAK_DIR/Peak_250bp_noBL.bed"
  fi
  sha256sum "$SAMPLES_TSV" "$bed" "$BLACKLIST" "$SCALE_TSV" "$SAMPLE_TSV"
  while IFS=$'\t' read -r id group; do
    stat -c '%n %s %y' "$BAM_DIR/$id.noDup.noMT.filt.sorted.bam"
  done < "$work/samples.tsv"
  while IFS= read -r group; do
    stat -c '%n %s %y' "$MERGE_DIR/$group.noBL.filtered.sorted.bam"
  done < <(get_groups)
}

export PIPELINE_SAMPLE_BAM_DIR=""
if [[ "$WRITE_SAMPLE_BIGWIG" == true ]]; then
  mkdir -p "$SAMPLE_BW_DIR"
  export PIPELINE_SAMPLE_BAM_DIR="$work"
fi
if should_run_sub b; then
  echo "--- [b] Computing scale factors ---"
  if [[ "$WRITE_SAMPLE_BIGWIG" == true ]]; then
    while IFS=$'\t' read -r sample group; do
      prepare_sample_bam "$sample"
    done < "$work/samples.tsv"
  fi
  run_logged 4b Rscript "$SCRIPT_DIR_SELF/04a_scale_factor.R"
  if [[ "$WRITE_SAMPLE_BIGWIG" == true ]]; then
    sample_signature > "$SAMPLE_TSV.inputs"
  fi
else
  if [[ ! -s "$SCALE_TSV" ]]; then
    echo "ERROR: Missing scale_factors.tsv. Run --steps 4b first."
    exit 1
  fi
  if [[ "$WRITE_SAMPLE_BIGWIG" == true ]]; then
    if [[ ! -s "$SAMPLE_TSV.inputs" || ! -s "$SAMPLE_TSV" ]]; then
      echo "ERROR: Individual factors missing. Run --steps 4b first."
      exit 1
    fi
    sample_signature > "$work/current.inputs"
    if ! cmp -s "$work/current.inputs" "$SAMPLE_TSV.inputs"; then
      echo "ERROR: Step 4 inputs changed. Recompute with --steps 4 --force."
      exit 1
    fi
    record_event 4b reuse "個別の補正係数" "$SAMPLE_TSV"
  fi
  record_event 4b reuse "群別の補正係数" "$SCALE_TSV"
fi
if [[ -n "${PIPELINE_RUN_DIR:-}" ]]; then
  cp "$SCALE_TSV" "$PIPELINE_RUN_DIR/"
  if [[ "$WRITE_SAMPLE_BIGWIG" == true ]]; then
    cp "$SAMPLE_TSV" "$PIPELINE_RUN_DIR/"
  fi
fi

# 4c. Only promote a finished bigWig. Preserve an existing output if a forced
# rebuild fails and never reuse a partially written file on the next run.
write_bigwig() {
  local kind="$1" id="$2" factor="$3" bam="$4" out="$5"
  if [[ "$FORCE" != true && -s "$out" ]]; then
    record_event 4c reuse "$kind $id" "$out"
    echo "  [$kind $id] Reusing $out (use --force to redo)"
    return
  fi
  if [[ "$kind" == sample ]]; then prepare_sample_bam "$id"; fi
  if [[ ! -s "$bam" ]]; then echo "ERROR: Missing BAM: $bam"; exit 1; fi
  echo "  [$kind $id] scale_factor=$factor"
  partial_bw=$(mktemp "$out.tmp.XXXXXXXX.bw")
  run_logged 4c bamCoverage \
    --bam "$bam" \
    --outFileName "$partial_bw" \
    --outFileFormat bigwig \
    --scaleFactor "$factor" \
    --normalizeUsing CPM \
    --blackListFileName "$BLACKLIST" \
    --ignoreDuplicates \
    --centerReads \
    --binSize "$BINSIZE" \
    --numberOfProcessors "$THREADS"
  if [[ ! -s "$partial_bw" ]]; then echo "ERROR: Empty bigWig: $out"; exit 1; fi
  mv -f -- "$partial_bw" "$out"
  partial_bw=""
  record_event 4c result "$kind $id" "scale_factor=$factor · $out"
}

echo "--- [c] Generating bigWig files ---"
record_params 4c BINSIZE BLACKLIST
record_event 4c param "補正方法" "CPM × 基準群のピーク CPM / 各 BAM のピーク CPM"
while IFS=$'\t' read -r group factor; do
  write_bigwig group "$group" "$factor" "$MERGE_DIR/$group.noBL.filtered.sorted.bam" "$BW_DIR/$group.bw"
done < <(tail -n +2 "$SCALE_TSV")

if [[ "$WRITE_SAMPLE_BIGWIG" == true ]]; then
  while IFS=$'\t' read -r sample factor rest; do
    write_bigwig sample "$sample" "$factor" "$work/$sample.bam" "$SAMPLE_BW_DIR/$sample.bw"
    rm -f -- "$work/$sample.bam" "$work/$sample.bam.bai"
  done < <(tail -n +2 "$SAMPLE_TSV")
  echo "  Individual bigWig: $SAMPLE_BW_DIR"
fi
echo "Step 4 complete. Group bigWig: $BW_DIR"
