#!/usr/bin/env bash
# =============================================================================
#  Step 2: Peak Calling
#
#  処理内容:
#    1. 全サンプルの dedup BAM を入力として MACS3 callpeak (必要に応じて control BAM を指定)
#       → 全サンプル統合の単一 peak set を生成
#    2. サミットファイルからブラックリスト領域を除外
#    3. サミットを中心に ±SUMMIT_HALFWIDTH (デフォルト 125bp) に拡張
#       → Peak_250bp_noBL.bed (250bp 固定長ピーク)
#
#  入力: BAM/*.noDup.noMT.filt.sorted.bam
#        config.sh の MACS3_CONTROL_BAMS (任意)
#  出力: Peak_nomodel/aggregated/       (MACS3 生出力)
#        Peak_nomodel/aggregated/aggregated_control.bam (control 複数時のみ)
#        Peak_nomodel/Summits_noBL.bed  (ブラックリスト除外済サミット)
#        Peak_nomodel/Peak_250bp_noBL.bed (250bp拡張ピーク, csaw入力)
# =============================================================================
set -euo pipefail
_cfg="${PIPELINE_CONFIG_FILE:-$(dirname "$0")/../config.sh}"
source "${_cfg}"
source "$(dirname "$0")/run_log.sh"

# --- Substep control ---
# FROM_SUB: ""/"a"=MACS3+summit  "b"=summit only
FROM_SUB="${PIPELINE_FROM_SUBSTEP:-}"
FORCE="${PIPELINE_FORCE:-false}"

should_run_sub() {
  local sub="$1"
  [[ -z "${FROM_SUB}" || ! "${sub}" < "${FROM_SUB}" ]]
}

if [[ -n "${FROM_SUB}" ]]; then
  echo "  Substep start: ${FROM_SUB}"
fi

PEAK_DIR="${PIPELINE_PEAK_DIR:-${DIR}/${DIR_PEAKS}}"
BAM_DIR="${DIR}/${DIR_BAM}"
AGG_DIR="${PEAK_DIR}/aggregated"
CONTROL_MERGED_BAM="${AGG_DIR}/aggregated_control.bam"

mkdir -p "${AGG_DIR}"

# --- dedup BAM ファイル収集 ---
if [[ "${PIPELINE_PEAK_MODE:-legacy}" == idr ]]; then
  echo "Using only BAM files listed in $PIPELINE_SAMPLES"
else
  shopt -s nullglob
  BAM_FILES=( "${BAM_DIR}"/*.noDup.noMT.filt.sorted.bam )
  shopt -u nullglob

  if [[ ${#BAM_FILES[@]} -eq 0 ]]; then
    echo "ERROR: No dedup BAM files found in ${BAM_DIR}"
    exit 1
  fi

  echo "Found ${#BAM_FILES[@]} BAM file(s):"
  printf '  %s\n' "${BAM_FILES[@]}"
fi

# --- control BAM ファイル収集 ---
CONTROL_FILES=()
if declare -p MACS3_CONTROL_BAMS >/dev/null 2>&1; then
  CONTROL_FILES=( "${MACS3_CONTROL_BAMS[@]}" )
fi

for control_bam in "${CONTROL_FILES[@]}"; do
  if [[ ! -f "${control_bam}" ]]; then
    echo "ERROR: Control BAM not found: ${control_bam}"
    exit 1
  fi
done

CONTROL_BAM=""
if [[ ${#CONTROL_FILES[@]} -gt 1 ]]; then
  if [[ "${PIPELINE_PEAK_MODE:-legacy}" == idr && "$FROM_SUB" == b ]]; then
    record_event 2 reuse "control BAM" "$CONTROL_MERGED_BAM"
  elif [[ "${PIPELINE_PEAK_MODE:-legacy}" == legacy && "${FORCE}" != "true" && -f "${CONTROL_MERGED_BAM}" && -f "${CONTROL_MERGED_BAM}.bai" ]]; then
    record_event 2 reuse "control BAM" "$CONTROL_MERGED_BAM"
    echo "Using existing merged control BAM: ${CONTROL_MERGED_BAM}"
  else
    echo "Merging ${#CONTROL_FILES[@]} control BAM file(s)..."
    run_logged 2 samtools merge -f -@ "${THREADS:-1}" "${CONTROL_MERGED_BAM}" "${CONTROL_FILES[@]}"
    samtools index -@ "${THREADS:-1}" "${CONTROL_MERGED_BAM}"
  fi
  CONTROL_BAM="${CONTROL_MERGED_BAM}"
elif [[ ${#CONTROL_FILES[@]} -eq 1 ]]; then
  CONTROL_BAM="${CONTROL_FILES[0]}"
fi

if [[ -n "${CONTROL_BAM}" ]]; then
  echo "Using control BAM: ${CONTROL_BAM}"
else
  echo "No control BAM specified. Running MACS3 without control."
fi

MACS3_OPTS=(-f "${MACS3_FORMAT}" -p "${MACS3_PVALUE}" -g "${GENOME_SIZE_MACS}" --keep-dup all)
[[ "${MACS3_NOMODEL:-false}" == "true" ]] && MACS3_OPTS+=(--nomodel)
[[ -n "${MACS3_EXTSIZE:-}" ]]             && MACS3_OPTS+=(--extsize "${MACS3_EXTSIZE}")
[[ -n "${MACS3_SHIFT:-}" ]]               && MACS3_OPTS+=(--shift   "${MACS3_SHIFT}")
[[ -n "${CONTROL_BAM}" ]]                 && MACS3_OPTS+=(-c "${CONTROL_BAM}")

if [[ "${PIPELINE_PEAK_MODE:-legacy}" == idr ]]; then
  record_params 2 MACS3_FORMAT GENOME_SIZE_MACS MACS3_PVALUE MACS3_NOMODEL MACS3_EXTSIZE MACS3_SHIFT BLACKLIST SUMMIT_HALFWIDTH
  run_logged 2 python3 "${SCRIPT_DIR}/idr_peaks.py" "${MACS3_OPTS[@]}"
  exit 0
fi

# =============================================================================
#  [a] MACS3 peak calling — 全サンプル統合
# =============================================================================
if should_run_sub a; then
  SUMMIT_FILE="${AGG_DIR}/aggregated_narrow_summits.bed"
  if [[ "${FORCE}" != "true" && -f "${SUMMIT_FILE}" ]]; then
    record_event 2a reuse MACS3 "$SUMMIT_FILE"
    echo "[a] Summit file already exists, skipping MACS3 (use --force to redo)"
  else
    echo "[a] Running MACS3 callpeak (format=${MACS3_FORMAT}, nomodel=${MACS3_NOMODEL:-false}, p=${MACS3_PVALUE})..."
    record_params 2a MACS3_FORMAT GENOME_SIZE_MACS MACS3_PVALUE MACS3_NOMODEL MACS3_EXTSIZE MACS3_SHIFT
    run_logged 2a macs3 callpeak "${MACS3_OPTS[@]}" \
      -t "${BAM_FILES[@]}" \
      --outdir "${AGG_DIR}" -n aggregated_narrow \
      2>&1 | tee "${AGG_DIR}/macs3.log"
  fi
  echo "  Raw peaks called: $(wc -l < "${AGG_DIR}/aggregated_narrow_peaks.narrowPeak")"
fi

# =============================================================================
#  [b] Blacklist 除去 + summit → 250bp 拡張
# =============================================================================
if should_run_sub b; then
  SUMMIT_FILE="${AGG_DIR}/aggregated_narrow_summits.bed"
  if [[ ! -f "${SUMMIT_FILE}" ]]; then
    echo "ERROR: Summit file not found: ${SUMMIT_FILE}"
    echo "  Hint: Run substep a first:  ./run_pipeline.sh --from 2a"
    exit 1
  fi

  record_params 2b BLACKLIST SUMMIT_HALFWIDTH
  BL_NOCHR="${PEAK_DIR}/blacklist_noChrY.bed"
  grep -v "^chrY" "${BLACKLIST}" > "${BL_NOCHR}"

  echo "[b] Removing blacklist + extending to $((SUMMIT_HALFWIDTH * 2)) bp..."
  SUMMITS_NOBL="${PEAK_DIR}/Summits_noBL.bed"
  cat "${AGG_DIR}/aggregated_narrow_summits.bed" \
    | sort -k1,1V -k2,2n \
    | run_logged 2b bedtools intersect -v -a stdin -b "${BL_NOCHR}" -sorted \
    > "${SUMMITS_NOBL}"
  echo "  Summits after blacklist removal: $(wc -l < "${SUMMITS_NOBL}")"

  PEAKS_250="${PEAK_DIR}/Peak_250bp_noBL.bed"
  awk -v hw="${SUMMIT_HALFWIDTH}" 'BEGIN{OFS="\t"}{
    s=$2-hw; e=$2+hw; if(s<0)s=0; print $1,s,e
  }' "${SUMMITS_NOBL}" | sort -k1,1V -k2,2n > "${PEAKS_250}"
  record_event 2b result "ピーク数" "$(wc -l < "$PEAKS_250") (幅 $((SUMMIT_HALFWIDTH * 2)) bp)"
  echo "  Fixed-size peaks ($((SUMMIT_HALFWIDTH*2)) bp): $(wc -l < "${PEAKS_250}")"
fi

echo ""
echo "Step 2 complete."
echo "  Summits (no blacklist) : ${SUMMITS_NOBL}"
echo "  Fixed-size peaks       : ${PEAKS_250}"
