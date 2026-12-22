#!/usr/bin/env bash
# =============================================================================
#  ATAC-seq Pipeline — Master Orchestrator
#
#  使い方:
#    ./run_pipeline.sh                   # 全ステップ実行 (1a → 8)
#    ./run_pipeline.sh --from 3          # step 3 以降を実行
#    ./run_pipeline.sh --from 4b         # step 4 の substep b 以降を実行
#    ./run_pipeline.sh --to 4            # step 1–4 を実行
#    ./run_pipeline.sh --steps 2b,4c     # 指定 substep のみ実行
#    ./run_pipeline.sh --force --from 2b # 既存出力を無視して再実行
#    ./run_pipeline.sh --config /path/to/project/config.sh  # 外部プロジェクト
#    ./run_pipeline.sh --peak-mode legacy|idr|ask  # 起動時に方式を指定
#    ./run_pipeline.sh --version         # バージョン表示
#
#  ── Substep 一覧 ─────────────────────────────────────────
#  1a: trim_galore アダプタートリミング
#  1b: bowtie2 アライメント + samtools フィルタ
#  1c: picard 重複除去
#  2a: MACS3 callpeak (全サンプル統合)
#  2b: サミット → blacklist 除去 → 250bp 拡張
#  3a: csaw カウント + histogram 出力 (閾値未設定なら一時停止)
#  3b: 閾値フィルタ → BED / カウント行列出力
#  4a: グループごと BAM マージ + blacklist 除去
#  4b: スケールファクター算出 (R)
#  4c: bamCoverage → 群別・サンプル別のピーク補正 bigWig
#  5 : DAR 検出 (edgeR LRT)
#  6 : HOMER モチーフ解析
#  7 : PCA・可視化
#  8a: 外部 accessibility site BED を共通 peak universe に正規化
#  8b: peak-set enrichment (fgsea-like)
#
#  ── よくある再実行例 ────────────────────────────────────
#  SUMMIT_HALFWIDTH を変えた  → ./run_pipeline.sh --from 2b
#  BINSIZE を変えた           → ./run_pipeline.sh --from 4c
#  閾値確認後に再実行         → ./run_pipeline.sh --from 3b
#  DAR/HOMER/PCA/Enrichment だけやり直し → ./run_pipeline.sh --steps 5,6,7,8
# =============================================================================
set -euo pipefail
IFS=$'\n\t'

# =============================================================================
#  引数パース (設定読み込みより前に実行)
# =============================================================================
PIPELINE_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

printf -v PIPELINE_CMD '%q ' "$0" "$@"
FROM_STEP=1
FROM_SUB=""
TO_STEP=8
ONLY_STEPS=""          # --steps 用 (カンマ区切り, 例: "2b,5,6")
FORCE="false"
MODE_OPTION=""
CONFIG_FILE=""         # --config 用 (外部プロジェクトの config.sh)
declare -A STEP_FROM_SUB   # --steps 用: step番号 → 開始 substep

# stage spec "4b" → PARSED_STEP=4, PARSED_SUB=b
parse_stage() {
  local spec="$1"
  PARSED_STEP="${spec//[a-z]/}"
  PARSED_SUB="${spec//[0-9]/}"
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --from)
      parse_stage "$2"
      FROM_STEP="${PARSED_STEP}"
      FROM_SUB="${PARSED_SUB}"
      shift 2 ;;
    --to)
      parse_stage "$2"
      TO_STEP="${PARSED_STEP}"
      shift 2 ;;
    --steps)
      ONLY_STEPS="$2"
      IFS=',' read -ra _specs <<< "$2"
      for _s in "${_specs[@]}"; do
        parse_stage "$_s"
        if [[ -z "${STEP_FROM_SUB[${PARSED_STEP}]:-}" ]]; then
          STEP_FROM_SUB["${PARSED_STEP}"]="${PARSED_SUB}"
        elif [[ -n "${PARSED_SUB}" && "${PARSED_SUB}" < "${STEP_FROM_SUB[${PARSED_STEP}]}" ]]; then
          STEP_FROM_SUB["${PARSED_STEP}"]="${PARSED_SUB}"
        fi
      done
      shift 2 ;;
    --peak-mode)
      MODE_OPTION="${2:?--peak-mode requires legacy, idr or ask}"
      shift 2 ;;
    --config)
      CONFIG_FILE="$2"
      shift 2 ;;
    --force)
      FORCE="true"
      shift ;;
    --version)
      source "${PIPELINE_ROOT}/scripts/utils.sh"
      echo "ATACseq_pipeline_takubo v$(get_pipeline_version) ($(get_git_commit))"
      exit 0 ;;
    -h|--help)
      head -50 "$0" | grep '^#' | sed 's/^# \{0,2\}//'
      exit 0 ;;
    *)
      echo "Unknown argument: $1  (try --help)"
      exit 1 ;;
  esac
done

# --- ユーティリティ読み込み ---
source "${PIPELINE_ROOT}/scripts/utils.sh"

# --- Conda 環境チェック ---
EXPECTED_ENV="atacseq_takubo"
current_env="${CONDA_DEFAULT_ENV:-}"
if [[ "${current_env}" != "${EXPECTED_ENV}" ]]; then
  echo -e "\033[1;33m[WARN]\033[0m Conda環境 '${EXPECTED_ENV}' がアクティブではありません。"
  echo -e "       現在の環境: '${current_env:-none}'"
  echo ""
  echo "  セットアップ:   bash setup_env.sh"
  echo "  アクティベート: conda activate ${EXPECTED_ENV}"
  echo ""
  read -rp "このまま続行しますか？ [y/N]: " yn
  case "${yn}" in
    [Yy]*) echo "[INFO] 現在の環境で続行します。" ;;
    *)     echo "[INFO] 中断しました。"; exit 1 ;;
  esac
fi

# --- 設定読み込み ---
PIPELINE_CONFIG_FILE="${CONFIG_FILE:-${PIPELINE_ROOT}/config.sh}"
if [[ ! -f "$PIPELINE_CONFIG_FILE" ]]; then
  echo "ERROR: Config file not found: ${PIPELINE_CONFIG_FILE}"
  exit 1
fi
export PIPELINE_CONFIG_FILE
# STANDARD_CHR=( $(printf ...) ) は通常の単語分割で展開する。
IFS=$' \t\n'
source "$PIPELINE_CONFIG_FILE"
IFS=$'\n\t'
source "${PIPELINE_ROOT}/scripts/run_log.sh"

# CLI > config > legacy。旧プロジェクトと非対話ジョブには新たな入力を要求しない。
PEAK_MODE="${MODE_OPTION:-${PEAK_MODE:-legacy}}"
if [[ "$PEAK_MODE" == ask ]]; then
  PEAK_MODE=legacy
  if [[ -t 0 ]]; then
    echo "ピークの選択方法"
    echo "  1) legacy  全体 MACS3 + aveLogCPM（従来方式）"
    echo "  2) idr     全体の背景濃縮 または 群別 IDR（DAR は別集計）"
    read -rp "選択 [1/2, 既定 1]: " choice
    case "$choice" in
      1|legacy|"") ;;
      2|idr) PEAK_MODE=idr ;;
      *) echo "ERROR: 1 または 2 を選択してください。"; exit 2 ;;
    esac
  fi
fi
case "$PEAK_MODE" in
  legacy) ;;
  idr)
    DIR_PEAKS+=/idr
    DIR_PLOTS+=/idr
    DIR_BW+=/idr
    DIR_MERGEDBAM+=/idr
    FGSEA_REFERENCE_BED="${DIR}/${DIR_PEAKS}/edgeR/DAR_tested.bed"
    PIPELINE_IDR_BIN="${IDR_BIN:-idr}"
    if [[ "$PIPELINE_IDR_BIN" == idr && -n "${CONDA_PREFIX:-}" && -x "$CONDA_PREFIX/../atacseq_idr/bin/idr" ]]; then
      PIPELINE_IDR_BIN="$(realpath "$CONDA_PREFIX/../atacseq_idr/bin/idr")"
    fi
    export PIPELINE_IDR_BIN
    export PIPELINE_IDR_THRESHOLD="${IDR_THRESHOLD:-0.05}"
    export PIPELINE_IDR_PAIR_FRACTION="${IDR_PAIR_FRACTION:-0.5}"
    export PIPELINE_BG_BIN_SIZE="${BG_BIN_SIZE:-2000}"
    export PIPELINE_BG_FOLD="${BG_FOLD:-3}"
    export PIPELINE_HALFWIDTH="$SUMMIT_HALFWIDTH"
    PIPELINE_CHROMS=$(IFS=,; echo "${STANDARD_CHR[*]}")
    export PIPELINE_CHROMS
    ;;
  *) echo "ERROR: --peak-mode must be legacy, idr or ask"; exit 2 ;;
esac
export PIPELINE_PEAK_MODE="$PEAK_MODE"
: "${WRITE_SAMPLE_BIGWIG:=true}"
# Conda の R が未初期化の renv を自動取得するのを防ぐ。明示設定は優先する。
if [[ "$current_env" == "$EXPECTED_ENV" && ! -d "${PIPELINE_ROOT}/renv/library" ]]; then
  export RENV_CONFIG_AUTOLOADER_ENABLED="${RENV_CONFIG_AUTOLOADER_ENABLED:-FALSE}"
fi

# Step 8 追加前に init_project.sh で作成した設定も利用可能にする。
: "${FGSEA_MIN_SIZE:=15}" "${FGSEA_MAX_SIZE:=500}" "${FGSEA_PADJ:=0.05}"
: "${FGSEA_REFERENCE_BED:=${DIR}/${DIR_PEAKS}/Peaks_250bp_th0.bed}"
: "${DIR_PEAKSET_LIBRARY:=PeakSetLibrary}" "${DIR_FGSEA:=PeakSetEnrichment}"
export DIR_PEAKSET_LIBRARY DIR_FGSEA

# setup_env.sh がインストールした Picard を標準パスの代替として使用。
if [[ "${PICARD_JAR:-}" == "$HOME/picard/picard.jar" && ! -f "$PICARD_JAR" ]] && command -v picard >/dev/null; then
  packaged_jar="$(dirname "$(realpath "$(command -v picard)")")/picard.jar"
  if [[ -f "$packaged_jar" ]]; then PICARD_JAR="$packaged_jar"; fi
fi
export PIPELINE_PICARD_JAR="${PICARD_JAR:-}"
acquire_lock "${DIR}"
start_run_log

# --- バナー表示 ---
echo "=============================================="
echo " ATAC-seq Pipeline"
print_version_banner
echo " Date   : $(date)"
echo " User   : $(whoami)@$(hostname)"
echo " Project : ${DIR}"
echo " Mode   : ${PEAK_MODE}  (${DIR}/${DIR_PEAKS})"
echo " Log    : ${LOG}"
echo "  --from ${FROM_STEP}${FROM_SUB}  --to ${TO_STEP}  --force=${FORCE}"
[[ -n "$ONLY_STEPS" ]] && echo "  --steps ${ONLY_STEPS}"
[[ -n "$CONFIG_FILE" ]] && echo "  --config ${CONFIG_FILE}"
echo "=============================================="

# --- 環境アクティベート ---
if [[ -n "${MACS3_ENV}" && -f "${MACS3_ENV}" ]]; then
  # shellcheck source=/dev/null
  source "${MACS3_ENV}"
fi

# --- Provenance 記録 ---
generate_provenance "${DIR}"

# ── step を実行するか判断 ──────────────────────────────────
should_run() {
  local step="$1"
  if [[ -n "$ONLY_STEPS" ]]; then
    echo "$ONLY_STEPS" | tr ',' '\n' | grep -qE "^${step}[a-z]?$"
  else
    [[ $step -ge $FROM_STEP && $step -le $TO_STEP ]]
  fi
}

# ── step に対応する「開始 substep」を返す ─────────────────
get_from_substep() {
  local step="$1"
  if [[ -n "$ONLY_STEPS" ]]; then
    echo "${STEP_FROM_SUB[$step]:-}"
  elif [[ $step -eq $FROM_STEP ]]; then
    echo "$FROM_SUB"
  else
    echo ""
  fi
}

# ── step ラッパー ─────────────────────────────────────────
run_step() {
  local step_num="$1" step_name="$2"
  shift 2
  echo ""
  echo "====== Step ${step_num}: ${step_name} ======"
  echo "  Started : $(date)"
  export PIPELINE_FROM_SUBSTEP="$(get_from_substep "${step_num}")"
  export PIPELINE_FORCE="${FORCE}"
  record_event "$step_num" start "$step_name" "$PIPELINE_FROM_SUBSTEP"
  if [[ "$PEAK_MODE" == idr ]]; then
    if [[ "$step_num" == 2 || "$step_num" == 3 ]]; then
      rm -f "$PIPELINE_PEAK_DIR/step3.complete"
    elif (( step_num > 3 )); then
      local marker="$PIPELINE_PEAK_DIR/step3.complete"
      if [[ ! -s "$marker" || "$(head -1 "$marker")" != "$(sha256sum < "$SAMPLES_TSV" | cut -d' ' -f1)" ]]; then
        record_event "$step_num" warning "入力確認" "Step 3 が未完了、またはサンプルシートが変更されています。"
        record_event "$step_num" end failed 1
        echo "ERROR: IDR モードの Step 3 が未完了、またはサンプルシートが変更されています。--peak-mode idr --steps 2,3 で実行してください。"
        exit 1
      fi
      record_event "$step_num" param "Step 3 の実行記録" "$(tail -1 "$marker")"
    fi
  fi
  local rc=0
  run_logged "$step_num" "$@" || rc=$?
  if [[ "$step_num" == 3 && "$rc" == 99 ]]; then
    RUN_STATE=paused
    record_event 3 end paused "$rc"
    echo "Step 3a で一時停止しました。$PIPELINE_PEAK_DIR/Histogram_peaks.png を確認してください。"
    echo "設定ファイルで PEAK_LOGCPM_THRESHOLD を指定して再開できます。"
    printf '  %q --config %q --peak-mode legacy --from 3b\n' "$0" "$PIPELINE_CONFIG_FILE"
    exit 0
  elif (( rc != 0 )); then
    record_event "$step_num" end failed "$rc"
    echo "ERROR: Step ${step_num} failed (exit code ${rc})"
    exit "$rc"
  fi
  if [[ "$step_num" == 3 && "$PEAK_MODE" == idr ]]; then
    printf '%s\n' "$(sha256sum < "$SAMPLES_TSV" | cut -d' ' -f1)" "$PIPELINE_RUN_DIR" > "$PIPELINE_PEAK_DIR/step3.complete"
  fi
  record_event "$step_num" end complete "$rc"
  echo "  Finished: $(date)"
}

# --- サンプルシートの存在確認 ---
if [[ ! -f "${SAMPLES_TSV}" ]]; then
  echo "ERROR: samples.tsv not found at ${SAMPLES_TSV}"
  echo "  → samples.tsv を編集してサンプル名とグループを定義してください。"
  exit 1
fi

# --- 必須ツール確認 ---
check_tool() {
  command -v "$1" &>/dev/null || { echo "ERROR: '$1' not found. Please install or check PATH."; exit 1; }
}

echo "--- Checking required tools ---"
if [[ "$PEAK_MODE" == idr ]]; then
  check_tool python3
  if should_run 2 && [[ "$(get_from_substep 2)" != b ]]; then
    check_tool macs3
    if ! command -v "$PIPELINE_IDR_BIN" >/dev/null; then
      echo "ERROR: $PIPELINE_IDR_BIN がありません。README の IDR 環境を作成し IDR_BIN を指定してください。"
      exit 1
    fi
    record_event 0 software idr "$("$PIPELINE_IDR_BIN" --version 2>&1 | head -1)"
  fi
fi
if should_run 1; then
  for tool in trim_galore bowtie2 samtools; do
    check_tool "$tool"
  done
  [[ -f "${PICARD_JAR}" ]] || { echo "ERROR: picard.jar not found at ${PICARD_JAR}"; exit 1; }
fi
if should_run 2 || should_run 4 || should_run 8; then
  check_tool bedtools
fi
if should_run 2 || should_run 4; then
  check_tool samtools
fi

if should_run 4; then
  check_tool bamCoverage
fi

# HOMER チェック (Step 6 を実行する場合のみ)
if should_run 6; then
  if ! command -v findMotifsGenome.pl &>/dev/null; then
    echo "ERROR: findMotifsGenome.pl not found. Please install HOMER and add to PATH."
    echo "       See: http://homer.ucsd.edu/homer/introduction/install.html"
    exit 1
  fi
  _homer_bin="$(dirname "$(realpath "$(command -v findMotifsGenome.pl)")")"
  _homer_genome_dir="${_homer_bin}/../data/genomes/${HOMER_GENOME}"
  if [[ ! -d "${_homer_genome_dir}" ]]; then
    echo "ERROR: HOMER genome '${HOMER_GENOME}' is not installed."
    echo "       Install with: perl ${_homer_bin}/configureHomer.pl install ${HOMER_GENOME}"
    exit 1
  fi
fi

echo "  Required tools: OK"

# --- 設定変数を R スクリプトに渡す環境変数として export ---
export PIPELINE_DIR="${DIR}"
export PIPELINE_ROOT="${PIPELINE_ROOT}"
export PIPELINE_SAMPLES="${SAMPLES_TSV}"
export PIPELINE_BLACKLIST="${BLACKLIST}"
export PIPELINE_THREADS="${THREADS}"
export PIPELINE_GENOME="${GENOME}"
export PIPELINE_HOMER_GENOME="${HOMER_GENOME}"
export PIPELINE_PEAK_DIR="${DIR}/${DIR_PEAKS}"
export PIPELINE_BAM_DIR="${DIR}/${DIR_BAM}"
export PIPELINE_MERGED_BAM_DIR="${DIR}/${DIR_MERGEDBAM}"
export PIPELINE_BW_DIR="${DIR}/${DIR_BW}"
export PIPELINE_PLOTS_DIR="${DIR}/${DIR_PLOTS}"
export PIPELINE_THRESHOLD="${PEAK_LOGCPM_THRESHOLD}"
export PIPELINE_DAR_FDR="${DAR_FDR}"
export PIPELINE_DAR_LFC="${DAR_LFC}"
export PIPELINE_FGSEA_MIN_SIZE="${FGSEA_MIN_SIZE}"
export PIPELINE_FGSEA_MAX_SIZE="${FGSEA_MAX_SIZE}"
export PIPELINE_FGSEA_PADJ="${FGSEA_PADJ}"
export PIPELINE_FGSEA_REFERENCE_BED="${FGSEA_REFERENCE_BED}"
export PIPELINE_PEAK_SET_LIBRARY_DIR="${DIR}/${DIR_PEAKS}/${DIR_PEAKSET_LIBRARY}"
export PIPELINE_FGSEA_RESULTS_DIR="${DIR}/${DIR_PEAKS}/${DIR_FGSEA}"
export PIPELINE_ONLY_STEPS="${ONLY_STEPS}"

# =============================================================================
#  Step 1 – Trimming & Alignment  (1a=trim  1b=align  1c=dedup)
# =============================================================================
if should_run 1; then
  run_step 1 "Trimming & Alignment" bash "${SCRIPT_DIR}/01_mapping.sh"
fi

# =============================================================================
#  Step 2 – Peak Calling          (2a=MACS3  2b=summit→250bp)
# =============================================================================
if should_run 2; then
  run_step 2 "Peak Calling" bash "${SCRIPT_DIR}/02_peakcall.sh"
fi

# =============================================================================
#  Step 3 – Peak Counts           (3a=csaw+histogram  3b=filter)
# =============================================================================
if should_run 3; then
  run_step 3 "Peak Counts" Rscript "${SCRIPT_DIR}/03_peak_counts.R"
fi

# =============================================================================
#  Step 4 – Scale Factors & BigWig (4a=bammerge  4b=scalefactor  4c=bigwig)
# =============================================================================
if should_run 4; then
  run_step 4 "Scale Factors & BigWig" bash "${SCRIPT_DIR}/04_scale_deeptools.sh"
fi

# =============================================================================
#  Step 5 – DAR Detection
# =============================================================================
if should_run 5; then
  run_step 5 "DAR Detection (edgeR LRT)" Rscript "${SCRIPT_DIR}/05_DAR_edgeR.R"
fi

# =============================================================================
#  Step 6 – HOMER Motif Analysis
# =============================================================================
if should_run 6; then
  run_step 6 "HOMER Motif Analysis" bash "${SCRIPT_DIR}/06_HOMER.sh"
fi

# =============================================================================
#  Step 7 – PCA & Visualization
# =============================================================================
if should_run 7; then
  run_step 7 "PCA & Visualization" Rscript "${SCRIPT_DIR}/07_PCA_plots.R"
fi

# =============================================================================
#  Step 8 – Peak-set enrichment
# =============================================================================
if should_run 8; then
  run_step 8 "Peak-set enrichment" bash "${SCRIPT_DIR}/08_peakset_enrichment.sh"
fi

RUN_STATE=complete
echo ""
echo "=============================================="
echo " Pipeline COMPLETE: $(date)"
echo " Log: ${LOG}"
echo " Provenance: ${DIR}/provenance.yml"
echo "=============================================="
