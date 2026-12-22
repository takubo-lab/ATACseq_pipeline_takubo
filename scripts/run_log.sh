#!/usr/bin/env bash
# run_pipeline.sh と各ステップから使用。単独での実行時は記録を省略する。
# events.tsv: time / step (0 = run) / kind / name / value
record_event() {
  [[ -n "${PIPELINE_RUN_DIR:-}" ]] || return 0
  local name="$3" value="${4-}"
  name=${name//[$'\t\r\n']/ }
  value=${value//[$'\t\r\n']/ }
  printf '%s\t%s\t%s\t%s\t%s\n' "$(date -Iseconds)" "$1" "$2" "$name" "$value" >> "${PIPELINE_RUN_DIR}/events.tsv"
}

# 記録対象を明示し、環境変数や config.sh 全体の書き出しを避ける。
record_params() {
  local step="$1" key
  shift
  for key in "$@"; do
    record_event "$step" param "$key" "${!key-}"
  done
}

# 引数展開後のコマンドを記録。パイプやリダイレクトに記録内容を混ぜない。
run_logged() {
  local step="$1" cmd
  shift
  printf -v cmd '%q ' "$@"
  record_event "$step" command "$1" "${cmd% }"
  "$@"
}

start_run_log() {
  local run_id
  RUN_STATE=failed
  mkdir -p "${DIR}/logs"
  PIPELINE_RUN_DIR=$(mktemp -d "${DIR}/logs/run_$(date +%Y%m%d_%H%M%S)_XXXXXX")
  export PIPELINE_RUN_DIR
  run_id=${PIPELINE_RUN_DIR##*/run_}
  LOG="${DIR}/logs/pipeline_${run_id}.log"
  exec > >(tee -a "$LOG") 2>&1
  trap 'finish_run_log "$?"' EXIT
  trap 'exit 130' INT
  trap 'exit 143' TERM
  trap 'exit 129' HUP
  printf 'time\tstep\tkind\tname\tvalue\n' > "${PIPELINE_RUN_DIR}/events.tsv"
  record_event 0 start "ATAC-seq" "${PIPELINE_CMD% }"
  record_event 0 meta "プロジェクト" "$DIR"
  record_event 0 meta "作業ディレクトリ" "$PWD"
  record_event 0 meta "設定ファイル" "$PIPELINE_CONFIG_FILE"
  record_event 0 meta "サンプルシート" "$SAMPLES_TSV"
  record_event 0 meta "パイプライン" "v$(get_pipeline_version) ($(get_git_commit))"
  record_event 0 meta "実行環境" "${CONDA_DEFAULT_ENV:-—} · $(whoami)@$(hostname)"
  record_event 0 meta "ログ" "${LOG##*/}"
  record_params 0 PEAK_MODE GENOME ASSAY_TYPE THREADS FORCE
  record_event 0 meta "ピーク出力先" "$DIR/$DIR_PEAKS"
  if [[ -f "$SAMPLES_TSV" ]]; then
    awk -F '\t' '!/^#/ && NF >= 2 {print $1 "\t" $2}' "$SAMPLES_TSV" > "${PIPELINE_RUN_DIR}/samples.tsv"
  fi
  echo " Report : ${PIPELINE_RUN_DIR}/report.html"
}

# エラー時も元の終了コードとロック解除を維持する。
finish_run_log() {
  local rc="$1"
  set +e
  record_event 0 end "$RUN_STATE" "$rc"
  if python3 "${PIPELINE_ROOT}/scripts/render_report.py" "$PIPELINE_RUN_DIR"; then
    echo " Report : ${PIPELINE_RUN_DIR}/report.html"
  else
    echo "WARNING: HTML 作成失敗。実行記録: ${PIPELINE_RUN_DIR}/events.tsv" >&2
  fi
  release_lock
  exit "$rc"
}
