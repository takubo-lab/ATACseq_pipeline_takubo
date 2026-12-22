# run_log.sh と同じ形式で、R で確定したパラメータと結果を実行ごとに保存する。
record_event <- function(step, kind, name, value) {
  run_dir <- Sys.getenv("PIPELINE_RUN_DIR")
  if (!nzchar(run_dir)) return(invisible(NULL))
  clean <- function(x) gsub("[\t\r\n]", " ", as.character(x))
  rows <- data.frame(time = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
                     step, kind, name = clean(name), value = clean(value))
  write.table(rows, file.path(run_dir, "events.tsv"), sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = FALSE, append = TRUE)
}
