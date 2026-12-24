# SeqViewer가 아직 반입하지 않는 실행 단위 파일(시료 행렬, TF 결합 자리)을 datasets/에 쓰고 staging에 올린다.
# catalog stamp가 이 유형을 unsupported_datasets[]로 옮기고 나머지 메타정보를 채운다.

library(arrow)
library(jsonlite)

sv_project_id <- function(config) {
  config$collection$project_id %||% config$project_name %||% basename(sub("/+$", "", config$output_dir))
}

sv_export_extra <- function(df, suffix, entry, config, ...) {
  sv_dir <- file.path(config$output_dir, "seqviewer")
  for (d in c("datasets", "staging")) dir.create(file.path(sv_dir, d), recursive = TRUE, showWarnings = FALSE)
  file <- paste0(sv_project_id(config), "_", suffix, ".parquet")
  write_parquet(df, file.path(sv_dir, "datasets", file), ...)
  entry <- c(entry, list(
    original_filename = file,
    assay_type        = "atac-seq",
    row_count         = nrow(df),
    import_date       = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"),
    file_path         = file
  ))
  write_json(list(entry), file.path(sv_dir, "staging", paste0(suffix, "_entries.json")),
             pretty = TRUE, auto_unbox = TRUE)
  message(sprintf("SeqViewer 파일 저장: %s (%d rows, %.1f MB)", file, nrow(df),
                  file.size(file.path(sv_dir, "datasets", file)) / 1e6))
}
