#!/usr/bin/env Rscript
# src/utils/tobias_export.R
# TOBIAS BINDetect 결과 → SeqViewer 표준 형식 변환 유틸리티
#
# 사용 방법 1 — 06_export_seqviewer.R에서 source()하여 함수 사용:
#   source("src/utils/tobias_export.R")
#   std_df <- read_bindetect(path, compare_group, base_group)
#   write_parquet(std_df, output_path)
#
# 사용 방법 2 — 독립 실행:
#   Rscript src/utils/tobias_export.R <bindetect_results.txt> <compare> <base> <output_parquet>
#
# SeqViewer tf_footprint 표준 컬럼:
#   motif_name, cond1_score, cond2_score,
#   footprint_change, footprint_pvalue, cond1_bound, cond2_bound

#' TOBIAS BINDetect 결과를 SeqViewer 표준 형식으로 읽기
#'
#' @param bindetect_file bindetect_results.txt 경로
#' @param compare_group  비교군 이름 (cond1)
#' @param base_group     기준군 이름 (cond2)
#' @return SeqViewer 표준 컬럼의 data.frame, 실패 시 NULL
read_bindetect <- function(bindetect_file, compare_group, base_group) {
  if (!file.exists(bindetect_file)) {
    warning("bindetect_results.txt 파일 없음: ", bindetect_file)
    return(NULL)
  }

  df <- tryCatch(
    read.table(bindetect_file, header = TRUE, sep = "\t",
               check.names = FALSE, stringsAsFactors = FALSE),
    error = function(e) { warning("파싱 실패: ", e$message); NULL }
  )
  if (is.null(df) || nrow(df) == 0) return(NULL)

  cn <- colnames(df)

  get_num <- function(pattern) {
    hits <- grep(pattern, cn, perl = TRUE, value = TRUE)
    if (length(hits) == 0) return(rep(NA_real_, nrow(df)))
    suppressWarnings(as.numeric(df[[hits[1]]]))
  }

  name_col <- if ("name" %in% cn) "name" else
              if ("motif_name" %in% cn) "motif_name" else cn[2]

  std_df <- data.frame(
    motif_name       = as.character(df[[name_col]]),
    cond1_score      = get_num(sprintf("^%s_mean_score$", compare_group)),
    cond2_score      = get_num(sprintf("^%s_mean_score$", base_group)),
    footprint_change = get_num(sprintf("^%s_%s_change$",  compare_group, base_group)),
    footprint_pvalue = get_num(sprintf("^%s_%s_pvalue$",  compare_group, base_group)),
    cond1_bound      = get_num(sprintf("^%s_bound$",      compare_group)),
    cond2_bound      = get_num(sprintf("^%s_bound$",      base_group)),
    stringsAsFactors = FALSE
  )

  # change/pvalue가 모두 NA이면 컬럼 매칭 실패로 경고
  if (all(is.na(std_df$footprint_change)) && all(is.na(std_df$footprint_pvalue))) {
    warning(sprintf(
      "footprint_change/pvalue 컬럼 매칭 실패. compare='%s', base='%s'\n실제 컬럼: %s",
      compare_group, base_group, paste(cn, collapse = ", ")
    ))
  }

  std_df
}

#' SeqViewer tf_footprint parquet 저장
#'
#' @param std_df      read_bindetect() 반환 data.frame
#' @param output_path 저장할 .parquet 파일 경로
write_tobias_parquet <- function(std_df, output_path) {
  if (!requireNamespace("arrow", quietly = TRUE)) {
    stop("arrow 패키지가 필요합니다: install.packages('arrow')")
  }
  dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
  arrow::write_parquet(std_df, output_path)
  message(sprintf("tf_footprint parquet 저장: %s (%d TFs)", output_path, nrow(std_df)))
  invisible(output_path)
}

# ── 독립 실행 모드 ─────────────────────────────────────────────
if (!interactive() && sys.nframe() == 0L) {
  suppressPackageStartupMessages({
    library(yaml)
    library(arrow)
  })

  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 4) {
    stop("Usage: Rscript tobias_export.R <bindetect_results.txt> <compare> <base> <output.parquet>")
  }
  bindetect_file <- args[1]
  compare_group  <- args[2]
  base_group     <- args[3]
  output_parquet <- args[4]

  std_df <- read_bindetect(bindetect_file, compare_group, base_group)
  if (is.null(std_df)) stop("read_bindetect() 실패")
  write_tobias_parquet(std_df, output_parquet)
  message("완료.")
}
