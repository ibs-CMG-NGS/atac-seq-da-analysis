#!/usr/bin/env Rscript
# src/utils/motif_export.R
# HOMER / AME 결과 → SeqViewer motif_enrichment 표준 형식 변환 유틸리티
#
# 사용 방법 1 — 06_export_seqviewer.R에서 source()하여 함수 사용:
#   source("src/utils/motif_export.R")
#   df <- collect_motif_results(homer_dir, ame_dir, gene_lists)
#
# 사용 방법 2 — 독립 실행:
#   Rscript src/utils/motif_export.R <config> <compare> <base> <pair_output_dir> <output.parquet>
#
# SeqViewer motif_enrichment 표준 컬럼:
#   motif_name, motif_pvalue, motif_qvalue, target_pct, bg_pct, direction, tool

#' HOMER knownResults.txt → SeqViewer 표준 형식
#'
#' @param known_txt knownResults.txt 경로
#' @param direction "up" 또는 "down"
#' @return data.frame (표준 컬럼), 결과 없으면 NULL
parse_homer_for_export <- function(known_txt, direction) {
  if (!file.exists(known_txt)) return(NULL)
  df <- tryCatch(
    read.table(known_txt, header = TRUE, sep = "\t", fill = TRUE,
               check.names = FALSE, quote = "", stringsAsFactors = FALSE),
    error = function(e) NULL
  )
  if (is.null(df) || nrow(df) == 0) return(NULL)

  cn <- colnames(df)

  get_val <- function(pattern, numeric = FALSE) {
    idx <- grep(pattern, cn, ignore.case = TRUE, perl = TRUE)
    if (length(idx) == 0) return(rep(NA, nrow(df)))
    val <- df[[idx[1]]]
    if (numeric) suppressWarnings(as.numeric(sub("%", "", as.character(val))))
    else as.character(val)
  }

  out <- data.frame(
    motif_name   = trimws(sub("\\(.*", "", get_val("Motif Name"))),
    motif_pvalue = get_val("^P-value$",          numeric = TRUE),
    motif_qvalue = get_val("q-value",            numeric = TRUE),
    target_pct   = get_val("% of Target",        numeric = TRUE),
    bg_pct       = get_val("% of Background",    numeric = TRUE),
    direction    = direction,
    tool         = "homer",
    stringsAsFactors = FALSE
  )
  out[!is.na(out$motif_pvalue), ]
}

#' AME ame.tsv → SeqViewer 표준 형식
#'
#' @param ame_tsv ame.tsv 경로
#' @param direction "up" 또는 "down"
#' @return data.frame (표준 컬럼), 결과 없으면 NULL
parse_ame_for_export <- function(ame_tsv, direction) {
  if (!file.exists(ame_tsv)) return(NULL)
  df <- tryCatch(
    read.table(ame_tsv, header = TRUE, sep = "\t", comment.char = "#",
               check.names = FALSE, stringsAsFactors = FALSE),
    error = function(e) NULL
  )
  if (is.null(df) || nrow(df) == 0) return(NULL)

  cn <- colnames(df)

  motif_col <- if ("motif_alt_id" %in% cn) "motif_alt_id" else cn[1]
  pval_col  <- if ("p-value"      %in% cn) "p-value"      else NULL
  adjp_hits <- grep("adj.*p", cn, ignore.case = TRUE, value = TRUE)
  adjp_col  <- if (length(adjp_hits) > 0) adjp_hits[1] else NULL

  # target_pct: TP% 컬럼 우선, fallback: pos/(pos+neg)
  tp_hits <- grep("^TP%$|^TP_pct$", cn, ignore.case = TRUE, value = TRUE)
  if (length(tp_hits) > 0) {
    target_pct <- suppressWarnings(as.numeric(df[[tp_hits[1]]]))
  } else if (all(c("pos", "neg") %in% cn)) {
    pos <- suppressWarnings(as.integer(df[["pos"]]))
    neg <- suppressWarnings(as.integer(df[["neg"]]))
    total <- pos + neg
    target_pct <- ifelse(!is.na(pos) & !is.na(total) & total > 0, pos / total * 100, NA_real_)
  } else {
    target_pct <- rep(NA_real_, nrow(df))
  }

  # bg_pct: FP% 컬럼 우선, fallback: neg/(pos+neg)
  fp_hits <- grep("^FP%$|^FP_pct$", cn, ignore.case = TRUE, value = TRUE)
  if (length(fp_hits) > 0) {
    bg_pct <- suppressWarnings(as.numeric(df[[fp_hits[1]]]))
  } else if (all(c("pos", "neg") %in% cn)) {
    pos <- suppressWarnings(as.integer(df[["pos"]]))
    neg <- suppressWarnings(as.integer(df[["neg"]]))
    total <- pos + neg
    bg_pct <- ifelse(!is.na(neg) & !is.na(total) & total > 0, neg / total * 100, NA_real_)
  } else {
    bg_pct <- rep(NA_real_, nrow(df))
  }

  out <- data.frame(
    motif_name   = sub(".*/", "", trimws(as.character(df[[motif_col]]))),
    motif_pvalue = if (!is.null(pval_col)) suppressWarnings(as.numeric(df[[pval_col]])) else NA_real_,
    motif_qvalue = if (!is.null(adjp_col)) suppressWarnings(as.numeric(df[[adjp_col]])) else NA_real_,
    target_pct   = target_pct,
    bg_pct       = bg_pct,
    direction    = direction,
    tool         = "ame",
    stringsAsFactors = FALSE
  )
  out[!is.na(out$motif_pvalue), ]
}

#' HOMER + AME 결과를 하나의 data.frame으로 수집
#'
#' @param homer_dir  HOMER 출력 디렉토리 ({pair}/motif/). NULL이면 HOMER 건너뜀
#' @param ame_dir    AME 출력 디렉토리 ({pair}/motif_ame/). NULL이면 AME 건너뜀
#' @param gene_lists 처리할 geneset 이름 벡터 (예: c("up", "down"))
#' @return 표준 컬럼의 data.frame, 결과가 없으면 NULL
collect_motif_results <- function(homer_dir  = NULL,
                                  ame_dir    = NULL,
                                  gene_lists = c("up", "down")) {
  rows <- list()

  for (gs in gene_lists) {
    # HOMER
    if (!is.null(homer_dir)) {
      known_txt <- file.path(homer_dir, gs, "knownResults.txt")
      df <- parse_homer_for_export(known_txt, gs)
      if (!is.null(df) && nrow(df) > 0) {
        rows[[length(rows) + 1]] <- df
        cat(sprintf("  [motif_export] HOMER %s: %d motifs\n", gs, nrow(df)))
      }
    }

    # AME
    if (!is.null(ame_dir)) {
      ame_tsv <- file.path(ame_dir, "ame_results", gs, "ame.tsv")
      df <- parse_ame_for_export(ame_tsv, gs)
      if (!is.null(df) && nrow(df) > 0) {
        rows[[length(rows) + 1]] <- df
        cat(sprintf("  [motif_export] AME   %s: %d motifs\n", gs, nrow(df)))
      }
    }
  }

  if (length(rows) == 0) return(NULL)
  do.call(rbind, rows)
}

# ── 독립 실행 모드 ─────────────────────────────────────────────
if (!interactive() && sys.nframe() == 0L) {
  suppressPackageStartupMessages({
    library(yaml)
    library(arrow)
  })

  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 5) {
    stop("Usage: Rscript motif_export.R <config> <compare> <base> <pair_output_dir> <output.parquet>")
  }
  cfg_path       <- args[1]
  compare_group  <- args[2]
  base_group     <- args[3]
  pair_dir       <- args[4]
  output_parquet <- args[5]

  cfg        <- yaml::read_yaml(cfg_path)
  run_motif  <- cfg$motif$run_motif    %||% FALSE
  run_ame    <- cfg$motif_ame$run_ame  %||% FALSE
  gene_lists <- unique(c(
    if (run_motif) cfg$motif$gene_lists    %||% c("up", "down") else character(0),
    if (run_ame)   cfg$motif_ame$gene_lists %||% c("up", "down") else character(0)
  ))

  df <- collect_motif_results(
    homer_dir  = if (run_motif) file.path(pair_dir, "motif")     else NULL,
    ame_dir    = if (run_ame)   file.path(pair_dir, "motif_ame") else NULL,
    gene_lists = gene_lists
  )
  if (is.null(df)) stop("motif 결과 없음")
  dir.create(dirname(output_parquet), recursive = TRUE, showWarnings = FALSE)
  write_parquet(df, output_parquet)
  cat(sprintf("저장 완료: %s (%d 행)\n", output_parquet, nrow(df)))
}
