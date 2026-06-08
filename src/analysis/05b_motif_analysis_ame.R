#!/usr/bin/env Rscript
# 05b_motif_analysis_ame.R
# ATAC-seq Motif Enrichment Analysis (MEME-Suite AME)
# HOMER의 대안 — Fisher's exact test 기반 motif enrichment
#
# 요구사항: conda 환경에 meme, bedtools 설치 필요
#   conda install -c bioconda meme bedtools
#
# JASPAR2020 CORE .meme 파일 다운로드:
#   https://jaspar.elixir.no/download/data/2020/CORE/
#   파일명: JASPAR2020_CORE_vertebrates_non-redundant_pfms_meme.txt
#
# Usage:
#   Rscript src/analysis/05b_motif_analysis_ame.R <config> <compare> <base> <output_dir>

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
  library(tibble)
  library(openxlsx)
  library(ggplot2)
  library(ggrepel)
})

source("src/utils/load_data.R")

`%||%` <- function(a, b) if (!is.null(a)) a else b

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("Usage: Rscript 05b_motif_analysis_ame.R <config> <compare> <base> <output_dir>")
config_file   <- args[1]
compare_group <- args[2]
base_group    <- args[3]
output_dir    <- args[4]

config <- yaml::read_yaml(config_file)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

message("\n=== Motif Enrichment Analysis (MEME AME) ===")
message(sprintf("Comparison: %s vs %s\n", compare_group, base_group))

ame_cfg     <- config$motif_ame %||% list()
motif_db    <- ame_cfg$motif_db      %||% ""
genome_fa   <- ame_cfg$genome_fasta  %||% ""
gene_lists  <- ame_cfg$gene_lists    %||% c("up", "down")
ame_opts    <- ame_cfg$ame_options   %||% "--method fisher"

padj_cutoff <- config$da_analysis$padj_cutoff   %||% 0.05
lfc_cutoff  <- config$da_analysis$log2fc_cutoff  %||% 1.0

# ── 설정 검증 ──────────────────────────────────────────────────
if (nchar(trimws(motif_db)) == 0) {
  stop("motif_ame.motif_db가 설정되지 않았습니다.\n",
       "config의 motif_ame.motif_db에 JASPAR2020 CORE .meme 파일 경로를 지정하세요.")
}
if (!file.exists(motif_db)) stop("motif_db 파일을 찾을 수 없습니다: ", motif_db)
if (nchar(trimws(genome_fa)) == 0) {
  stop("motif_ame.genome_fasta가 설정되지 않았습니다.\n",
       "config의 motif_ame.genome_fasta에 reference genome FASTA 경로를 지정하세요.")
}
if (!file.exists(genome_fa)) stop("genome_fasta 파일을 찾을 수 없습니다: ", genome_fa)

# ── 도구 설치 확인 ─────────────────────────────────────────────
ame_bin      <- Sys.which("ame")
bedtools_bin <- Sys.which("bedtools")
if (nchar(ame_bin) == 0) {
  stop("ame를 찾을 수 없습니다. MEME-Suite가 설치되어 있는지 확인하세요.\n",
       "  conda install -c bioconda meme")
}
if (nchar(bedtools_bin) == 0) {
  stop("bedtools를 찾을 수 없습니다.\n",
       "  conda install -c bioconda bedtools")
}
message("AME 경로: ", ame_bin)
message("bedtools 경로: ", bedtools_bin)

# ── Load DA results ────────────────────────────────────────────
da_dir  <- dirname(output_dir)
res_df  <- load_da_results(file.path(da_dir, "final_da_results.csv"))
da_sets <- classify_da_peaks(res_df, padj_cutoff, lfc_cutoff)

# consensus peaks BED (background + 좌표 역조회)
bg_bed <- config$consensus_peaks_path
if (!file.exists(bg_bed)) stop("consensus_peaks_path 파일을 찾을 수 없습니다: ", bg_bed)

bg_bed_df <- tryCatch(
  read.table(bg_bed, header = FALSE, sep = "\t", stringsAsFactors = FALSE),
  error = function(e) stop("BED 파일 로딩 실패: ", e$message)
)
if (ncol(bg_bed_df) < 4) stop("BED 파일에 4번째 컬럼(peak_id)이 없습니다: ", bg_bed)
message(sprintf("Consensus BED: %d peaks 로드됨 (예: %s)", nrow(bg_bed_df), bg_bed_df[[4]][1]))

# ── 헬퍼 함수 ─────────────────────────────────────────────────

# Peak ID → BED (05_motif_analysis.R와 동일한 역조회 방식)
peaks_to_bed <- function(peak_ids, out_file) {
  if (length(peak_ids) == 0) return(FALSE)
  idx    <- match(peak_ids, bg_bed_df[[4]])
  n_miss <- sum(is.na(idx))
  if (n_miss > 0) {
    warning(sprintf("  peak_id 매칭 실패: %d / %d", n_miss, length(peak_ids)))
  }
  idx <- idx[!is.na(idx)]
  if (length(idx) == 0) { message("  BED 변환 가능한 peak이 없습니다."); return(FALSE) }
  bed_df <- data.frame(
    chr    = bg_bed_df[[1]][idx],
    start  = bg_bed_df[[2]][idx],
    end    = bg_bed_df[[3]][idx],
    name   = bg_bed_df[[4]][idx],
    score  = 0,
    strand = "."
  )
  write.table(bed_df, out_file, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = FALSE)
  message(sprintf("  BED 저장: %s (%d peaks)", basename(out_file), nrow(bed_df)))
  TRUE
}

# BED → FASTA (bedtools getfasta)
bed_to_fasta <- function(bed_file, fa_file, genome) {
  cmd <- sprintf('bedtools getfasta -fi "%s" -bed "%s" -fo "%s" -name 2>&1',
                 genome, bed_file, fa_file)
  message("  getfasta: ", basename(bed_file), " → ", basename(fa_file))
  ret <- system(cmd)
  if (ret != 0 || !file.exists(fa_file) || file.info(fa_file)$size == 0) {
    warning(sprintf("bedtools getfasta 실패 (exit %d): %s", ret, basename(bed_file)))
    return(FALSE)
  }
  TRUE
}

# Motif 이름 단축: "MA0003.3/TFAP2A" → "TFAP2A", "TFAP2A" → "TFAP2A"
shorten_ame_motif <- function(x) sub(".*/", "", trimws(as.character(x)))

# AME TSV에서 adj p-value 컬럼명 탐색
find_adjp_col <- function(df) {
  candidates <- c("adj_p-value", "adj.p.value", "adj_pvalue")
  found <- intersect(candidates, colnames(df))
  if (length(found) > 0) return(found[1])
  hits <- grep("adj.*p", colnames(df), ignore.case = TRUE, value = TRUE)
  if (length(hits) > 0) return(hits[1])
  NULL
}

# AME TSV에서 target % 계산 (TP% 컬럼 우선, fallback: pos/(pos+neg))
calc_target_pct <- function(df) {
  tp_col <- grep("^TP%$|^TP_pct$|^tp_pct$", colnames(df), ignore.case = TRUE, value = TRUE)
  if (length(tp_col) > 0) return(suppressWarnings(as.numeric(df[[tp_col[1]]])))
  if (all(c("pos", "neg") %in% colnames(df))) {
    pos <- suppressWarnings(as.integer(df[["pos"]]))
    neg <- suppressWarnings(as.integer(df[["neg"]]))
    return(ifelse(!is.na(pos) & !is.na(neg) & (pos + neg) > 0,
                  pos / (pos + neg) * 100, NA_real_))
  }
  rep(NA_real_, nrow(df))
}

# ── Background FASTA 생성 (전체 consensus peaks) ──────────────
message("\n=== Background FASTA 생성 ===")
bg_fa_file  <- file.path(output_dir, "all_peaks.fa")
bg_bed_slim <- file.path(output_dir, "all_peaks.bed")

if (!file.exists(bg_fa_file)) {
  write.table(bg_bed_df[, seq_len(min(ncol(bg_bed_df), 4))],
              bg_bed_slim, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = FALSE)
  ok <- bed_to_fasta(bg_bed_slim, bg_fa_file, genome_fa)
  if (!ok) stop("Background FASTA 생성 실패. genome_fasta 경로와 BED 파일을 확인하세요.")
  message(sprintf("  Background FASTA 저장: %s", bg_fa_file))
} else {
  message("  Background FASTA 이미 존재 — 재사용: ", bg_fa_file)
}

# ── 각 gene_list별 AME 실행 ───────────────────────────────────
message("\n=== AME 실행 ===")

for (gs_name in gene_lists) {
  peaks <- da_sets[[gs_name]]
  if (length(peaks) == 0) {
    message(sprintf("\n[%s] DA peaks 없음 — 건너뜀", gs_name))
    next
  }
  message(sprintf("\n[%s] %d peaks → AME 실행", gs_name, length(peaks)))

  bed_file <- file.path(output_dir, sprintf("%s_peaks.bed", gs_name))
  fa_file  <- file.path(output_dir, sprintf("%s_peaks.fa",  gs_name))
  ame_dir  <- file.path(output_dir, "ame_results", gs_name)
  dir.create(ame_dir, recursive = TRUE, showWarnings = FALSE)

  ok <- peaks_to_bed(peaks, bed_file)
  if (!ok) next

  ok <- bed_to_fasta(bed_file, fa_file, genome_fa)
  if (!ok) next

  cmd <- sprintf(
    'ame %s --control "%s" --oc "%s" "%s" "%s" 2>&1',
    ame_opts, bg_fa_file, ame_dir, fa_file, motif_db
  )
  message("  실행: ", cmd)
  ret <- system(cmd)
  if (ret != 0) warning(sprintf("AME 종료 코드: %d — ame.tsv가 생성되지 않았을 수 있습니다", ret))
}

# ── 결과 수집 ─────────────────────────────────────────────────
message("\n=== AME 결과 수집 ===")

read_ame_tsv <- function(gs_name) {
  tsv_path <- file.path(output_dir, "ame_results", gs_name, "ame.tsv")
  if (!file.exists(tsv_path)) return(NULL)
  df <- tryCatch(
    read.table(tsv_path, header = TRUE, sep = "\t",
               comment.char = "#", check.names = FALSE,
               stringsAsFactors = FALSE),
    error = function(e) { message("  TSV 파싱 실패: ", e$message); NULL }
  )
  if (is.null(df) || nrow(df) == 0) return(NULL)

  # adj p-value 오름차순 정렬
  adjp_col <- find_adjp_col(df)
  if (!is.null(adjp_col)) {
    df[[adjp_col]] <- suppressWarnings(as.numeric(df[[adjp_col]]))
    df <- df[order(df[[adjp_col]], na.last = TRUE), ]
  }
  df
}

all_ame <- list()
for (gs_name in gene_lists) {
  df <- read_ame_tsv(gs_name)
  all_ame[[gs_name]] <- df
  if (!is.null(df)) {
    write.csv(head(df, 20),
              file.path(output_dir, sprintf("top_ame_motifs_%s.csv", gs_name)),
              row.names = FALSE)
    message(sprintf("[%s] AME 결과: %d motifs (top 20 CSV 저장)", gs_name, nrow(df)))
  } else {
    message(sprintf("[%s] ame.tsv 없음 또는 비어있음", gs_name))
  }
}

# ── Excel 요약 ─────────────────────────────────────────────────
message("\n=== AME Excel 요약 생성 ===")

# 핵심 컬럼만 추출한 요약 데이터프레임
extract_ame_summary <- function(df, direction, n = 20) {
  if (is.null(df) || nrow(df) == 0) return(NULL)
  df <- head(df, n)

  motif_col <- if ("motif_alt_id" %in% colnames(df)) "motif_alt_id" else colnames(df)[1]
  pval_col  <- if ("p-value"      %in% colnames(df)) "p-value"      else NULL
  adjp_col  <- find_adjp_col(df)

  data.frame(
    Direction   = direction,
    TF_Name     = shorten_ame_motif(df[[motif_col]]),
    Motif_ID    = if ("motif_id"     %in% colnames(df)) df[["motif_id"]]     else NA_character_,
    Motif_AltID = if ("motif_alt_id" %in% colnames(df)) df[["motif_alt_id"]] else NA_character_,
    Consensus   = if ("consensus"    %in% colnames(df)) df[["consensus"]]    else NA_character_,
    P_value     = if (!is.null(pval_col)) suppressWarnings(as.numeric(df[[pval_col]])) else NA_real_,
    Adj_P_value = if (!is.null(adjp_col)) suppressWarnings(as.numeric(df[[adjp_col]])) else NA_real_,
    Target_pct  = calc_target_pct(df),
    Pos_seqs    = if ("pos" %in% colnames(df)) suppressWarnings(as.integer(df[["pos"]])) else NA_integer_,
    Neg_seqs    = if ("neg" %in% colnames(df)) suppressWarnings(as.integer(df[["neg"]])) else NA_integer_,
    stringsAsFactors = FALSE
  )
}

wb       <- createWorkbook()
n_sheets <- 0L

for (gs in c("up", "down")) {
  df <- all_ame[[gs]]
  if (!is.null(df) && nrow(df) > 0) {
    sheet <- paste0("AME_", toupper(gs))
    addWorksheet(wb, sheet); writeData(wb, sheet, df)
    n_sheets <- n_sheets + 1L
  }
}

# AME_Summary: UP/DOWN 상위 20개 비교
summary_rows <- bind_rows(Filter(Negate(is.null), list(
  extract_ame_summary(all_ame[["up"]],   "UP"),
  extract_ame_summary(all_ame[["down"]], "DOWN")
)))
if (nrow(summary_rows) > 0) {
  addWorksheet(wb, "AME_Summary"); writeData(wb, "AME_Summary", summary_rows)
  n_sheets <- n_sheets + 1L
}

if (n_sheets > 0) {
  excel_path <- file.path(output_dir, "motif_ame_summary.xlsx")
  saveWorkbook(wb, excel_path, overwrite = TRUE)
  message("Excel 요약 저장: ", excel_path)
} else {
  message("AME 결과 없음 — Excel 생성 건너뜀")
}

# ── 시각화 ─────────────────────────────────────────────────────
message("\n=== AME 시각화 생성 ===")

make_ame_barplot <- function(df, direction, out_file, n = 20) {
  if (is.null(df) || nrow(df) == 0) return(invisible(NULL))

  adjp_col <- find_adjp_col(df)
  pval_col <- if (!is.null(adjp_col)) adjp_col else
              if ("p-value" %in% colnames(df)) "p-value" else NULL
  if (is.null(pval_col)) { message("  p-value 컬럼 없음 — barplot 건너뜀"); return(invisible(NULL)) }

  motif_col <- if ("motif_alt_id" %in% colnames(df)) "motif_alt_id" else colnames(df)[1]

  plot_df <- data.frame(
    motif  = shorten_ame_motif(df[[motif_col]]),
    pvalue = suppressWarnings(as.numeric(df[[pval_col]])),
    stringsAsFactors = FALSE
  ) %>%
    filter(!is.na(pvalue)) %>%
    slice_head(n = n) %>%
    mutate(neg_log10p = -log10(pmax(pvalue, 1e-300)))

  if (nrow(plot_df) == 0) return(invisible(NULL))

  ylabel <- if (!is.null(adjp_col)) bquote(-log[10](adj.~p-value)) else bquote(-log[10](p-value))
  fill_col <- if (direction == "up") "#E57373" else "#64B5F6"

  p <- ggplot(plot_df, aes(x = reorder(motif, neg_log10p), y = neg_log10p)) +
    geom_col(fill = fill_col, alpha = 0.85) +
    coord_flip() +
    labs(title    = sprintf("Top AME Motifs (%s peaks)", toupper(direction)),
         subtitle = "MEME-Suite AME (Fisher's exact test)",
         x        = NULL, y = ylabel) +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(face = "bold"))
  ggsave(out_file, p,
         width  = 10,
         height = max(4, nrow(plot_df) * 0.38),
         dpi    = 150)
  message("  Barplot 저장: ", basename(out_file))
}

make_ame_dotplot <- function(up_df, down_df, out_file, n = 20) {
  if (is.null(up_df) && is.null(down_df)) return(invisible(NULL))

  get_top <- function(df, direction) {
    if (is.null(df) || nrow(df) == 0) return(NULL)
    adjp_col  <- find_adjp_col(df)
    pval_col  <- if (!is.null(adjp_col)) adjp_col else
                 if ("p-value" %in% colnames(df)) "p-value" else return(NULL)
    motif_col <- if ("motif_alt_id" %in% colnames(df)) "motif_alt_id" else colnames(df)[1]
    nn <- min(n, nrow(df))
    data.frame(
      motif      = shorten_ame_motif(df[[motif_col]])[seq_len(nn)],
      pvalue     = suppressWarnings(as.numeric(df[[pval_col]]))[seq_len(nn)],
      target_pct = calc_target_pct(df)[seq_len(nn)],
      direction  = direction,
      stringsAsFactors = FALSE
    )
  }

  plot_df <- bind_rows(get_top(up_df, "UP"), get_top(down_df, "DOWN")) %>%
    filter(!is.na(pvalue)) %>%
    mutate(neg_log10p = -log10(pmax(pvalue, 1e-300)))

  if (nrow(plot_df) == 0) return(invisible(NULL))

  has_tpct <- !all(is.na(plot_df$target_pct))

  if (has_tpct) {
    p <- ggplot(plot_df %>% filter(!is.na(target_pct)),
                aes(x = target_pct, y = neg_log10p, color = direction, label = motif)) +
      geom_point(size = 3, alpha = 0.85) +
      geom_text_repel(size = 3, max.overlaps = 20, show.legend = FALSE) +
      scale_color_manual(values = c("UP" = "#E57373", "DOWN" = "#64B5F6"),
                         name = "DA direction") +
      labs(title    = "AME Motif: UP vs DOWN Peak Comparison",
           subtitle = "MEME-Suite AME (Fisher's exact test)",
           x = "% Target Sequences with Motif",
           y = bquote(-log[10](adj.~p-value))) +
      theme_bw(base_size = 11) +
      theme(plot.title = element_text(face = "bold"), legend.position = "right")
  } else {
    # target_pct 없을 때 방향별 strip chart
    p <- ggplot(plot_df,
                aes(x = direction, y = neg_log10p, color = direction, label = motif)) +
      geom_jitter(size = 3, width = 0.15, alpha = 0.85) +
      geom_text_repel(size = 3, max.overlaps = 20, show.legend = FALSE) +
      scale_color_manual(values = c("UP" = "#E57373", "DOWN" = "#64B5F6")) +
      labs(title    = "AME Motif: UP vs DOWN Peak Comparison",
           subtitle = "MEME-Suite AME (Fisher's exact test)",
           x = NULL, y = bquote(-log[10](adj.~p-value))) +
      theme_bw(base_size = 11) +
      theme(plot.title = element_text(face = "bold"), legend.position = "none")
  }

  ggsave(out_file, p, width = 10, height = 8, dpi = 150)
  message("  Comparison dotplot 저장: ", basename(out_file))
}

make_ame_barplot(all_ame[["up"]],   "up",
                 file.path(output_dir, "ame_barplot_up.png"))
make_ame_barplot(all_ame[["down"]], "down",
                 file.path(output_dir, "ame_barplot_down.png"))
make_ame_dotplot(all_ame[["up"]], all_ame[["down"]],
                 file.path(output_dir, "ame_comparison_dotplot.png"))

message("\nAME 분석 완료. 출력: ", output_dir)
