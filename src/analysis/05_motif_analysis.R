#!/usr/bin/env Rscript
# 05_motif_analysis.R
# ATAC-seq Motif Enrichment Analysis (HOMER)
# ATAC-seq 고유 분석 — RNA-seq에는 없는 스텝
#
# 요구사항: conda 환경에 homer 설치 필요
#   conda install -c bioconda homer
#   perl $(which configureHomer.pl) -install <genome>  (예: mm10, hg38)
#
# Usage:
#   Rscript src/analysis/05_motif_analysis.R <config> <compare> <base> <output_dir>

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
  library(tibble)
  library(GenomicRanges)
  library(rtracklayer)
  library(openxlsx)
  library(ggplot2)
  library(ggrepel)
})

source("src/utils/load_data.R")

`%||%` <- function(a, b) if (!is.null(a)) a else b

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("Usage: Rscript 05_motif_analysis.R <config> <compare> <base> <output_dir>")
config_file   <- args[1]
compare_group <- args[2]
base_group    <- args[3]
output_dir    <- args[4]

config <- yaml::read_yaml(config_file)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

message("\n=== Motif Enrichment Analysis (HOMER) ===")
message(sprintf("Comparison: %s vs %s\n", compare_group, base_group))

motif_cfg    <- config$motif %||% list()
homer_genome <- motif_cfg$homer_genome %||% "mm10"
homer_opts   <- motif_cfg$homer_options %||% "-size 200 -mask"
gene_lists   <- motif_cfg$gene_lists   %||% c("up", "down")

padj_cutoff  <- config$da_analysis$padj_cutoff   %||% 0.05
lfc_cutoff   <- config$da_analysis$log2fc_cutoff  %||% 1.0

# ── HOMER 설치 확인 ────────────────────────────────────────────
homer_path <- Sys.which("findMotifsGenome.pl")
if (nchar(homer_path) == 0) {
  stop("HOMER를 찾을 수 없습니다. conda 환경에 homer가 설치되어 있는지 확인하세요.\n",
       "  conda install -c bioconda homer\n",
       "  perl $(which configureHomer.pl) -install ", homer_genome)
}
message("HOMER 경로: ", homer_path)

# ── Load DA results ────────────────────────────────────────────
da_dir  <- dirname(output_dir)   # output/pairwise/{pair}
res_df  <- load_da_results(file.path(da_dir, "final_da_results.csv"))
da_sets <- classify_da_peaks(res_df, padj_cutoff, lfc_cutoff)

# consensus peaks BED (background 및 좌표 역조회용)
bg_bed <- config$consensus_peaks_path
if (!file.exists(bg_bed)) {
  stop("consensus_peaks_path 파일을 찾을 수 없습니다: ", bg_bed,
       "\nconfig.yml의 consensus_peaks_path를 확인하세요.")
}

# BED 전체 로드 (peak_id 좌표 역조회용)
message("Consensus BED 로딩: ", bg_bed)
bg_bed_df <- tryCatch(
  read.table(bg_bed, header = FALSE, sep = "\t", stringsAsFactors = FALSE),
  error = function(e) stop("BED 파일 로딩 실패: ", e$message)
)
if (ncol(bg_bed_df) < 4) {
  stop("BED 파일에 4번째 컬럼(peak_id)이 없습니다: ", bg_bed)
}
message(sprintf("  %d peaks 로드됨 (예: %s)", nrow(bg_bed_df), bg_bed_df[[4]][1]))

# ── 헬퍼 함수 ─────────────────────────────────────────────────

# Peak ID → BED 변환 (consensus BED 4번째 컬럼 역조회)
# 구버전: chr:start-end 파싱 시도 → Interval_XXXXX 형식에서 항상 실패하던 버그 수정
peaks_to_bed <- function(peak_ids, out_file) {
  if (length(peak_ids) == 0) return(FALSE)

  idx <- match(peak_ids, bg_bed_df[[4]])
  n_miss <- sum(is.na(idx))
  if (n_miss > 0) {
    warning(sprintf("  peak_id 매칭 실패: %d / %d (BED 4번째 컬럼 확인 필요)",
                    n_miss, length(peak_ids)))
  }
  idx <- idx[!is.na(idx)]
  if (length(idx) == 0) {
    message("  BED 변환 가능한 peak이 없습니다.")
    return(FALSE)
  }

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
  message(sprintf("  BED 파일 저장: %s (%d peaks)", out_file, nrow(bed_df)))
  TRUE
}

# HOMER 결과 컬럼 추출 (동적 컬럼명 대응)
homer_get_col <- function(df, pattern, as_numeric = FALSE) {
  if (is.null(df)) return(rep(NA, 0))
  idx <- grep(pattern, colnames(df), ignore.case = TRUE, perl = TRUE)
  if (length(idx) == 0) return(rep(NA, nrow(df)))
  val <- df[[idx[1]]]
  if (as_numeric) suppressWarnings(as.numeric(sub("%", "", as.character(val)))) else val
}

# Motif Name 단축 (괄호 이전 TF명만 사용)
shorten_motif <- function(x) trimws(sub("\\(.*", "", as.character(x)))

# ── HOMER 실행 ─────────────────────────────────────────────────
run_homer <- function(target_bed, out_dir, genome, opts) {
  cmd <- sprintf(
    "findMotifsGenome.pl %s %s %s %s -bg %s -p 4",
    target_bed, genome, out_dir, opts, bg_bed
  )
  message("  실행: ", cmd)
  ret <- system(cmd)
  if (ret != 0) warning(sprintf("HOMER 종료 코드: %d", ret))
  ret
}

# ── 각 gene_list별 실행 ────────────────────────────────────────
for (gs_name in gene_lists) {
  peaks <- da_sets[[gs_name]]
  if (length(peaks) == 0) {
    message(sprintf("\n[%s] DA peaks 없음 — 건너뜀", gs_name))
    next
  }

  message(sprintf("\n[%s] %d peaks → HOMER 실행", gs_name, length(peaks)))

  gs_dir   <- file.path(output_dir, gs_name)
  bed_file <- file.path(output_dir, sprintf("%s_peaks.bed", gs_name))

  dir.create(gs_dir, recursive = TRUE, showWarnings = FALSE)

  ok <- peaks_to_bed(peaks, bed_file)
  if (!ok) next

  run_homer(bed_file, gs_dir, homer_genome, homer_opts)
}

# ── 결과 수집 ─────────────────────────────────────────────────
message("\n=== HOMER 결과 수집 ===")

read_homer_tsv <- function(path) {
  if (!file.exists(path)) return(NULL)
  tryCatch(
    read.table(path, header = TRUE, sep = "\t", fill = TRUE,
               check.names = FALSE, quote = "", comment.char = ""),
    error = function(e) NULL
  )
}

all_known  <- list()
all_denovo <- list()

for (gs_name in gene_lists) {
  gs_dir <- file.path(output_dir, gs_name)

  known_df <- read_homer_tsv(file.path(gs_dir, "knownResults.txt"))
  all_known[[gs_name]] <- known_df
  if (!is.null(known_df) && nrow(known_df) > 0) {
    # Top 20 CSV (기존 동작 유지)
    write.csv(head(known_df, 20),
              file.path(output_dir, sprintf("top_known_motifs_%s.csv", gs_name)),
              row.names = FALSE)
    message(sprintf("[%s] Known motifs: %d (top 20 CSV 저장)", gs_name, nrow(known_df)))
  } else {
    message(sprintf("[%s] knownResults.txt 없음 또는 비어있음", gs_name))
  }

  denovo_df <- read_homer_tsv(file.path(gs_dir, "homerResults.txt"))
  all_denovo[[gs_name]] <- denovo_df
  if (!is.null(denovo_df) && nrow(denovo_df) > 0) {
    message(sprintf("[%s] De novo motifs: %d", gs_name, nrow(denovo_df)))
  }
}

# ── Excel 요약 ─────────────────────────────────────────────────
message("\n=== Excel 요약 생성 ===")

# known results에서 핵심 컬럼 추출 (비교 요약용)
extract_known_summary <- function(df, direction, n = 20) {
  if (is.null(df) || nrow(df) == 0) return(NULL)
  df <- head(df, n)
  data.frame(
    Direction  = direction,
    Motif_Name = as.character(homer_get_col(df, "Motif Name")),
    Consensus  = as.character(homer_get_col(df, "Consensus")),
    P_value    = homer_get_col(df, "^P-value$",  as_numeric = TRUE),
    q_value    = homer_get_col(df, "q-value",    as_numeric = TRUE),
    Target_pct = homer_get_col(df, "% of Target", as_numeric = TRUE),
    BG_pct     = homer_get_col(df, "% of Background", as_numeric = TRUE),
    stringsAsFactors = FALSE
  )
}

wb       <- createWorkbook()
n_sheets <- 0L

for (gs in c("up", "down")) {
  df <- all_known[[gs]]
  if (!is.null(df) && nrow(df) > 0) {
    # P-value 오름차순 정렬
    pval_idx <- grep("^P-value$", colnames(df), ignore.case = TRUE)
    if (length(pval_idx) > 0) {
      df[[pval_idx[1]]] <- suppressWarnings(as.numeric(df[[pval_idx[1]]]))
      df <- df[order(df[[pval_idx[1]]], na.last = TRUE), ]
    }
    sheet <- paste0("Known_", toupper(gs))
    addWorksheet(wb, sheet); writeData(wb, sheet, df)
    n_sheets <- n_sheets + 1L
  }
}

# Known_Summary: UP/DOWN 상위 20개 나란히
summary_rows <- bind_rows(Filter(Negate(is.null), list(
  extract_known_summary(all_known[["up"]],   "UP"),
  extract_known_summary(all_known[["down"]], "DOWN")
)))
if (nrow(summary_rows) > 0) {
  addWorksheet(wb, "Known_Summary"); writeData(wb, "Known_Summary", summary_rows)
  n_sheets <- n_sheets + 1L
}

for (gs in c("up", "down")) {
  df <- all_denovo[[gs]]
  if (!is.null(df) && nrow(df) > 0) {
    sheet <- paste0("Denovo_", toupper(gs))
    addWorksheet(wb, sheet); writeData(wb, sheet, df)
    n_sheets <- n_sheets + 1L
  }
}

if (n_sheets > 0) {
  excel_path <- file.path(output_dir, "motif_enrichment_summary.xlsx")
  saveWorkbook(wb, excel_path, overwrite = TRUE)
  message("Excel 요약 저장: ", excel_path)
} else {
  message("HOMER 결과 없음 — Excel 생성 건너뜀")
}

# ── 시각화 ─────────────────────────────────────────────────────
message("\n=== HOMER 시각화 생성 ===")

make_homer_barplot <- function(df, direction, out_file) {
  if (is.null(df) || nrow(df) == 0) return(invisible(NULL))

  plot_df <- data.frame(
    motif  = shorten_motif(homer_get_col(df, "Motif Name")),
    pvalue = homer_get_col(df, "^P-value$", as_numeric = TRUE),
    stringsAsFactors = FALSE
  ) %>%
    filter(!is.na(pvalue)) %>%
    slice_head(n = 20) %>%
    mutate(neg_log10p = -log10(pmax(pvalue, 1e-300)))

  if (nrow(plot_df) == 0) return(invisible(NULL))

  fill_col <- if (direction == "up") "#E57373" else "#64B5F6"
  p <- ggplot(plot_df, aes(x = reorder(motif, neg_log10p), y = neg_log10p)) +
    geom_col(fill = fill_col, alpha = 0.85) +
    coord_flip() +
    labs(title = sprintf("Top HOMER Known Motifs (%s peaks)", toupper(direction)),
         x = NULL, y = bquote(-log[10](P-value))) +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(face = "bold"))
  ggsave(out_file, p,
         width  = 10,
         height = max(4, nrow(plot_df) * 0.38),
         dpi    = 150)
  message("  Barplot 저장: ", basename(out_file))
}

make_homer_dotplot <- function(up_df, down_df, out_file) {
  if (is.null(up_df) && is.null(down_df)) return(invisible(NULL))

  get_top <- function(df, direction, n = 20) {
    if (is.null(df) || nrow(df) == 0) return(NULL)
    n <- min(n, nrow(df))
    data.frame(
      motif      = shorten_motif(homer_get_col(df, "Motif Name"))[seq_len(n)],
      pvalue     = homer_get_col(df, "^P-value$",       as_numeric = TRUE)[seq_len(n)],
      target_pct = homer_get_col(df, "% of Target",     as_numeric = TRUE)[seq_len(n)],
      direction  = direction,
      stringsAsFactors = FALSE
    )
  }

  plot_df <- bind_rows(
    get_top(up_df,   "UP"),
    get_top(down_df, "DOWN")
  ) %>%
    filter(!is.na(pvalue), !is.na(target_pct)) %>%
    mutate(neg_log10p = -log10(pmax(pvalue, 1e-300)))

  if (nrow(plot_df) == 0) return(invisible(NULL))

  p <- ggplot(plot_df,
              aes(x = target_pct, y = neg_log10p,
                  color = direction, label = motif)) +
    geom_point(size = 3, alpha = 0.85) +
    geom_text_repel(size = 3, max.overlaps = 20, show.legend = FALSE) +
    scale_color_manual(values = c("UP" = "#E57373", "DOWN" = "#64B5F6"),
                       name = "DA direction") +
    labs(title = "HOMER Motif: UP vs DOWN Peak Comparison",
         x = "% Target Sequences with Motif",
         y = bquote(-log[10](P-value))) +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(face = "bold"), legend.position = "right")
  ggsave(out_file, p, width = 10, height = 8, dpi = 150)
  message("  Comparison dotplot 저장: ", basename(out_file))
}

make_homer_barplot(all_known[["up"]],   "up",
                   file.path(output_dir, "motif_barplot_up.png"))
make_homer_barplot(all_known[["down"]], "down",
                   file.path(output_dir, "motif_barplot_down.png"))
make_homer_dotplot(all_known[["up"]], all_known[["down"]],
                   file.path(output_dir, "motif_comparison_dotplot.png"))

message("\nMotif analysis 완료. 출력: ", output_dir)
