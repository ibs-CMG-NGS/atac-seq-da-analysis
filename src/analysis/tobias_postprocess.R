#!/usr/bin/env Rscript
# tobias_postprocess.R
# TOBIAS BINDetect 결과 후처리 — Excel 요약 + 시각화 생성
# rule tobias_bindetect의 TOBIAS BINDetect CLI 실행 직후 자동 호출됨
#
# 처리 내용:
#   bindetect_results.txt 파싱 (동적 컬럼명 자동 감지)
#   → tobias_summary.xlsx (BINDetect_All / BINDetect_Sig / Activated_TFs / Repressed_TFs)
#   → bindetect_scatter.png (cond1 vs cond2 footprint score)
#   → bindetect_volcano.png (footprint_change vs -log10(pvalue))
#
# Usage:
#   Rscript src/analysis/tobias_postprocess.R <config> <compare> <base> <output_dir>

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
  library(tibble)
  library(openxlsx)
  library(ggplot2)
  library(ggrepel)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop("Usage: Rscript tobias_postprocess.R <config> <compare> <base> <output_dir>")
}
config_file   <- args[1]
compare_group <- args[2]
base_group    <- args[3]
output_dir    <- args[4]

config <- yaml::read_yaml(config_file)

tobias_cfg    <- config$tobias %||% list()
pvalue_cutoff <- tobias_cfg$pvalue_cutoff %||% 0.05
change_cutoff <- tobias_cfg$change_cutoff %||% 0.0    # |change| 최소값 (0 = 제한 없음)

pair_name <- sprintf("%s_vs_%s", compare_group, base_group)
message("\n=== TOBIAS BINDetect 후처리 ===")
message(sprintf("Comparison: %s vs %s", compare_group, base_group))

# ── BINDetect 결과 로딩 ────────────────────────────────────────
bindetect_file <- file.path(output_dir, "bindetect_results.txt")
if (!file.exists(bindetect_file)) {
  stop("bindetect_results.txt 파일이 없습니다: ", bindetect_file,
       "\nTOBIAS BINDetect가 정상적으로 완료되었는지 확인하세요.")
}

df_raw <- tryCatch(
  read.table(bindetect_file, header = TRUE, sep = "\t",
             check.names = FALSE, stringsAsFactors = FALSE),
  error = function(e) stop("bindetect_results.txt 파싱 실패: ", e$message)
)
message(sprintf("BINDetect 결과 로드: %d TFs", nrow(df_raw)))
cn <- colnames(df_raw)

# ── 동적 컬럼명 감지 ──────────────────────────────────────────
# TOBIAS 출력 컬럼 형식: {cond1}_mean_score, {cond1}_bound, {cond1}_{cond2}_change 등
detect_col <- function(pattern) {
  hits <- grep(pattern, cn, perl = TRUE, value = TRUE)
  if (length(hits) == 0) {
    warning(sprintf("컬럼 감지 실패 (pattern: '%s')\n  사용 가능한 컬럼: %s",
                    pattern, paste(cn, collapse = ", ")))
    return(NULL)
  }
  hits[1]
}

cond1_score_col <- detect_col(sprintf("^%s_mean_score$", compare_group))
cond1_bound_col <- detect_col(sprintf("^%s_bound$",      compare_group))
cond2_score_col <- detect_col(sprintf("^%s_mean_score$", base_group))
cond2_bound_col <- detect_col(sprintf("^%s_bound$",      base_group))
change_col      <- detect_col(sprintf("^%s_%s_change$",  compare_group, base_group))
pvalue_col      <- detect_col(sprintf("^%s_%s_pvalue$",  compare_group, base_group))
name_col        <- if ("name" %in% cn) "name" else
                   if ("motif_name" %in% cn) "motif_name" else cn[2]

# 필수 컬럼 검증
req_cols <- list(cond1_score = cond1_score_col, cond2_score = cond2_score_col,
                 change = change_col, pvalue = pvalue_col)
missing  <- names(which(sapply(req_cols, is.null)))
if (length(missing) > 0) {
  stop(sprintf(
    "필수 컬럼을 찾을 수 없습니다: %s\n",
    "compare='%s', base='%s' 기준으로 컬럼명이 생성됩니다.\n",
    "실제 컬럼: %s",
    paste(missing, collapse = ", "), compare_group, base_group,
    paste(cn, collapse = ", ")
  ))
}

# ── 파생 컬럼 추가 ────────────────────────────────────────────
df <- df_raw %>%
  mutate(
    .change  = suppressWarnings(as.numeric(.data[[change_col]])),
    .pvalue  = suppressWarnings(as.numeric(.data[[pvalue_col]])),
    is_sig   = !is.na(.pvalue) & .pvalue < pvalue_cutoff &
               !is.na(.change) & abs(.change) >= change_cutoff,
    direction = case_when(
      is_sig & .change > 0 ~ "Activated",
      is_sig & .change < 0 ~ "Repressed",
      TRUE                  ~ "NS"
    )
  )

n_sig       <- sum(df$is_sig)
n_activated <- sum(df$direction == "Activated")
n_repressed <- sum(df$direction == "Repressed")
message(sprintf("유의한 TF: %d 개 (Activated: %d, Repressed: %d, pvalue < %.2f)",
                n_sig, n_activated, n_repressed, pvalue_cutoff))

# 시각화용 data.frame (원본 컬럼 + 파생 컬럼)
vis_df <- df %>% transmute(
  motif_name       = as.character(.data[[name_col]]),
  cond1_score      = suppressWarnings(as.numeric(.data[[cond1_score_col]])),
  cond2_score      = suppressWarnings(as.numeric(.data[[cond2_score_col]])),
  cond1_bound      = if (!is.null(cond1_bound_col)) suppressWarnings(as.numeric(.data[[cond1_bound_col]])) else NA_real_,
  cond2_bound      = if (!is.null(cond2_bound_col)) suppressWarnings(as.numeric(.data[[cond2_bound_col]])) else NA_real_,
  footprint_change = .change,
  footprint_pvalue = .pvalue,
  is_sig, direction
)

# ── Excel 요약 ─────────────────────────────────────────────────
message("\n=== Excel 요약 생성 ===")

# 내보낼 때는 원본 컬럼명(동적) 보존 + direction 추가
export_base <- df %>%
  select(-starts_with(".")) %>%
  mutate(!!paste0(compare_group, "_vs_", base_group, "_direction") := direction) %>%
  select(-is_sig, -direction)

wb <- createWorkbook()

# BINDetect_All: 전체, |change| 내림차순
addWorksheet(wb, "BINDetect_All")
writeData(wb, "BINDetect_All",
          export_base[order(-abs(df[[".change"]])), ])

# BINDetect_Sig: 유의한 TF만, |change| 내림차순
sig_idx <- which(df$is_sig)
if (length(sig_idx) > 0) {
  addWorksheet(wb, "BINDetect_Sig")
  writeData(wb, "BINDetect_Sig",
            export_base[sig_idx[order(-abs(df$.change[sig_idx]))], ])
} else {
  addWorksheet(wb, "BINDetect_Sig")
  writeData(wb, "BINDetect_Sig",
            data.frame(note = sprintf("유의한 TF 없음 (pvalue < %.2f)", pvalue_cutoff)))
}

# Activated_TFs: compare에서 더 결합 (change > 0)
act_idx <- which(df$direction == "Activated")
addWorksheet(wb, "Activated_TFs")
if (length(act_idx) > 0) {
  writeData(wb, "Activated_TFs",
            export_base[act_idx[order(-df$.change[act_idx])], ])
} else {
  writeData(wb, "Activated_TFs",
            data.frame(note = sprintf("Activated TF 없음 (%s에서 더 결합)", compare_group)))
}

# Repressed_TFs: base에서 더 결합 (change < 0)
rep_idx <- which(df$direction == "Repressed")
addWorksheet(wb, "Repressed_TFs")
if (length(rep_idx) > 0) {
  writeData(wb, "Repressed_TFs",
            export_base[rep_idx[order(df$.change[rep_idx])], ])
} else {
  writeData(wb, "Repressed_TFs",
            data.frame(note = sprintf("Repressed TF 없음 (%s에서 더 결합)", base_group)))
}

excel_path <- file.path(output_dir, "tobias_summary.xlsx")
saveWorkbook(wb, excel_path, overwrite = TRUE)
message("Excel 저장: ", excel_path)

# ── 시각화 ─────────────────────────────────────────────────────
message("\n=== 시각화 생성 ===")

dir_colors <- c("Activated" = "#E57373", "Repressed" = "#64B5F6", "NS" = "grey75")
dir_sizes  <- c("Activated" = 2.0,       "Repressed" = 2.0,       "NS" = 1.2)
subtitle_text <- sprintf(
  "Activated: %d  |  Repressed: %d  |  Total sig: %d  (p < %.2f)",
  n_activated, n_repressed, n_sig, pvalue_cutoff
)

# 라벨: 유의한 TF 상위 20개 (|change| 기준)
label_df <- vis_df %>%
  filter(is_sig) %>%
  arrange(desc(abs(footprint_change))) %>%
  slice_head(n = 20)

# 1. Scatter plot: cond1 score vs cond2 score
plot_s <- vis_df %>% filter(!is.na(cond1_score), !is.na(cond2_score))
if (nrow(plot_s) > 0) {
  score_lim <- range(c(plot_s$cond1_score, plot_s$cond2_score), na.rm = TRUE)
  pad       <- diff(score_lim) * 0.05
  score_lim <- score_lim + c(-pad, pad)

  p_scatter <- ggplot(plot_s,
                      aes(x = cond1_score, y = cond2_score, color = direction)) +
    geom_abline(slope = 1, intercept = 0,
                linetype = "dashed", color = "grey40", alpha = 0.6) +
    geom_point(aes(size = direction), alpha = 0.65) +
    geom_text_repel(data = label_df,
                    aes(x = cond1_score, y = cond2_score, label = motif_name),
                    size = 2.8, max.overlaps = 20, show.legend = FALSE,
                    segment.alpha = 0.5) +
    scale_color_manual(values = dir_colors,
                       name   = sprintf("TF binding\n(p < %.2f)", pvalue_cutoff)) +
    scale_size_manual(values = dir_sizes, guide = "none") +
    coord_fixed(xlim = score_lim, ylim = score_lim) +
    labs(title    = sprintf("TOBIAS BINDetect: %s", pair_name),
         subtitle = subtitle_text,
         x        = sprintf("%s mean footprint score", compare_group),
         y        = sprintf("%s mean footprint score", base_group)) +
    theme_bw(base_size = 11) +
    theme(plot.title    = element_text(face = "bold"),
          plot.subtitle = element_text(size = 9, color = "grey40"),
          legend.position = "right")
  ggsave(file.path(output_dir, "bindetect_scatter.png"),
         p_scatter, width = 8, height = 7, dpi = 150)
  message("  bindetect_scatter.png 저장")
}

# 2. Volcano plot: footprint_change vs -log10(pvalue)
plot_v <- vis_df %>% filter(!is.na(footprint_pvalue), !is.na(footprint_change))
if (nrow(plot_v) > 0) {
  p_volcano <- ggplot(plot_v,
                      aes(x = footprint_change,
                          y = -log10(pmax(footprint_pvalue, 1e-300)),
                          color = direction)) +
    geom_vline(xintercept = 0,
               linetype = "dashed", color = "grey50", alpha = 0.5) +
    geom_hline(yintercept = -log10(pvalue_cutoff),
               linetype = "dashed", color = "red3",   alpha = 0.4) +
    geom_point(aes(size = direction), alpha = 0.65) +
    geom_text_repel(data = label_df,
                    aes(x = footprint_change,
                        y = -log10(pmax(footprint_pvalue, 1e-300)),
                        label = motif_name),
                    size = 2.8, max.overlaps = 20, show.legend = FALSE,
                    segment.alpha = 0.5) +
    scale_color_manual(values = dir_colors,
                       name   = sprintf("TF binding\n(p < %.2f)", pvalue_cutoff)) +
    scale_size_manual(values = dir_sizes, guide = "none") +
    labs(title    = sprintf("TOBIAS BINDetect Volcano: %s", pair_name),
         subtitle = subtitle_text,
         x        = sprintf("Footprint change (%s − %s)", compare_group, base_group),
         y        = bquote(-log[10](p-value))) +
    theme_bw(base_size = 11) +
    theme(plot.title    = element_text(face = "bold"),
          plot.subtitle = element_text(size = 9, color = "grey40"),
          legend.position = "right")
  ggsave(file.path(output_dir, "bindetect_volcano.png"),
         p_volcano, width = 8, height = 7, dpi = 150)
  message("  bindetect_volcano.png 저장")
}

message(sprintf("\nTOBIAS 후처리 완료. 출력: %s", output_dir))
