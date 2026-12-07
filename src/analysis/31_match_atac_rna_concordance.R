#!/usr/bin/env Rscript
# 31_match_atac_rna_concordance.R
#
# 30_cluster_anchor_temporal_pattern.R이 만든 human ATAC 유전자 목록(Promoter & anchor에서
# UP)을, 같은 4개 조건의 human RNA-seq DE 결과(sibling RNA-Seq_DE_GO_analysis 프로젝트)와
# 유전자 심볼로 join해서 조건별 concordance를 매긴다.
#
#   concordant          : ATAC UP(유의) & RNA UP(유의)  — chromatin 변화가 실제 전사로 이어짐
#   discordant_atac_only: ATAC UP(유의) & RNA 비유의/미검출 — poised chromatin 등, 전사로는
#                          아직/끝내 이어지지 않음
#   discordant_opposite : ATAC UP(유의) & RNA DOWN(유의) — 방향 자체가 반대
#   rna_untested        : 해당 유전자가 RNA 쪽에 아예 없음(발현량 필터 등으로 빠짐)
#
# ATAC 쪽 UP 여부는 30번이 이미 만든 dir_{pair} 컬럼(UP/DOWN/NS)을 그대로 쓴다 —
# 이 스크립트가 새로 재계산하는 것은 RNA 쪽 값과 concordance 라벨뿐이다.
#
# 사용법: Rscript 31_match_atac_rna_concordance.R <cross_dataset_config.yaml>
#           <atac_gene_csv(30번 출력)> <rna_project_output_dir>
#   예) Rscript 31_match_atac_rna_concordance.R \
#         configs/cross_dataset_hiy-mouse-vs-human.yaml \
#         output/cross_species_hiy-mouse-vs-human/temporal_pattern_genes_human_Acute_1D_vs_Control_Promoter_up.csv \
#         /home/ngs/ngs-pipeline/RNA-Seq_DE_GO_analysis/output/2026-06-hiy-human-rna-qcpass-1

suppressPackageStartupMessages({
  library(yaml)
  library(ggplot2)
  library(dplyr)
})

`%||%` <- function(x, y) if (is.null(x)) y else x

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) {
  stop("Usage: Rscript 31_match_atac_rna_concordance.R <cross_dataset_config.yaml> <atac_gene_csv> <rna_project_output_dir>")
}
cross_cfg   <- yaml::read_yaml(args[1])
atac_csv    <- args[2]
rna_dir     <- args[3]

output_dir <- cross_cfg$output_dir %||% stop("[FATAL] output_dir not set in config.")
pairs <- cross_cfg$pairs
fdr_cutoff <- cross_cfg$fdr_cutoff %||% 0.05
thr <- -log10(fdr_cutoff)

if (!file.exists(atac_csv)) stop(sprintf("[FATAL] ATAC 유전자 CSV 없음: %s", atac_csv))
atac_df <- read.csv(atac_csv, check.names = FALSE, stringsAsFactors = FALSE)
message(sprintf("[31_match_atac_rna_concordance] ATAC 입력 유전자: %d개, RNA 프로젝트: %s", nrow(atac_df), rna_dir))

# ATAC pair 이름 -> RNA pair 디렉토리 이름 (..._vs_Control -> ..._vs_Cont)
rna_pair_dirname <- function(p) sub("_vs_Control$", "_vs_Cont", p)

read_csv_safe <- function(path) {
  if (!file.exists(path)) return(NULL)
  d <- tryCatch(read.csv(path, check.names = FALSE, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(d) || nrow(d) == 0) return(NULL)
  d
}

rna_gene_table <- function(rna_dir, rna_pair) {
  de_path <- file.path(rna_dir, "pairwise", rna_pair, "final_de_results.csv")
  d <- read_csv_safe(de_path)
  if (is.null(d)) return(NULL)
  colnames(d)[colnames(d) == ""] <- "row_id"
  if (!all(c("symbol", "padj", "log2FoldChange") %in% colnames(d))) return(NULL)
  d <- d[!is.na(d$padj) & !is.na(d$symbol) & d$symbol != "", ]
  d %>%
    dplyr::mutate(human_symbol = toupper(symbol)) %>%
    dplyr::group_by(human_symbol) %>%
    dplyr::slice_min(padj, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    dplyr::transmute(
      human_symbol, rna_padj = padj, rna_log2FC = log2FoldChange,
      rna_signed = ifelse(log2FoldChange > 0, 1, -1) * -log10(pmax(padj, 1e-300))
    )
}

call_direction <- function(v) dplyr::case_when(v >= thr ~ "UP", v <= -thr ~ "DOWN", TRUE ~ "NS")

classify_concordance <- function(atac_dir, rna_signed, rna_tested) {
  if (atac_dir != "UP") return(NA_character_)          # ATAC 자체가 UP이 아닌 조건은 판정 대상 아님
  if (!rna_tested) return("rna_untested")
  rd <- call_direction(rna_signed)
  dplyr::case_when(
    rd == "UP"   ~ "concordant",
    rd == "DOWN" ~ "discordant_opposite",
    TRUE         ~ "discordant_atac_only"
  )
}

result <- atac_df
for (pr in pairs) {
  rna_pr <- rna_pair_dirname(pr)
  message(sprintf("  RNA 로딩: %s -> %s", pr, rna_pr))
  rtab <- rna_gene_table(rna_dir, rna_pr)
  atac_dir_col <- paste0("dir_", pr)
  if (!(atac_dir_col %in% colnames(result))) {
    stop(sprintf("[FATAL] ATAC CSV에 %s 컬럼이 없습니다 — 30번 스크립트 출력이 맞는지 확인하세요.", atac_dir_col))
  }
  rna_signed_col <- rep(0, nrow(result))
  rna_tested_col <- rep(FALSE, nrow(result))
  if (!is.null(rtab)) {
    idx <- match(result$human_symbol, rtab$human_symbol)
    found <- !is.na(idx)
    rna_signed_col[found] <- rtab$rna_signed[idx[found]]
    rna_tested_col[found] <- TRUE
  }
  result[[paste0("rna_signed_", pr)]] <- rna_signed_col
  result[[paste0("rna_tested_", pr)]] <- rna_tested_col
  result[[paste0("concordance_", pr)]] <- mapply(classify_concordance, result[[atac_dir_col]], rna_signed_col, rna_tested_col)
}

# --- anchor 조건(pairs[1] = Acute_1D) 기준 요약 ---
anchor_pair <- pairs[1]
anchor_conc_col <- paste0("concordance_", anchor_pair)
summary_anchor <- as.data.frame(table(concordance_class = result[[anchor_conc_col]]), stringsAsFactors = FALSE)
colnames(summary_anchor) <- c("concordance_class", "n_genes")
summary_anchor <- summary_anchor[order(-summary_anchor$n_genes), ]
message(sprintf("[31_match_atac_rna_concordance] anchor(%s) 기준 concordance 분포:", anchor_pair))
print(summary_anchor)

# --- pattern_class(30번 결과) x anchor concordance 교차표 ---
cross_tbl <- NULL
if ("pattern_class" %in% colnames(result)) {
  cross_tbl <- as.data.frame(table(pattern_class = result$pattern_class,
                                    concordance_class = result[[anchor_conc_col]]),
                              stringsAsFactors = FALSE)
  colnames(cross_tbl) <- c("pattern_class", "concordance_class", "n_genes")
  cross_tbl <- cross_tbl[cross_tbl$n_genes > 0, ]
}

base_name <- sub("\\.csv$", "", basename(atac_csv))
out_csv <- file.path(output_dir, sprintf("%s_rna_concordance.csv", base_name))
write.csv(result, out_csv, row.names = FALSE)
summary_csv <- file.path(output_dir, sprintf("%s_rna_concordance_summary.csv", base_name))
write.csv(summary_anchor, summary_csv, row.names = FALSE)
if (!is.null(cross_tbl)) {
  cross_csv <- file.path(output_dir, sprintf("%s_rna_concordance_by_pattern.csv", base_name))
  write.csv(cross_tbl, cross_csv, row.names = FALSE)
}
message(sprintf("[31_match_atac_rna_concordance] 전체 결과: %s", out_csv))
message(sprintf("[31_match_atac_rna_concordance] anchor 요약: %s", summary_csv))

# --- 시각화: pattern_class x anchor concordance stacked bar ---
if (!is.null(cross_tbl)) {
  conc_levels <- c("concordant", "discordant_atac_only", "discordant_opposite", "rna_untested")
  cross_tbl$concordance_class <- factor(cross_tbl$concordance_class, levels = conc_levels)
  conc_colors <- c(concordant = "#2E8B57", discordant_atac_only = "#BDBDBD",
                    discordant_opposite = "#D62728", rna_untested = "#F0E442")
  p <- ggplot(cross_tbl, aes(x = pattern_class, y = n_genes, fill = concordance_class)) +
    geom_col(position = "fill") +
    scale_fill_manual(values = conc_colors, name = "ATAC-RNA\nconcordance") +
    scale_y_continuous(labels = scales::percent) +
    labs(x = NULL, y = "Proportion",
         title = sprintf("ATAC(Promoter,UP) vs Human RNA Concordance at anchor=%s", anchor_pair),
         subtitle = "30번 패턴 클래스별 anchor 조건에서의 RNA 일치 여부") +
    theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1), plot.title = element_text(face = "bold"))
  bar_png <- file.path(output_dir, sprintf("%s_rna_concordance_by_pattern.png", base_name))
  ggsave(bar_png, plot = p, width = 8.5, height = 5.5, bg = "white")
  message(sprintf("[31_match_atac_rna_concordance] bar plot 저장: %s", bar_png))
}

# --- provenance ---
prov_rows <- data.frame(
  Item = c("ATAC 유전자 목록", sprintf("RNA DE (%s)", pairs)),
  `Source File` = c(atac_csv, file.path(rna_dir, "pairwise", rna_pair_dirname(pairs), "final_de_results.csv")),
  Processing = c(
    "30_cluster_anchor_temporal_pattern.R 출력 그대로 사용(추가 가공 없음)",
    rep("symbol 기준 그룹화, 유전자당 최소 padj row 대표값 -> signed -log10(padj); human_symbol(uppercase)로 ATAC과 join", length(pairs))
  ),
  check.names = FALSE, stringsAsFactors = FALSE
)
write.csv(prov_rows, file.path(output_dir, sprintf("%s_rna_concordance_provenance.csv", base_name)), row.names = FALSE)

message("\n[31_match_atac_rna_concordance] Done.")
