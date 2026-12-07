#!/usr/bin/env Rscript
# 01a_run_omnibus_da_test.R
# Omnibus (ANOVA-like) test — DESeq2 LRT(reduced=~1 or 배치 변수만 남긴 모델)로
# group_variable 전체에 걸쳐 어느 하나라도 유의하게 다른 peak를 찾는다.
# RNA-Seq_DE_GO_analysis/src/analysis/01a_run_omnibus_test.R 패턴 계승
# (docs/plan_masigpro_degpatterns_upgrade.md §3A)
#
# pairwise Wald test(01_run_pairwise_da.R)의 "어느 한 시점/조건과의 비교에서
# 독립적으로 유의"라는 1차 필터를 거치지 않고, 전체 그룹 간 차이를 한 번에
# 검정한다 — degPatterns 등 다운스트림 패턴 클러스터링이 "이중 유의성 희석"
# 문제(§0-(1))를 피하려면 이 omnibus 결과로 먼저 유의 peak를 추려야 한다.
#
# Usage:
#   Rscript src/analysis/01a_run_omnibus_da_test.R <config> <output_csv_path>

suppressPackageStartupMessages({
  library(yaml)
  library(DESeq2)
  library(dplyr)
  library(tibble)
})

source("src/utils/load_data.R")

`%||%` <- function(a, b) if (!is.null(a)) a else b

# ── Arguments ──────────────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript 01a_run_omnibus_da_test.R <config> <output_csv_path>")
}
config_file      <- args[1]
output_csv_path  <- args[2]

config <- yaml::read_yaml(config_file)
dir.create(dirname(output_csv_path), recursive = TRUE, showWarnings = FALSE)

message("\n=== Omnibus DA Test (DESeq2 LRT) ===\n")

# ── Load data (전체 샘플, pairwise처럼 compare/base로 서브셋하지 않음) ──
metadata  <- load_metadata(config$metadata_path)
data_list <- load_featurecounts(config$count_matrix_path, metadata)
# load_featurecounts()는 metadata와 겹치는 컬럼만 남기지만 순서는 보장하지 않으므로
# (intersect()가 count_matrix 쪽 순서를 따름) DESeqDataSetFromMatrix가 요구하는
# "colData rownames == countData colnames" 정확한 순서를 metadata 기준으로 강제한다
# (01_run_pairwise_da.R이 compare/base 서브셋에서 쓰는 것과 동일한 기법).
count_matrix <- data_list$count_matrix[, rownames(metadata), drop = FALSE]

group_var <- config$da_analysis$group_variable
metadata[[group_var]] <- as.factor(metadata[[group_var]])

message(sprintf("Loaded %d peaks × %d samples, group '%s' levels: %s",
                nrow(count_matrix), ncol(count_matrix), group_var,
                paste(levels(metadata[[group_var]]), collapse = ", ")))

# ── Peak filtering (01_run_pairwise_da.R과 동일 기준) ────────────
min_count    <- config$da_analysis$min_peak_count %||% 10
min_sample_n <- config$da_analysis$min_sample_n   %||% 2

keep_peaks <- rowSums(count_matrix >= min_count) >= min_sample_n
count_matrix <- count_matrix[keep_peaks, , drop = FALSE]
message(sprintf("Peak 필터링: %d / %d 통과 (min count=%d, min samples=%d)",
                sum(keep_peaks), length(keep_peaks), min_count, min_sample_n))

# ── DESeq2 LRT: full formula vs reduced(group_var 제거) formula ──
design_formula <- as.formula(
  config$da_analysis$design_formula %||% paste("~", group_var)
)
design_str  <- as.character(design_formula)[2]
reduced_str <- gsub(paste0("\\+?\\s*", group_var, "\\s*\\+?"), "", design_str)
reduced_str <- gsub("^\\s*\\+\\s*|\\s*\\+\\s*$", "", reduced_str)
reduced_formula <- if (reduced_str == "") as.formula("~ 1") else as.formula(paste("~", reduced_str))

message(sprintf("Full formula: %s", deparse(design_formula)))
message(sprintf("Reduced formula: %s", deparse(reduced_formula)))

dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData   = metadata,
  design    = design_formula
)
dds <- DESeq(dds, test = "LRT", reduced = reduced_formula, quiet = FALSE)

res <- results(dds)
res_df <- as.data.frame(res[order(res$padj), ]) %>%
  tibble::rownames_to_column("peak_id")

write.csv(res_df, output_csv_path, row.names = FALSE)
message(sprintf("\nOmnibus test 결과 저장: %s (%d peaks, %d 유의 padj<0.05)",
                output_csv_path, nrow(res_df), sum(res_df$padj < 0.05, na.rm = TRUE)))
