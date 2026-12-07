#!/usr/bin/env Rscript
# 47_prepare_mouse_atac_go_cross_comparison_bundle.R
#
# go_cross_comparison_bundle_contract.md가 요청한 Mouse-ATAC 산출물을 준비한다.
# 13_run_cross_condition_comparison.R이 이미 만들어둔
# output/2025-ljh-hiy-mouse-atac/cross_condition/cross_condition_plot_data_{BP,KEGG}.csv
# 를 재사용 — 새로 계산하지 않는다(계약서가 우려한 "Acute_3D/Chronic_24H GO 없음"은
# 실제로는 없는 문제: 두 조건 다 GO/KEGG enrichment는 이미 실행됐고 유의 term이 0개로
# 나온 것뿐 — go_enrichment_total_BP.csv가 헤더만 있음으로 확인함).
#
# 계약서 스키마와 컬럼명이 이미 완전히 일치(검증: 중복 없음/부호 일치/전부 FDR<=0.05/
# KEGG는 mmu 접두사)하므로, Condition 값만 계약서가 지정한 Mouse-RNA 관례로
# 재라벨링해서 지정된 번들 경로에 저장한다. 계약서 §2에 따라 이 두 CSV만 필요(
# metadata.yaml 등 불요).
#
# 사용법: Rscript 47_prepare_mouse_atac_go_cross_comparison_bundle.R

suppressPackageStartupMessages(library(dplyr))

src_dir <- "output/2025-ljh-hiy-mouse-atac/cross_condition"
dest_root <- "raw_data/2025-ljh-hiy-mouse-atac/go-cross-comparison"

condition_map <- c(
  "Acute_1D_vs_Control" = "D1_vs_Control",
  "Acute_3D_vs_Control" = "D3_vs_Control",
  "Chronic_24H_vs_Control" = "24h_vs_Control",
  "Chronic_48H_vs_Control" = "48h_vs_Control"
)

prepare_one <- function(ont, bundle_suffix) {
  src <- file.path(src_dir, sprintf("cross_condition_plot_data_%s.csv", ont))
  d <- read.csv(src, check.names = FALSE, stringsAsFactors = FALSE)
  message(sprintf("[47] %s: %d rows 로드 (%s)", ont, nrow(d), src))

  unmapped <- setdiff(unique(d$Condition), names(condition_map))
  if (length(unmapped) > 0) stop(sprintf("[FATAL] 매핑 안 된 Condition 값: %s", paste(unmapped, collapse = ", ")))
  d$Condition <- condition_map[d$Condition]

  # ── 계약서 §3a 재검증 ──
  stopifnot(
    "중복 (GO ID, Condition)" = !any(duplicated(d[, c("GO ID", "Condition")])),
    "Adjusted P-value 전부 <= 0.05" = all(d[["Adjusted P-value"]] <= 0.05),
    "부호 일치" = all(sign(d[["Signed -log10(FDR)"]]) == ifelse(d$Direction == "UP", 1, -1))
  )
  formula_ok <- all(abs(abs(d[["Signed -log10(FDR)"]]) - (-log10(d[["Adjusted P-value"]]))) < 1e-6)
  stopifnot("Signed -log10(FDR) 공식 일치" = formula_ok)
  if (ont == "KEGG") stopifnot("KEGG ID mmu 접두사" = all(startsWith(d[["GO ID"]], "mmu")))

  out_dir <- file.path(dest_root, sprintf("cross_condition_heatmap_semantic-%s", bundle_suffix), "inputs")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_csv <- file.path(out_dir, "data.csv")
  write.csv(d, out_csv, row.names = FALSE)
  message(sprintf("[47] 저장: %s (%d rows, Condition: %s)", out_csv, nrow(d), paste(unique(d$Condition), collapse = ", ")))
  d
}

bp_d   <- prepare_one("BP", "bp")
kegg_d <- prepare_one("KEGG", "kegg")

message("\n[47_prepare_mouse_atac_go_cross_comparison_bundle] Done. 모든 §3a 자체 검증 통과.")
