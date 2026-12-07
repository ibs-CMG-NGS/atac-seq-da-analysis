#!/usr/bin/env Rscript
# 44_tier_final_target_genes.R
#
# 43번까지의 4중 증거층(mouse 반전/human 지속성/concordant/motif 개별확인/GO 멤버십)을
# 종합해 322개 최종 후보(전부 mouse 반전 ∩ human concordant)를 tier로 나눈다.
# tier 1(persistent_up)이 human 축에 너무 엄격해 mouse 쪽 증거가 더 강한 후보를
# 놓친다는 점(사용자 확인 2026-09-02)을 반영해, 서로 다른 근거로 4개 tier를 정의한다
# (배타적 — 상위 tier에 속하면 하위 tier에서 제외):
#   Tier 1: mouse 반전 + human persistent_up + concordant, 전부 만족(가장 깔끔한 다중근거)
#   Tier 2: mouse_reversal_persistence == 4(mouse 4개 조건 전부 반전, 최대 종간 증거)
#   Tier 3: n_headline_motifs_present >= 5(15개 headline motif 중 5개 이상, 강한 개별
#           서열 확인 — 43번)
#   Tier 4: 유의 GO term의 실제 멤버(pattern_class 또는 gene-level 교차, 42번) — 기능적
#           해석 가능한 후보
#   Tier 0: 위 어디에도 안 걸림(그래도 mouse 반전 ∩ concordant는 만족하는 baseline)
#
# 사용법: Rscript 44_tier_final_target_genes.R <cross_dataset_config.yaml>

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("Usage: Rscript 44_tier_final_target_genes.R <cross_dataset_config.yaml>")
cross_cfg <- yaml::read_yaml(args[1])
output_dir <- cross_cfg$output_dir %||% stop("[FATAL] output_dir not set.")

in_csv <- file.path(output_dir, "final_target_gene_table_with_motif.csv")
tbl <- read.csv(in_csv, check.names = FALSE, stringsAsFactors = FALSE)
message(sprintf("[44] 입력: %d개 후보", nrow(tbl)))

has_go <- function(row_pat, row_cross) {
  (!is.na(row_pat) & row_pat != "NA") | (!is.na(row_cross) & row_cross != "NA")
}

tbl$tier <- 0L
tbl$tier[tbl$mouse_reversal_persistence == 4] <- 2L
tbl$tier[tbl$n_headline_motifs_present >= 5 & tbl$tier == 0L] <- 3L
tbl$tier[has_go(tbl$pattern_class_GO_terms, tbl$cross_GO_terms) & tbl$tier == 0L] <- 4L
tbl$tier[tbl$is_top_tier] <- 1L  # 가장 마지막에 덮어써서 tier1이 최우선

tier_label <- c(`1` = "Tier1: mouse반전+human지속성+concordant(전부)",
                 `2` = "Tier2: mouse 4/4 반전(최대 종간 증거)",
                 `3` = "Tier3: headline motif>=5(강한 개별 확인)",
                 `4` = "Tier4: 유의 GO term 실제 멤버",
                 `0` = "Tier0: baseline(mouse반전 ∩ concordant만)")
tbl$tier_label <- tier_label[as.character(tbl$tier)]

message("\n[44] Tier별 유전자 수:")
print(table(tbl$tier_label))

tbl <- tbl[order(tbl$tier, -tbl$mouse_reversal_persistence, -tbl$n_headline_motifs_present), ]

out_csv <- file.path(output_dir, "final_target_gene_table_tiered.csv")
write.csv(tbl, out_csv, row.names = FALSE)
message(sprintf("\n[44] tier 부여된 최종 테이블 저장: %s", out_csv))

message("\n[44] Tier 2 예시(상위 8개, mouse 4/4 반전):")
print(tbl[tbl$tier == 2, c("human_symbol", "pattern_class", "n_headline_motifs_present")][1:min(8, sum(tbl$tier==2)), ])

message("\n[44] Tier 3 예시(상위 8개, headline motif>=5):")
t3 <- tbl[tbl$tier == 3, ]
print(t3[order(-t3$n_headline_motifs_present), c("human_symbol", "pattern_class", "mouse_reversal_persistence", "n_headline_motifs_present")][1:min(8, nrow(t3)), ])

message("\n[44] Tier 4 예시(상위 8개, GO 멤버십):")
t4 <- tbl[tbl$tier == 4, ]
print(t4[, c("human_symbol", "pattern_class", "pattern_class_GO_terms")][1:min(8, nrow(t4)), ])

# ── provenance ──
prov_df <- data.frame(
  Item = "tier 부여",
  `Source File` = in_csv,
  Processing = "mouse_reversal_persistence==4 -> Tier2; n_headline_motifs_present>=5(Tier1/2 제외) -> Tier3; pattern_class_GO_terms 또는 cross_GO_terms not NA(Tier1-3 제외) -> Tier4; is_top_tier(42번) -> Tier1(최우선 덮어씀); 나머지 -> Tier0",
  check.names = FALSE, stringsAsFactors = FALSE
)
write.csv(prov_df, file.path(output_dir, "final_target_gene_table_tiered_provenance.csv"), row.names = FALSE)

message("\n[44_tier_final_target_genes] Done.")
