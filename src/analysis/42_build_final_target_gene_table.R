#!/usr/bin/env Rscript
# 42_build_final_target_gene_table.R
#
# 지금까지의 population-level 발견(패턴 클래스/concordance/GO/motif)을 gene-level 최종
# 후보 테이블로 좁힌다. 사용자 확인(2026-09-02)한 순차 필터:
#   1) 29번 mouse 반전 후보(target_candidates_reversal, 1505개) — 이 조사의 원래 질문
#      ("종간에 반대로 가는 유전자")에 답하는 유일한 리스트
#   2) human에서 실제 전사로 이어지는지(concordant, 31번)로 좁힘 — "확실히 기능하는"
#      후보만 남김
#   3) 그 유전자가 어떤 유의 GO term의 실제 멤버인지 부착(36/38번 geneID 컬럼에서 직접
#      검색) — "어딘가 apoptosis가 유의하다"가 아니라 "이 유전자가 그 term의 멤버다"
#   persistent_up ∩ concordant는 별도 top-tier로 표시(mouse 반전 + human 지속 열림 +
#   실제 전사, 3중 증거를 모두 만족하는 최상위 후보).
#
# motif 개별 확인(peak 하나하나에 실제 motif가 있는지)은 이 스크립트 범위 밖 — 필요시
# 후속 스크립트.
#
# 사용법: Rscript 42_build_final_target_gene_table.R <cross_dataset_config.yaml>

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("Usage: Rscript 42_build_final_target_gene_table.R <cross_dataset_config.yaml>")
cross_cfg <- yaml::read_yaml(args[1])
output_dir <- cross_cfg$output_dir %||% stop("[FATAL] output_dir not set.")
go_dir <- file.path(output_dir, "pattern_class_go")

anchor_key <- "human_Acute_1D_vs_Control"
rev_csv  <- file.path(output_dir, sprintf("target_candidates_reversal_%s.csv", anchor_key))
conc_csv <- file.path(output_dir, "temporal_pattern_genes_human_Acute_1D_vs_Control_Promoter_up_rna_concordance.csv")

rev  <- read.csv(rev_csv, check.names = FALSE, stringsAsFactors = FALSE)
conc <- read.csv(conc_csv, check.names = FALSE, stringsAsFactors = FALSE)
message(sprintf("[42] mouse 반전 후보: %d개, human 전체 anchor 유전자: %d개", nrow(rev), nrow(conc)))

pval_cut <- 0.05
qval_cut <- 0.25
pattern_order <- c("acute1d_only", "acute_track_only", "intermittent_chronic_reopening",
                    "delayed_chronic_onset", "persistent_up")
cross_classes <- c("acute1d_only", "intermittent_chronic_reopening", "delayed_chronic_onset")
cross_conc    <- c("concordant", "discordant_atac_only")

# ── 1) mouse 반전 후보 ∩ human anchor 전체 ──
merged <- dplyr::inner_join(
  rev[, c("human_symbol", "mouse_reversal_persistence", "anchor_signed", "anchor_feature")],
  conc[, c("human_symbol", "pattern_class", "concordance_Acute_1D_vs_Control", "rna_signed_Acute_1D_vs_Control")],
  by = "human_symbol"
)
message(sprintf("[42] mouse 반전 후보 중 human anchor(Promoter&UP) population에 있는 유전자: %d개", nrow(merged)))

# ── 2) human에서 실제 전사로 이어지는지(concordant)로 좁힘 ──
candidates <- merged[merged$concordance_Acute_1D_vs_Control == "concordant", ]
candidates$is_persistent_up <- candidates$pattern_class == "persistent_up"
candidates$is_top_tier <- candidates$is_persistent_up  # concordant는 이미 필터링됨
message(sprintf("[42] 그중 RNA-concordant(실제 전사): %d개 (top-tier persistent_up∩concordant: %d개)",
                 nrow(candidates), sum(candidates$is_top_tier)))

# ── 3) 어떤 유의 GO term의 실제 멤버인지 부착 ──
load_sig_go <- function(path) {
  if (!file.exists(path)) return(NULL)
  d <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  d[!is.na(d$p.adjust) & d$p.adjust <= pval_cut & !is.na(d$qvalue) & d$qvalue <= qval_cut, ]
}

pattern_go <- setNames(lapply(pattern_order, function(pc) load_sig_go(file.path(go_dir, sprintf("pattern_class_%s_BP.csv", pc)))), pattern_order)

combo_order <- unlist(lapply(cross_classes, function(pc) paste0(pc, "_x_", cross_conc)))
cross_go <- setNames(lapply(combo_order, function(lbl) load_sig_go(file.path(go_dir, sprintf("cross_%s_BP.csv", lbl)))), combo_order)

find_terms <- function(gene_symbol, go_df, top_n = 3) {
  if (is.null(go_df) || nrow(go_df) == 0) return(NA_character_)
  hit <- go_df[vapply(go_df$geneID, function(gs) gene_symbol %in% strsplit(gs, "/")[[1]], logical(1)), ]
  if (nrow(hit) == 0) return(NA_character_)
  hit <- hit[order(hit$p.adjust), ]
  paste(utils::head(hit$Description, top_n), collapse = "; ")
}

message("[42] GO term 멤버십 검색 중 (유전자당 pattern_class GO + gene-level cross GO)...")
candidates$pattern_class_GO_terms <- mapply(function(g, pc) find_terms(g, pattern_go[[pc]]), candidates$human_symbol, candidates$pattern_class)

candidates$cross_combo <- ifelse(candidates$pattern_class %in% cross_classes,
                                  paste0(candidates$pattern_class, "_x_concordant"), NA_character_)
candidates$cross_GO_terms <- mapply(function(g, combo) {
  if (is.na(combo) || !(combo %in% names(cross_go))) return(NA_character_)
  find_terms(g, cross_go[[combo]])
}, candidates$human_symbol, candidates$cross_combo)

candidates <- candidates[order(-candidates$is_top_tier, -candidates$mouse_reversal_persistence, -candidates$anchor_signed), ]

out_cols <- c("human_symbol", "is_top_tier", "is_persistent_up", "pattern_class",
              "mouse_reversal_persistence", "anchor_signed", "anchor_feature",
              "rna_signed_Acute_1D_vs_Control", "pattern_class_GO_terms", "cross_GO_terms")
final_tbl <- candidates[, out_cols]

out_csv <- file.path(output_dir, "final_target_gene_table.csv")
write.csv(final_tbl, out_csv, row.names = FALSE)
message(sprintf("\n[42] 최종 후보 테이블 저장: %s (%d개 유전자, top-tier %d개)",
                 out_csv, nrow(final_tbl), sum(final_tbl$is_top_tier)))

message("\n[42] Top-tier(persistent_up ∩ concordant ∩ mouse 반전) 유전자:")
print(final_tbl[final_tbl$is_top_tier, c("human_symbol", "mouse_reversal_persistence", "anchor_signed", "anchor_feature", "pattern_class_GO_terms")])

# ── provenance ──
prov_df <- data.frame(
  Item = c("mouse 반전 후보", "human concordance/pattern", "pattern_class GO(유의)", "gene-level cross GO(유의)"),
  `Source File` = c(rev_csv, conc_csv,
                     paste(file.path(go_dir, sprintf("pattern_class_%s_BP.csv", pattern_order)), collapse = " | "),
                     paste(file.path(go_dir, sprintf("cross_%s_BP.csv", combo_order)), collapse = " | ")),
  Processing = c(
    "29번 출력 그대로(mouse_reversal_persistence>=1)",
    "31번 출력에서 pattern_class/concordance_Acute_1D_vs_Control만 사용, human_symbol로 join",
    "36번 출력, p.adjust<=0.05 & qvalue<=0.25 필터 후 geneID(\"/\"join)에 해당 유전자 심볼 포함 여부로 멤버십 검색",
    "38번 출력(3개 큰 클래스 x concordant/atac_only 6개 조합), 동일 방식 멤버십 검색"
  ),
  check.names = FALSE, stringsAsFactors = FALSE
)
write.csv(prov_df, file.path(output_dir, "final_target_gene_table_provenance.csv"), row.names = FALSE)

message("\n[42_build_final_target_gene_table] Done.")
