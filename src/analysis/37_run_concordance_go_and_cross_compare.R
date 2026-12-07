#!/usr/bin/env Rscript
# 37_run_concordance_go_and_cross_compare.R
#
# 두 축을 GO(BP) 수준에서 교차 분석한다:
#   축 1(36번, 이미 완료): 5개 human 시간 패턴 클래스(acute1d_only 등)
#   축 2(이 스크립트): ATAC-RNA concordance 3분류(concordant/discordant_atac_only/
#        discordant_opposite) — pattern_class는 무시하고 8,302개 anchor 유전자 중
#        RNA-tested(5,184개) 전체를 이 3개로만 나눔(5x3 교차표는 작은 클래스가 너무
#        작아 대부분 GO가 안 나옴 — 사용자 확인 2026-09-01)
#
# Step 1: concordance 3분류 각각 GO(BP) enrichment (36번과 동일 로직 재사용)
# Step 2: 36번이 이미 저장한 5개 클래스 GO 결과 + 이번 3개 concordance GO 결과의 유의
#         GO ID 집합을 Jaccard로 교차 비교(28번 cross-species Jaccard와 동일 방식) —
#         "어떤 기능이 실제 전사로 이어지는 유전자에 몰려있는가"를 term 수준에서 확인
#
# 사용법: Rscript 37_run_concordance_go_and_cross_compare.R <cross_dataset_config.yaml> <human_project_config.yaml>

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
  library(ggplot2)
  library(clusterProfiler)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: Rscript 37_run_concordance_go_and_cross_compare.R <cross_dataset_config.yaml> <human_project_config.yaml>")
cross_cfg <- yaml::read_yaml(args[1])
human_cfg <- yaml::read_yaml(args[2])

output_dir <- cross_cfg$output_dir %||% stop("[FATAL] output_dir not set.")
go_dir <- file.path(output_dir, "pattern_class_go")
dir.create(go_dir, recursive = TRUE, showWarnings = FALSE)

species <- human_cfg$species %||% "human"
db_cfg  <- human_cfg$databases[[species]]
org_db_name <- db_cfg$organism_db %||% "org.Hs.eg.db"
message("Loading OrgDb: ", org_db_name)
suppressPackageStartupMessages(library(org_db_name, character.only = TRUE))
org_db <- get(org_db_name)

pval_cut  <- human_cfg$enrichment$pvalue_cutoff  %||% 0.05
qval_cut  <- human_cfg$enrichment$qvalue_cutoff  %||% 0.25
min_gs    <- human_cfg$enrichment$min_gs_size    %||% 5
max_gs    <- human_cfg$enrichment$max_gs_size    %||% 500
min_count <- human_cfg$enrichment$min_gene_count %||% 2

conc_csv <- file.path(output_dir, "temporal_pattern_genes_human_Acute_1D_vs_Control_Promoter_up_rna_concordance.csv")
conc <- read.csv(conc_csv, check.names = FALSE, stringsAsFactors = FALSE)
anchor_conc_col   <- "concordance_Acute_1D_vs_Control"
anchor_tested_col <- "rna_tested_Acute_1D_vs_Control"
conc_pool <- conc[conc[[anchor_tested_col]] == TRUE, ]
conc_levels <- c("concordant", "discordant_atac_only", "discordant_opposite")
message(sprintf("[37] RNA-tested anchor 유전자: %d", nrow(conc_pool)))

# ── Step 1: concordance 3분류 GO(BP) ────────────────────────────
run_go_for_symbols <- function(symbols, label, out_prefix) {
  message(sprintf("\n[%s] n_genes=%d", label, length(symbols)))
  entrez <- tryCatch(
    clusterProfiler::bitr(symbols, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org_db)$ENTREZID,
    error = function(e) character(0)
  )
  entrez <- unique(na.omit(entrez))
  message(sprintf("  ENTREZID 매핑: %d / %d", length(entrez), length(symbols)))
  if (length(entrez) < 5) { message("  유전자 수 부족, GO 건너뜀"); return(NULL) }
  res <- tryCatch(
    clusterProfiler::enrichGO(gene = entrez, OrgDb = org_db, ont = "BP", keyType = "ENTREZID",
                               pAdjustMethod = "BH", pvalueCutoff = 1.0, qvalueCutoff = 1.0,
                               minGSSize = min_gs, maxGSSize = max_gs, readable = TRUE),
    error = function(e) { message("  GO 오류: ", conditionMessage(e)); NULL }
  )
  if (is.null(res) || nrow(res@result) == 0) { message("  → GO term 없음"); return(NULL) }
  res_df <- res@result %>% dplyr::filter(Count >= min_count)
  out_csv <- file.path(go_dir, sprintf("%s_BP.csv", out_prefix))
  write.csv(res_df, out_csv, row.names = FALSE)
  n_sig <- sum(res_df$p.adjust <= pval_cut & res_df$qvalue <= qval_cut, na.rm = TRUE)
  message(sprintf("  → %d terms 저장(raw, cutoff 미적용), 유의 %d개: %s", nrow(res_df), n_sig, out_csv))
  res_df
}

conc_go <- lapply(conc_levels, function(cl) {
  symbols <- unique(conc_pool$human_symbol[conc_pool[[anchor_conc_col]] == cl])
  run_go_for_symbols(symbols, cl, sprintf("concordance_%s", cl))
})
names(conc_go) <- conc_levels

# ── Step 2: 5개 패턴 클래스(36번 결과 CSV) vs 3개 concordance GO 결과, Jaccard 교차 ──
pattern_order <- c("acute1d_only", "acute_track_only", "intermittent_chronic_reopening",
                    "delayed_chronic_onset", "persistent_up")

sig_ids <- function(res_df) {
  if (is.null(res_df)) return(character(0))
  unique(res_df$ID[!is.na(res_df$p.adjust) & res_df$p.adjust <= pval_cut &
                    !is.na(res_df$qvalue) & res_df$qvalue <= qval_cut])
}

pattern_sig <- lapply(pattern_order, function(pc) {
  path <- file.path(go_dir, sprintf("pattern_class_%s_BP.csv", pc))
  if (!file.exists(path)) return(character(0))
  sig_ids(read.csv(path, check.names = FALSE, stringsAsFactors = FALSE))
})
names(pattern_sig) <- pattern_order
conc_sig <- lapply(conc_go, sig_ids)

jaccard <- function(a, b) {
  if (length(a) == 0 || length(b) == 0) return(0)
  length(intersect(a, b)) / length(union(a, b))
}

jac_rows <- list()
for (pc in pattern_order) {
  for (cl in conc_levels) {
    j <- jaccard(pattern_sig[[pc]], conc_sig[[cl]])
    n_int <- length(intersect(pattern_sig[[pc]], conc_sig[[cl]]))
    jac_rows[[length(jac_rows) + 1]] <- data.frame(
      pattern_class = pc, concordance_class = cl, jaccard = j,
      n_shared_terms = n_int, n_pattern_terms = length(pattern_sig[[pc]]), n_conc_terms = length(conc_sig[[cl]])
    )
  }
}
jac_df <- dplyr::bind_rows(jac_rows)
jac_csv <- file.path(go_dir, "pattern_x_concordance_go_jaccard.csv")
write.csv(jac_df, jac_csv, row.names = FALSE)
message(sprintf("\n[37] Jaccard 교차표 저장: %s", jac_csv))
print(jac_df[order(-jac_df$jaccard), ])

jac_df$pattern_class <- factor(jac_df$pattern_class, levels = pattern_order)
jac_df$concordance_class <- factor(jac_df$concordance_class, levels = conc_levels)
p <- ggplot(jac_df, aes(x = concordance_class, y = pattern_class, fill = jaccard)) +
  geom_tile(color = "white") +
  geom_text(aes(label = ifelse(n_shared_terms > 0, sprintf("%.2f\n(%d)", jaccard, n_shared_terms), "")), size = 3) +
  scale_fill_gradient(low = "white", high = "#D73027", limits = c(0, max(0.01, max(jac_df$jaccard))), name = "Jaccard") +
  labs(x = NULL, y = NULL, title = "Pattern Class x Concordance: Significant GO(BP) Term Overlap",
       subtitle = "Jaccard(유의 GO ID 집합), 괄호 = 공유 term 수") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1), plot.title = element_text(face = "bold", size = 11))
jac_png <- file.path(go_dir, "pattern_x_concordance_go_jaccard.png")
ggsave(jac_png, p, width = 8, height = 6, bg = "white")
message(sprintf("[37] heatmap 저장: %s", jac_png))

# ── provenance ──
prov_df <- data.frame(
  Item = c(sprintf("concordance GO (%s)", conc_levels), "Jaccard 교차표"),
  `Source File` = c(rep(conc_csv, length(conc_levels)),
                     paste(c(file.path(go_dir, sprintf("pattern_class_%s_BP.csv", pattern_order)),
                             file.path(go_dir, sprintf("concordance_%s_BP.csv", conc_levels))), collapse = " | ")),
  Processing = c(
    rep(sprintf("rna_tested==TRUE 중 concordance 라벨별 human_symbol -> bitr(ENTREZID) -> enrichGO(ont=BP, universe 미지정), pvalueCutoff/qvalueCutoff=1(미검열 저장)"), length(conc_levels)),
    sprintf("36번 5개 클래스 + 이 스크립트 3개 concordance 각각의 유의 GO ID(p.adjust<=%.2g, qvalue<=%.2g) 집합, 5x3 Jaccard 교차 계산", pval_cut, qval_cut)
  ),
  check.names = FALSE, stringsAsFactors = FALSE
)
write.csv(prov_df, file.path(go_dir, "concordance_go_provenance.csv"), row.names = FALSE)

message("\n[37_run_concordance_go_and_cross_compare] Done.")
