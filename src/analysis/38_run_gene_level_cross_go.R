#!/usr/bin/env Rscript
# 38_run_gene_level_cross_go.R
#
# 37번의 term-level Jaccard 교차(패턴 클래스 GO vs concordance GO, 두 독립 모집단 간접
# 비교)를 gene-level 직접 교차로 드릴다운한다. 표본이 충분한 3개 큰 클래스
# (acute1d_only/intermittent_chronic_reopening/delayed_chronic_onset) x
# concordant/discordant_atac_only 조합(6칸)만 실행 — persistent_up/acute_track_only는
# 이미 36번에서 단독으로도 GO가 안 나왔고, discordant_opposite 교차는 더 작아 제외
# (사용자 확인 2026-09-01).
#
# concordant 쪽 3칸(343~368개)은 acute_track_only(212, GO 실패)보다 약간 클 뿐이라
# 비어 나올 가능성을 미리 밝혀둠 — 비어도 "이 크기에서는 신호 없음"으로 보고한다.
#
# 사용법: Rscript 38_run_gene_level_cross_go.R <cross_dataset_config.yaml> <human_project_config.yaml>

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
  library(ggplot2)
  library(clusterProfiler)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: Rscript 38_run_gene_level_cross_go.R <cross_dataset_config.yaml> <human_project_config.yaml>")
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
anchor_conc_col <- "concordance_Acute_1D_vs_Control"

classes <- c("acute1d_only", "intermittent_chronic_reopening", "delayed_chronic_onset")
conc_classes <- c("concordant", "discordant_atac_only")

run_go_for_symbols <- function(symbols, label, out_prefix) {
  message(sprintf("\n[%s] n_genes=%d", label, length(symbols)))
  if (length(symbols) < 5) { message("  유전자 수 부족, GO 건너뜀"); return(NULL) }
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
  res_df$combo <- label
  res_df
}

all_res <- list()
n_summary <- list()
for (pc in classes) {
  for (cl in conc_classes) {
    symbols <- unique(conc$human_symbol[conc$pattern_class == pc & conc[[anchor_conc_col]] == cl])
    label <- sprintf("%s_x_%s", pc, cl)
    n_summary[[label]] <- length(symbols)
    all_res[[label]] <- run_go_for_symbols(symbols, label, sprintf("cross_%s", label))
  }
}

message("\n[38] 조합별 유전자 수 / 유의 term 수:")
for (label in names(n_summary)) {
  n_sig <- if (is.null(all_res[[label]])) 0 else sum(all_res[[label]]$p.adjust <= pval_cut & all_res[[label]]$qvalue <= qval_cut, na.rm = TRUE)
  message(sprintf("  %-45s n=%4d  유의 term=%d", label, n_summary[[label]], n_sig))
}

valid_res <- all_res[!vapply(all_res, is.null, logical(1))]
if (length(valid_res) == 0) {
  message("\n[38_run_gene_level_cross_go] 모든 조합에서 GO term 없음. 종료.")
  quit(save = "no", status = 0)
}

sig_res <- lapply(valid_res, function(d) d %>% dplyr::filter(p.adjust <= pval_cut, qvalue <= qval_cut))
sig_res <- sig_res[vapply(sig_res, nrow, integer(1)) > 0]

if (length(sig_res) > 0) {
  top_per_combo <- dplyr::bind_rows(lapply(sig_res, function(d) d %>% dplyr::arrange(p.adjust) %>% dplyr::slice_head(n = 5)))
  term_order <- unique(top_per_combo$Description)
  plot_df <- dplyr::bind_rows(sig_res) %>%
    dplyr::filter(Description %in% term_order) %>%
    dplyr::group_by(combo, Description) %>%
    dplyr::slice_min(p.adjust, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      GeneRatioNum = sapply(strsplit(GeneRatio, "/"), function(x) as.numeric(x[1]) / as.numeric(x[2])),
      Description = factor(Description, levels = rev(term_order)),
      combo = factor(combo, levels = names(n_summary))
    )
  combo_labels <- setNames(sprintf("%s\n(n=%d)", names(n_summary), unlist(n_summary)), names(n_summary))
  p <- ggplot(plot_df, aes(x = combo, y = Description, size = GeneRatioNum, color = -log10(p.adjust))) +
    geom_point() +
    scale_size_continuous(name = "GeneRatio", range = c(1, 7)) +
    scale_color_viridis_c(name = "-log10\n(p.adjust)") +
    scale_x_discrete(labels = combo_labels) +
    labs(x = NULL, y = NULL, title = "Gene-level Cross GO(BP): Pattern Class x Concordance (direct intersection)",
         subtitle = sprintf("각 조합 top5 term(p.adjust<=%.2g, qvalue<=%.2g)의 합집합, (n=)은 교집합 유전자 수", pval_cut, qval_cut)) +
    theme_bw(base_size = 9) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 7.5),
          axis.text.y = element_text(size = 7.5),
          plot.title = element_text(face = "bold", size = 11))
  out_png <- file.path(go_dir, "gene_level_cross_go_bubble.png")
  ggsave(out_png, p, width = 11, height = max(5, 0.32 * length(term_order) + 2), bg = "white")
  message(sprintf("\n[38] bubble plot 저장: %s", out_png))
} else {
  message("\n[38] 유의 term이 있는 조합이 없어 bubble plot을 만들지 않음.")
}

# ── provenance ──
summary_df <- data.frame(
  combo = names(n_summary), n_genes = unlist(n_summary),
  n_go_terms_total = sapply(names(n_summary), function(l) if (is.null(all_res[[l]])) 0 else nrow(all_res[[l]])),
  n_go_terms_significant = sapply(names(n_summary), function(l) if (is.null(all_res[[l]])) 0 else sum(all_res[[l]]$p.adjust <= pval_cut & all_res[[l]]$qvalue <= qval_cut, na.rm = TRUE))
)
write.csv(summary_df, file.path(go_dir, "gene_level_cross_go_summary.csv"), row.names = FALSE)

prov_df <- data.frame(
  Item = c("입력 concordance/pattern 라벨", sprintf("Cross GO (%s)", names(n_summary))),
  `Source File` = c(conc_csv, file.path(go_dir, sprintf("cross_%s_BP.csv", names(n_summary)))),
  Processing = c(
    "conc$pattern_class == {class} & conc$concordance_Acute_1D_vs_Control == {concordance} 교집합 human_symbol",
    rep("SYMBOL -> bitr(ENTREZID) -> enrichGO(ont=BP, universe 미지정), pvalueCutoff/qvalueCutoff=1(미검열 저장)", length(n_summary))
  ),
  check.names = FALSE, stringsAsFactors = FALSE
)
write.csv(prov_df, file.path(go_dir, "gene_level_cross_go_provenance.csv"), row.names = FALSE)

message("\n[38_run_gene_level_cross_go] Done.")
