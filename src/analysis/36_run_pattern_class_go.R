#!/usr/bin/env Rscript
# 36_run_pattern_class_go.R
#
# 30번이 만든 human anchor 유전자(Promoter&UP, human Acute_1D 기준) 5개 시간 패턴
# 클래스(acute1d_only/acute_track_only/intermittent_chronic_reopening/
# delayed_chronic_onset/persistent_up, reversed_within_human은 n=3이라 제외)에 대해
# GO(BP) enrichment를 돌린다. 이미 이 파이프라인에서 TS cluster/coexpression module마다
# GO enrichment를 도는 관례(10_timecourse_analysis.R, 09c/25/26)를 그대로 따른다 —
# gene_symbol -> bitr(ENTREZID) -> enrichGO(ont="BP", 미검열 저장, 유의 필터는 시각화
# 단계에서만 적용), universe는 지정하지 않음(전체 게놈 배경, 기존 관례와 동일).
#
# 32번(motif enrichment: 어떤 TF가 매개하는가)과 짝을 이루어, "이 유전자들이 생물학적으로
# 무슨 일을 하는가"를 채우는 다운스트림 해석 레이어다.
#
# 사용법: Rscript 36_run_pattern_class_go.R <cross_dataset_config.yaml> <human_project_config.yaml>

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
  library(ggplot2)
  library(clusterProfiler)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: Rscript 36_run_pattern_class_go.R <cross_dataset_config.yaml> <human_project_config.yaml>")
cross_cfg  <- yaml::read_yaml(args[1])
human_cfg  <- yaml::read_yaml(args[2])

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

pat_csv <- file.path(output_dir, "temporal_pattern_genes_human_Acute_1D_vs_Control_Promoter_up.csv")
pat <- read.csv(pat_csv, check.names = FALSE, stringsAsFactors = FALSE)
message(sprintf("[36_run_pattern_class_go] 입력 유전자: %d", nrow(pat)))

pattern_order <- c("acute1d_only", "acute_track_only", "intermittent_chronic_reopening",
                    "delayed_chronic_onset", "persistent_up")
pattern_order <- pattern_order[pattern_order %in% unique(pat$pattern_class)]

run_go_for_class <- function(pc) {
  symbols <- unique(pat$human_symbol[pat$pattern_class == pc])
  message(sprintf("\n[%s] n_genes=%d", pc, length(symbols)))
  entrez <- tryCatch(
    clusterProfiler::bitr(symbols, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org_db)$ENTREZID,
    error = function(e) character(0)
  )
  entrez <- unique(na.omit(entrez))
  message(sprintf("  ENTREZID 매핑: %d / %d", length(entrez), length(symbols)))
  if (length(entrez) < 5) {
    message("  유전자 수 부족, GO 건너뜀")
    return(NULL)
  }
  res <- tryCatch(
    clusterProfiler::enrichGO(gene = entrez, OrgDb = org_db, ont = "BP", keyType = "ENTREZID",
                               pAdjustMethod = "BH", pvalueCutoff = 1.0, qvalueCutoff = 1.0,
                               minGSSize = min_gs, maxGSSize = max_gs, readable = TRUE),
    error = function(e) { message("  GO 오류: ", conditionMessage(e)); NULL }
  )
  if (is.null(res) || nrow(res@result) == 0) {
    message("  → GO term 없음")
    return(NULL)
  }
  res_df <- res@result %>% dplyr::filter(Count >= min_count)
  out_csv <- file.path(go_dir, sprintf("pattern_class_%s_BP.csv", pc))
  write.csv(res_df, out_csv, row.names = FALSE)
  message(sprintf("  → %d terms 저장(raw, cutoff 미적용): %s", nrow(res_df), out_csv))
  res_df$pattern_class <- pc
  res_df
}

all_res <- lapply(pattern_order, run_go_for_class)
names(all_res) <- pattern_order
all_res <- all_res[!vapply(all_res, is.null, logical(1))]

if (length(all_res) == 0) {
  message("\n[36_run_pattern_class_go] 유의한 GO 결과가 있는 클래스가 없습니다. 종료.")
  quit(save = "no", status = 0)
}

# ── 시각화: 클래스별 top term 합집합 x 클래스, bubble grid (32번 motif bubble과 동일 스타일) ──
sig_res <- lapply(all_res, function(d) d %>% dplyr::filter(p.adjust <= pval_cut, qvalue <= qval_cut))
top_per_class <- lapply(names(sig_res), function(pc) {
  d <- sig_res[[pc]]
  if (nrow(d) == 0) return(NULL)
  d %>% dplyr::arrange(p.adjust) %>% dplyr::slice_head(n = 5)
})
top_per_class <- dplyr::bind_rows(top_per_class)

if (nrow(top_per_class) > 0) {
  term_order <- unique(top_per_class$Description)
  plot_df <- dplyr::bind_rows(sig_res) %>%
    dplyr::filter(Description %in% term_order) %>%
    dplyr::group_by(pattern_class, Description) %>%
    dplyr::slice_min(p.adjust, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      GeneRatioNum = sapply(strsplit(GeneRatio, "/"), function(x) as.numeric(x[1]) / as.numeric(x[2])),
      Description = factor(Description, levels = rev(term_order)),
      pattern_class = factor(pattern_class, levels = pattern_order)
    )
  class_n <- sapply(pattern_order, function(pc) length(unique(pat$human_symbol[pat$pattern_class == pc])))
  class_labels <- setNames(sprintf("%s\n(n=%d)", pattern_order, class_n), pattern_order)
  p <- ggplot(plot_df, aes(x = pattern_class, y = Description, size = GeneRatioNum, color = -log10(p.adjust))) +
    geom_point() +
    scale_size_continuous(name = "GeneRatio", range = c(1, 7)) +
    scale_color_viridis_c(name = "-log10\n(p.adjust)") +
    scale_x_discrete(labels = class_labels) +
    labs(x = NULL, y = NULL, title = "GO(BP) Enrichment by Temporal Pattern Class",
         subtitle = sprintf("각 클래스 top5 term(p.adjust<=%.2g, qvalue<=%.2g)의 합집합, (n=)은 GO 입력 유전자 수", pval_cut, qval_cut)) +
    theme_bw(base_size = 9) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 8),
          axis.text.y = element_text(size = 7.5),
          plot.title = element_text(face = "bold", size = 11))
  out_png <- file.path(go_dir, "pattern_class_go_bubble.png")
  ggsave(out_png, p, width = 10, height = max(5, 0.32 * length(term_order) + 2), bg = "white")
  message(sprintf("\n[36_run_pattern_class_go] bubble plot 저장: %s", out_png))
} else {
  message("\n[36_run_pattern_class_go] 유의 term이 있는 클래스가 없어 bubble plot을 만들지 않음.")
}

# ── provenance ──
prov_df <- data.frame(
  Item = c("입력 유전자 목록", sprintf("GO(BP) enrichment (%s)", pattern_order)),
  `Source File` = c(pat_csv, file.path(go_dir, sprintf("pattern_class_%s_BP.csv", pattern_order))),
  Processing = c(
    "30번 pattern_class 컬럼 그대로 사용, human_symbol 유일값",
    rep(sprintf("SYMBOL -> bitr(ENTREZID, %s) -> enrichGO(ont=BP, minGSSize=%d, maxGSSize=%d, universe 미지정=전체 게놈 배경), pvalueCutoff/qvalueCutoff=1(미검열 저장), Count>=%d",
                org_db_name, min_gs, max_gs, min_count), length(pattern_order))
  ),
  check.names = FALSE, stringsAsFactors = FALSE
)
write.csv(prov_df, file.path(go_dir, "pattern_class_go_provenance.csv"), row.names = FALSE)

message("\n[36_run_pattern_class_go] Done.")
