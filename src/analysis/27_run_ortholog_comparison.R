#!/usr/bin/env Rscript
# 27_run_ortholog_comparison.R
#
# docs/plan_cross_dataset_atac_comparison.md 세션 후속 — 20_run_cross_species_go_comparison.R은
# GO ID(종 공용 온톨로지)를 다리로 삼아 비교했을 뿐, 실제 peak/유전자가 mouse-human
# 간 orthologous한지는 한 번도 검증하지 않았다(알려진 한계로 기록됨). 이 스크립트는
# babelgene 패키지(offline, curated mouse-human ortholog 테이블, HomoloGene/Ensembl/
# NCBI 등 12개+ 소스 합의 기반)로 peak 근접 유전자를 직접 ortholog 매핑해서, GO term
# 수준이 아니라 "진짜 같은 유전자"수준에서 mouse-human 반응이 일치하는지 검정한다.
#
# 파이프라인:
#   1. 각 (dataset, pair)에서 final_da_results.csv(전체 테스트된 peak) + peak_info_path
#      (전체 consensus peak의 gene_name, 유의성과 무관하게 모든 peak 커버) join
#   2. 유전자별 대표 peak 선정(해당 유전자에 가장 가까운 peak들 중 padj 최소인 것) ->
#      유전자 단위 signed -log10(padj) 테이블(mouse/human 각각)
#   3. mouse 쪽 유전자 심볼을 babelgene::orthologs()로 human ortholog 심볼로 매핑
#      (min_support>=3 기본값 유지, top=TRUE로 1:1 최적 매핑만 사용)
#   4. human_symbol 기준으로 mouse/human 유전자 테이블 병합 -> concordant(같은 방향)/
#      discordant(반대 방향)/species-specific 분류(20의 pair_scatter와 동일 개념이지만
#      GO term이 아니라 실제 ortholog 유전자가 단위)
#
# 사용법: Rscript 27_run_ortholog_comparison.R <cross_dataset_config.yaml>
#   예) Rscript 27_run_ortholog_comparison.R configs/cross_dataset_hiy-mouse-vs-human.yaml

suppressPackageStartupMessages({
  library(yaml)
  library(ggplot2)
  library(dplyr)
  library(babelgene)
})

`%||%` <- function(x, y) if (is.null(x)) y else x

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) {
  stop("Usage: Rscript 27_run_ortholog_comparison.R <cross_dataset_config.yaml>")
}
cross_cfg <- yaml::read_yaml(args[1])

output_dir <- cross_cfg$output_dir %||% stop("[FATAL] output_dir not set in config.")
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

datasets_cfg <- cross_cfg$datasets
pairs <- cross_cfg$pairs
fdr_cutoff <- cross_cfg$fdr_cutoff %||% 0.05

dataset_labels <- vapply(datasets_cfg, function(d) d$label, character(1))
project_cfgs <- lapply(datasets_cfg, function(d) yaml::read_yaml(d$config))
names(project_cfgs) <- dataset_labels
species_of <- setNames(vapply(dataset_labels, function(lbl) project_cfgs[[lbl]]$species, character(1)), dataset_labels)

mouse_label <- names(species_of)[species_of == "mouse"]
human_label <- names(species_of)[species_of == "human"]
if (length(mouse_label) != 1 || length(human_label) != 1) {
  stop("[FATAL] 이 스크립트는 정확히 mouse 1개 + human 1개 데이터셋 조합만 지원합니다.")
}
message(sprintf("[27_run_ortholog_comparison] mouse=%s, human=%s, pairs=%s",
                 mouse_label, human_label, paste(pairs, collapse = ", ")))

up_color   <- project_cfgs[[dataset_labels[1]]]$plot_aesthetics$volcano$up_color   %||% "#FF5733"
down_color <- project_cfgs[[dataset_labels[1]]]$plot_aesthetics$volcano$down_color %||% "#3375FF"

read_csv_safe <- function(path) {
  if (!file.exists(path)) return(NULL)
  d <- tryCatch(read.csv(path, check.names = FALSE, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(d) || nrow(d) == 0) return(NULL)
  d
}

# --- 유전자별 대표 peak(padj 최소)로 축약한 signed -log10(padj) 테이블 ---
gene_level_table <- function(project_dir, pair, peak_info_path) {
  da_path <- file.path(project_dir, "pairwise", pair, "final_da_results.csv")
  da_df <- read_csv_safe(da_path)
  if (is.null(da_df)) return(NULL)
  da_df <- da_df[!is.na(da_df$padj), ]

  pinfo <- read_csv_safe(peak_info_path)
  if (is.null(pinfo) || !all(c("peak_id", "gene_name") %in% colnames(pinfo))) return(NULL)
  pinfo <- pinfo[!is.na(pinfo$gene_name) & pinfo$gene_name != "", c("peak_id", "gene_name")]

  merged <- dplyr::inner_join(da_df, pinfo, by = "peak_id")
  if (nrow(merged) == 0) return(NULL)

  merged %>%
    dplyr::group_by(gene_name) %>%
    dplyr::slice_min(padj, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    dplyr::transmute(
      gene_name, padj, log2FoldChange,
      signed_log10 = ifelse(log2FoldChange > 0, 1, -1) * -log10(pmax(padj, 1e-300))
    )
}

mouse_project_dir <- project_cfgs[[mouse_label]]$output_dir
human_project_dir <- project_cfgs[[human_label]]$output_dir
mouse_peak_info    <- project_cfgs[[mouse_label]]$peak_info_path
human_peak_info    <- project_cfgs[[human_label]]$peak_info_path

thr <- -log10(fdr_cutoff)
class_levels <- c("concordant", "discordant", sprintf("%s-specific", mouse_label), sprintf("%s-specific", human_label))
class_colors <- setNames(c("#2166AC", "#B2182B", "#999999", "#4DAF4A"), class_levels)

summary_rows <- list()

for (pr in pairs) {
  message(sprintf("\n--- pair: %s ---", pr))
  mouse_tbl <- gene_level_table(mouse_project_dir, pr, mouse_peak_info)
  human_tbl <- gene_level_table(human_project_dir, pr, human_peak_info)
  if (is.null(mouse_tbl) || is.null(human_tbl)) {
    message("  데이터 없음 — 건너뜀")
    next
  }
  message(sprintf("  mouse: %d genes tested, human: %d genes tested", nrow(mouse_tbl), nrow(human_tbl)))

  # mouse 유전자 심볼 -> human ortholog 심볼 매핑 (offline, babelgene)
  orth <- tryCatch(
    babelgene::orthologs(genes = mouse_tbl$gene_name, species = "Mus musculus", human = FALSE),
    error = function(e) NULL
  )
  if (is.null(orth) || nrow(orth) == 0) {
    message("  ortholog 매핑 실패 — 건너뜀")
    next
  }
  orth <- orth[!duplicated(orth$symbol), c("symbol", "human_symbol", "support_n")]
  mouse_orth <- dplyr::inner_join(mouse_tbl, orth, by = c("gene_name" = "symbol"))
  message(sprintf("  ortholog 매핑됨: %d / %d mouse genes (support_n median=%.0f)",
                   nrow(mouse_orth), nrow(mouse_tbl), median(mouse_orth$support_n)))

  human_tbl$human_symbol <- toupper(human_tbl$gene_name)
  merged <- dplyr::full_join(
    mouse_orth %>% dplyr::select(human_symbol, mouse_padj = padj, mouse_signed = signed_log10),
    human_tbl  %>% dplyr::select(human_symbol, human_padj = padj, human_signed = signed_log10),
    by = "human_symbol"
  )
  merged$mouse_signed <- ifelse(is.na(merged$mouse_signed), 0, merged$mouse_signed)
  merged$human_signed <- ifelse(is.na(merged$human_signed), 0, merged$human_signed)
  # 두 종 모두에서 테스트된(ortholog 매핑 + DA 결과 둘 다 존재) 유전자만, 그 중 최소 한쪽에서
  # 유의한 것만 후보로 — 20의 pair_scatter와 동일한 후보 선정 로직(peak -> gene 단위로 이식)
  merged <- merged[!is.na(merged$mouse_padj) & !is.na(merged$human_padj), ]
  merged <- merged[abs(merged$mouse_signed) >= thr | abs(merged$human_signed) >= thr, ]

  if (nrow(merged) == 0) {
    message("  두 종 모두 테스트됐고 한쪽 이상 유의한 ortholog 유전자 없음 — 건너뜀")
    next
  }

  merged$Class <- mapply(function(m, h) {
    sig_m <- abs(m) >= thr; sig_h <- abs(h) >= thr
    if (sig_m && sig_h) { if (sign(m) == sign(h)) "concordant" else "discordant" }
    else if (sig_m) sprintf("%s-specific", mouse_label) else sprintf("%s-specific", human_label)
  }, merged$mouse_signed, merged$human_signed)

  out_csv <- file.path(output_dir, sprintf("ortholog_comparison_%s.csv", pr))
  write.csv(merged, out_csv, row.names = FALSE)
  tab <- table(merged$Class)
  message(sprintf("  결과: %d ortholog 유전자 (concordant=%d, discordant=%d, %s-specific=%d, %s-specific=%d)",
                   nrow(merged), tab["concordant"] %||% 0, tab["discordant"] %||% 0,
                   mouse_label, tab[sprintf("%s-specific", mouse_label)] %||% 0,
                   human_label, tab[sprintf("%s-specific", human_label)] %||% 0))
  summary_rows[[pr]] <- data.frame(Pair = pr, as.list(tab), check.names = FALSE)

  tryCatch({
    p <- ggplot(merged, aes(x = mouse_signed, y = human_signed, color = Class)) +
      geom_hline(yintercept = c(-thr, thr), linetype = "dashed", color = "grey75") +
      geom_vline(xintercept = c(-thr, thr), linetype = "dashed", color = "grey75") +
      geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey50") +
      geom_point(alpha = 0.7, size = 1.6) +
      scale_color_manual(values = class_colors, breaks = class_levels, name = NULL) +
      labs(x = sprintf("%s: sign(dir) x -log10(padj)", mouse_label),
           y = sprintf("%s: sign(dir) x -log10(padj)", human_label),
           title = sprintf("Ortholog-Level DA Concordance: %s (FDR<%.2g)", pr, fdr_cutoff),
           subtitle = sprintf("n=%d ortholog genes (babelgene, min_support>=3)", nrow(merged))) +
      theme_bw(base_size = 12)
    ggsave(file.path(output_dir, sprintf("ortholog_scatter_%s.png", pr)),
           plot = p, width = 7.5, height = 6.5, bg = "white")
  }, error = function(e) message(paste("  [plot] failed:", conditionMessage(e))))
}

if (length(summary_rows) > 0) {
  summary_df <- dplyr::bind_rows(summary_rows)
  summary_df[is.na(summary_df)] <- 0
  write.csv(summary_df, file.path(output_dir, "ortholog_comparison_summary.csv"), row.names = FALSE)
  message("\n[27_run_ortholog_comparison] summary:")
  print(summary_df)
}

prov_df <- data.frame(
  Pair = rep(pairs, each = 2),
  Dataset = rep(c(mouse_label, human_label), times = length(pairs)),
  `Direct Source` = c(rbind(
    file.path(mouse_project_dir, "pairwise", pairs, "final_da_results.csv"),
    file.path(human_project_dir, "pairwise", pairs, "final_da_results.csv")
  )),
  `Peak Info Source` = rep(c(mouse_peak_info, human_peak_info), times = length(pairs)),
  Processing = "peak->gene join(peak_info_path의 gene_name, 유의성 무관 전체 peak) -> 유전자별 최소 padj peak 대표값 -> babelgene::orthologs(mouse->human, min_support>=3, top=TRUE)로 human_symbol 매핑 -> 두 종 모두 테스트되고 한쪽 이상 유의(FDR<0.05)한 ortholog 유전자만 concordant/discordant/species-specific 분류",
  check.names = FALSE, stringsAsFactors = FALSE
)
prov_csv <- file.path(output_dir, "ortholog_comparison_provenance.csv")
write.csv(prov_df, prov_csv, row.names = FALSE)
message(sprintf("[27_run_ortholog_comparison] provenance table saved: %s", prov_csv))

message("\n[27_run_ortholog_comparison] Done.")
