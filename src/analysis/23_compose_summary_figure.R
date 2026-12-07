#!/usr/bin/env Rscript
# 23_compose_summary_figure.R
#
# 20/21/22가 각각 저장한 source-data CSV를 재사용해 하나의 조합 summary figure
# (patchwork, 좌측 A/B/C 세로 배치 + 우측 D 긴 dot plot: A. DA peak count,
# B. peak annotation 비율+카이제곱(pair 전체), C. GO term concordance 산점도
# (pair 전체), D. cross-species GO dot plot(candidate term 전체))를 만든다.
# 개별 PNG를 이미지로 다시 불러와 붙이는 대신(해상도/폰트가 원본에 종속됨) 저장된
# long-format 표에서 ggplot 객체를 새로 그려서 조합한다 — 폰트 크기/테마를 패널 간
# 통일할 수 있고 논문 figure 품질로 나온다.
#
# 이 스크립트는 "예시" 조합 스크립트다. 실제 논문/보고서용 최종 figure를 만들 때는
# ontology/gene_list(config$summary_figure)를 바꿔가며 재실행하거나, 패널 구성
# 자체(레이아웃/facet 여부)를 조정하면 된다.
#
# 사용법: Rscript 23_compose_summary_figure.R <cross_dataset_config.yaml>
#   예) Rscript 23_compose_summary_figure.R configs/cross_dataset_hiy-mouse-vs-human.yaml

suppressPackageStartupMessages({
  library(yaml)
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})

`%||%` <- function(x, y) if (is.null(x)) y else x

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) {
  stop("Usage: Rscript 23_compose_summary_figure.R <cross_dataset_config.yaml>")
}
cross_cfg <- yaml::read_yaml(args[1])

output_dir <- cross_cfg$output_dir %||% stop("[FATAL] output_dir not set in config.")
datasets_cfg <- cross_cfg$datasets
dataset_labels <- vapply(datasets_cfg, function(d) d$label, character(1))
pairs <- cross_cfg$pairs

sf_cfg <- cross_cfg$summary_figure %||% list()
ont       <- sf_cfg$ontology %||% (cross_cfg$go_ontologies %||% c("BP"))[1]
gene_list <- sf_cfg$gene_list %||% "total"
# top_n_terms 미설정 시 cross_species_plot_data_{ont}.csv에 있는 term(20이 이미
# common/flip/exclusive로 추린 candidate set) 전부를 그대로 사용 — 별도로 다시
# 자르지 않는다. 그 candidate set 자체가 너무 크면(수백 term) top_n_terms를
# 명시적으로 설정해 상위 N개로 제한할 수 있다.
top_n_terms <- sf_cfg$top_n_terms %||% Inf

project_cfgs <- lapply(datasets_cfg, function(d) yaml::read_yaml(d$config))
names(project_cfgs) <- dataset_labels
up_color   <- project_cfgs[[dataset_labels[1]]]$plot_aesthetics$volcano$up_color   %||% "#FF5733"
down_color <- project_cfgs[[dataset_labels[1]]]$plot_aesthetics$volcano$down_color %||% "#3375FF"

message(sprintf("[23_compose_summary_figure] pairs=%s, ontology=%s, gene_list=%s, top_n_terms=%s",
                 paste(pairs, collapse = ", "), ont, gene_list, if (is.infinite(top_n_terms)) "all" else top_n_terms))

read_source_csv <- function(path) {
  if (!file.exists(path)) stop(sprintf("[FATAL] required source-data CSV not found: %s\n  (20/21/22를 먼저 실행했는지 확인)", path))
  read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
}

# --- Panel A: DA peak count (21_compare_da_counts.R의 da_count_comparison.csv 재사용) ---
count_df <- read_source_csv(file.path(output_dir, "da_count_comparison.csv"))
count_df$Pair <- factor(count_df$Pair, levels = pairs)
count_df$Dataset <- factor(count_df$Dataset, levels = dataset_labels)
count_df$SignedN <- ifelse(count_df$Direction == "UP", count_df$N, -count_df$N)
count_df$Direction <- factor(count_df$Direction, levels = c("UP", "DOWN"))

panel_A <- ggplot(count_df, aes(x = Pair, y = SignedN, fill = Direction)) +
  geom_col(position = "identity", width = 0.7) +
  geom_hline(yintercept = 0, color = "grey30") +
  facet_wrap(~ Dataset, nrow = 1) +
  scale_fill_manual(values = c(UP = up_color, DOWN = down_color)) +
  labs(x = NULL, y = "# DA peaks\n(UP above 0 / DOWN below 0)",
       title = "A. DA Peak Count", fill = NULL) +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 7),
        strip.text = element_text(face = "bold"),
        legend.position = "top", legend.key.size = unit(0.4, "cm"))

# --- Panel B: peak annotation 비율(pair 전체) + 카이제곱 (22_compare_peak_annotation.R 재사용) ---
# rep_pair 하나만 쓰던 이전 버전과 달리, config$pairs 전부를 facet으로 표시한다
# (사용자 확인: "4개 pair 전부를 B/C에 표시"). 소스 CSV가 없는 pair(예: 유의 DA peak
# 0개라 22가 애초에 생성하지 않은 Chronic_24H_vs_Control)는 자동으로 건너뛴다.
FEATURE_ORDER  <- c("Promoter", "5' UTR", "3' UTR", "Exon",
                    "Intron", "Downstream", "Distal Intergenic")
FEATURE_COLORS <- c(
  "Promoter"          = "#E57373",
  "5' UTR"            = "#FFB74D",
  "3' UTR"            = "#FFF176",
  "Exon"              = "#81C784",
  "Intron"            = "#64B5F6",
  "Downstream"        = "#CE93D8",
  "Distal Intergenic" = "#B0BEC5"
)

chisq_summary <- read_source_csv(file.path(output_dir, "peak_annotation_chisq_summary.csv"))

# background(padj/lfc 필터 이전 전체 consensus peak)와 total(유의 DA peak)을 나란히
# 비교한다 — total만 보면 "DA peak 지형이 종마다 다르다"로 보이는 차이가 사실 두
# 종의 background accessible chromatin 지형 자체가 다른 것뿐인지 구분이 안 된다.
# background는 유의성과 무관해 Chronic_24H_vs_Control처럼 total이 비어 있는 pair도
# 포함된다(2026-08-30 확장).
gene_lists_b <- c("background", "total")
pct_rows <- list()
for (pr in pairs) {
  for (gl in gene_lists_b) {
    ct_path <- file.path(output_dir, sprintf("peak_annotation_contingency_%s_%s.csv", pr, gl))
    if (!file.exists(ct_path)) {
      message(sprintf("  [panel B] %s/%s: peak_annotation_contingency 없음 — 건너뜀", pr, gl))
      next
    }
    ct_df_pr <- read_source_csv(ct_path)
    long_pr <- ct_df_pr %>%
      tidyr::pivot_longer(cols = -Dataset, names_to = "Feature", values_to = "Count") %>%
      group_by(Dataset) %>%
      mutate(Pct = Count / sum(Count) * 100) %>%
      ungroup()
    long_pr$Pair <- pr
    long_pr$GeneList <- gl
    pct_rows[[paste(gl, pr)]] <- long_pr
  }
}
pct_long <- bind_rows(pct_rows)
pct_long$Dataset <- factor(pct_long$Dataset, levels = dataset_labels)
pct_long$Feature <- factor(pct_long$Feature, levels = rev(FEATURE_ORDER))

facet_keys_B <- names(pct_rows)
b_facet_labels <- setNames(vapply(facet_keys_B, function(key) {
  parts <- pct_rows[[key]][1, c("Pair", "GeneList")]
  row <- chisq_summary[chisq_summary$Pair == parts$Pair & chisq_summary$GeneList == parts$GeneList, ]
  if (nrow(row) == 1) {
    sprintf("[%s] %s (p=%.3g%s)", parts$GeneList, parts$Pair, row$p_value, if (isTRUE(row$Simulated)) ", sim." else "")
  } else sprintf("[%s] %s", parts$GeneList, parts$Pair)
}, character(1)), facet_keys_B)
pct_long$FacetKey <- paste(pct_long$GeneList, pct_long$Pair)
pct_long$PairLabel <- factor(b_facet_labels[pct_long$FacetKey], levels = unname(b_facet_labels[facet_keys_B]))

panel_B <- ggplot(pct_long, aes(x = Dataset, y = Pct, fill = Feature)) +
  geom_col(width = 0.6) +
  facet_wrap(~ PairLabel, ncol = 4) +
  scale_fill_manual(values = FEATURE_COLORS, breaks = FEATURE_ORDER) +
  coord_flip() +
  labs(x = NULL, y = "Peaks (%)", fill = NULL, title = "B. Peak Annotation (background vs total, all pairs)") +
  theme_bw(base_size = 9) +
  theme(strip.text = element_text(size = 7),
        legend.position = "right", legend.key.size = unit(0.32, "cm"),
        legend.text = element_text(size = 7))

# --- Panel C: pair 전체 산점도 (20_run_cross_species_go_comparison.R의 pair_scatter_data 재사용) ---
label_pairs <- if (length(dataset_labels) >= 2) combn(dataset_labels, 2, simplify = FALSE) else list()
ds_a <- label_pairs[[1]][1]; ds_b <- label_pairs[[1]][2]
fdr_cutoff <- cross_cfg$fdr_cutoff %||% 0.05
thr <- -log10(fdr_cutoff)
class_levels <- c("concordant", "discordant", sprintf("%s-specific", ds_a), sprintf("%s-specific", ds_b))
class_colors <- setNames(c("#2166AC", "#B2182B", "#999999", "#4DAF4A"), class_levels)

sc_rows <- list()
for (pr in pairs) {
  sc_path <- file.path(output_dir, sprintf("pair_scatter_data_%s_%s_vs_%s_%s.csv", pr, ds_a, ds_b, ont))
  if (!file.exists(sc_path)) {
    message(sprintf("  [panel C] %s: pair_scatter_data 없음 — 건너뜀", pr))
    next
  }
  d <- read_source_csv(sc_path)
  d$Pair <- pr
  sc_rows[[pr]] <- d
}
sc_df <- bind_rows(sc_rows)
sc_df$Pair <- factor(sc_df$Pair, levels = pairs[pairs %in% names(sc_rows)])

panel_C <- ggplot(sc_df, aes(x = .data[[ds_a]], y = .data[[ds_b]], color = Class)) +
  geom_hline(yintercept = c(-thr, thr), linetype = "dashed", color = "grey75") +
  geom_vline(xintercept = c(-thr, thr), linetype = "dashed", color = "grey75") +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey50") +
  geom_point(alpha = 0.75, size = 1.3) +
  facet_wrap(~ Pair, ncol = 2, scales = "free") +
  scale_color_manual(values = class_colors, breaks = class_levels, name = NULL) +
  labs(x = sprintf("%s: sign(dir) x -log10(FDR)", ds_a),
       y = sprintf("%s: sign(dir) x -log10(FDR)", ds_b),
       title = sprintf("C. GO Term Concordance (%s, all pairs)", ont)) +
  theme_bw(base_size = 9) +
  theme(strip.text = element_text(size = 7),
        legend.position = "bottom", legend.key.size = unit(0.32, "cm"),
        legend.text = element_text(size = 7))

# --- Panel D: cross-species GO dot plot(candidate term 전체, cross_species_plot_data 재사용) ---
dp_path <- file.path(output_dir, sprintf("cross_species_plot_data_%s.csv", ont))
dp_df <- read_source_csv(dp_path)
term_rank <- dp_df %>% group_by(`GO ID`) %>% summarise(min_p = min(`Adjusted P-value`), .groups = "drop") %>%
  arrange(min_p)
top_ids <- head(term_rank$`GO ID`, top_n_terms)
dp_sub <- dp_df[dp_df$`GO ID` %in% top_ids, ]
term_order <- term_rank$`GO ID`[term_rank$`GO ID` %in% top_ids]
term_label_map <- setNames(
  vapply(term_order, function(id) {
    t <- dp_sub$`GO Term`[dp_sub$`GO ID` == id][1]
    if (nchar(t) > 45) paste0(substr(t, 1, 42), "...") else t
  }, character(1)),
  term_order
)
dp_sub$`GO Term (trunc)` <- factor(term_label_map[dp_sub$`GO ID`],
                                    levels = rev(unname(term_label_map[term_order])))

n_total_ids <- nrow(term_rank)
d_title <- if (length(top_ids) >= n_total_ids) {
  sprintf("D. Cross-Species GO Terms (%s, all %d terms)", ont, length(top_ids))
} else {
  sprintf("D. Cross-Species GO Terms (%s, top %d of %d)", ont, length(top_ids), n_total_ids)
}

panel_D <- ggplot(dp_sub, aes(x = Condition, y = `GO Term (trunc)`)) +
  geom_point(aes(size = `Gene Ratio`, color = `Signed -log10(FDR)`)) +
  scale_color_gradient2(low = down_color, mid = "grey85", high = up_color, midpoint = 0, name = "signed\n-log10(FDR)") +
  scale_size_continuous(name = "Gene\nRatio", range = c(1.5, 6)) +
  labs(x = NULL, y = NULL, title = d_title) +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        axis.text.y = element_text(size = 8),
        legend.key.size = unit(0.35, "cm"), legend.text = element_text(size = 7))

# --- 조합: 좌측 A/B/C 세로 배치(B/C는 이제 pair별 facet 그리드라 A보다 세로로 큼),
# 우측에 D(긴 dot plot) 배치, 논문 style 태그(A/B/C/D) 부여 ---
left_col <- (panel_A / panel_B / panel_C) + plot_layout(heights = c(0.5, 1.6, 1.2))
combined <- (left_col | panel_D) +
  plot_layout(widths = c(1, 1.15)) +
  plot_annotation(
    title = sprintf("Cross-Species ATAC-DA Comparison Summary (%s vs %s)",
                     dataset_labels[1], dataset_labels[2]),
    tag_levels = "A"
  ) &
  theme(plot.tag = element_text(face = "bold"))

# --- 재현성 표: 각 패널이 실제로 읽은 파일 + 그 파일이 어디서(어느 스크립트, 어느
# 원본 파일로부터) 만들어졌는지를 함께 기록한다 — 다른 곳에서 같은 그림을 재현하려면
# 이 표 하나로 "어떤 파일을 어떻게 가공했는지" 전부 추적 가능해야 한다는 요구사항
# 반영. 경로는 하드코딩 패턴이 아니라 이 실행에서 실제로 쓰인 pair/dataset 조합을
# 그대로 나열한다.
prov_rows <- list()
add_prov <- function(panel, title, direct_source, upstream) {
  prov_rows[[length(prov_rows) + 1]] <<- data.frame(
    Panel = panel, Title = title, `Direct Source (read by this script)` = direct_source,
    `Upstream Origin / Processing` = upstream, check.names = FALSE, stringsAsFactors = FALSE
  )
}

da_upstream_files <- unlist(lapply(dataset_labels, function(lbl) {
  file.path(project_cfgs[[lbl]]$output_dir, "pairwise", pairs, "final_da_results.csv")
}))
add_prov("A", "DA Peak Count",
         file.path(output_dir, "da_count_comparison.csv"),
         paste0("21_compare_da_counts.R output <- classify_da_peaks(padj_cutoff, log2fc_cutoff; ",
                "각 프로젝트 config의 da_analysis 값) 적용 대상 원본: ",
                paste(da_upstream_files, collapse = " | ")))

b_pair_gl <- do.call(rbind, lapply(pct_rows, function(d) d[1, c("Pair", "GeneList")]))
b_upstream_files <- unlist(lapply(seq_len(nrow(b_pair_gl)), function(i) {
  file.path(vapply(dataset_labels, function(lbl) project_cfgs[[lbl]]$output_dir, character(1)),
            "pairwise", b_pair_gl$Pair[i], sprintf("peak_annotation_%s.csv", b_pair_gl$GeneList[i]))
}))
add_prov("B", "Peak Annotation (background vs total, all pairs)",
         paste(c(file.path(output_dir, sprintf("peak_annotation_contingency_%s_%s.csv", b_pair_gl$Pair, b_pair_gl$GeneList)),
                 file.path(output_dir, "peak_annotation_chisq_summary.csv")), collapse = " | "),
         paste0("22_compare_peak_annotation.R output <- annotation 컬럼을 FEATURE_ORDER 카테고리로 ",
                "재분류 후 [dataset x category] contingency table + chisq.test(simulate.p.value 자동 대체); ",
                "background(전체 consensus peak)와 total(유의 DA peak)을 나란히 비교해 DA-specific 차이인지 ",
                "background 자체의 종간 차이인지 구분. 원본: ",
                paste(b_upstream_files, collapse = " | ")))

c_pairs_used <- names(sc_rows)
c_upstream_files <- unlist(lapply(c_pairs_used, function(pr) {
  file.path(vapply(dataset_labels, function(lbl) project_cfgs[[lbl]]$output_dir, character(1)),
            "pairwise", pr, sprintf("go_enrichment_%s_%s.csv", rep(c("up", "down"), each = length(dataset_labels)), ont))
}))
add_prov("C", "GO Term Concordance (all pairs)",
         paste(file.path(output_dir, sprintf("pair_scatter_data_%s_%s_vs_%s_%s.csv", c_pairs_used, ds_a, ds_b, ont)), collapse = " | "),
         paste0("20_run_cross_species_go_comparison.R output <- fdr_cutoff/fold_enrichment_cutoff로 필터링",
                if (toupper(ont) == "KEGG") "(KEGG는 organism prefix 제거 후 ID 정규화)" else "", ". 원본: ",
                paste(c_upstream_files, collapse = " | ")))

d_upstream_note <- sprintf(
  "20_run_cross_species_go_comparison.R의 common_strict/flip/exclusive candidate term 집합(%d개 term) <- 위 Panel C와 동일한 go_enrichment_{up,down}_%s.csv 전체(전 dataset x pair 조합)를 종합 비교",
  n_total_ids, ont)
add_prov("D", "Cross-Species GO Terms",
         file.path(output_dir, sprintf("cross_species_plot_data_%s.csv", ont)),
         d_upstream_note)

prov_df <- do.call(rbind, prov_rows)
prov_csv <- file.path(output_dir, "summary_figure_provenance.csv")
write.csv(prov_df, prov_csv, row.names = FALSE)
message(sprintf("[23_compose_summary_figure] provenance table saved: %s", prov_csv))

out_png <- file.path(output_dir, "summary_figure.png")
ggsave(out_png, plot = combined, width = 17, height = 17, dpi = 300, bg = "white")
message(sprintf("[23_compose_summary_figure] saved: %s", out_png))

out_pdf <- file.path(output_dir, "summary_figure.pdf")
ggsave(out_pdf, plot = combined, width = 17, height = 17, bg = "white")
message(sprintf("[23_compose_summary_figure] saved: %s", out_pdf))

message("\n[23_compose_summary_figure] Done.")
