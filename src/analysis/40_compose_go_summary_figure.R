#!/usr/bin/env Rscript
# 40_compose_go_summary_figure.R
#
# 36(패턴 클래스 GO)/37(concordance GO + Jaccard)/38(gene-level 교차 GO) 결과를 하나의
# 논리적 흐름을 가진 4-패널 종합 figure로 합성한다. 계산은 새로 하지 않고 이미 저장된
# CSV를 재사용해 시각화만 다시 구성한다(35번 motif 종합 figure와 동일한 관례).
#
# 논리 흐름(위->아래):
#   A: 5개 시간 패턴 클래스는 생물학적으로 무엇을 하는가 (36번)
#   B: concordance 3분류(실제 전사로 이어지는지)는 생물학적으로 무엇을 하는가 (37 Step1)
#   C: A와 B의 gene-level 직접 교집합은 실제로 무엇을 하는가 (38번) — 결론
#
# (2026-09-02 수정: 원래 있던 "A/B 간접 Jaccard 교차" 패널을 제거했다 — D(직접 교차)가
# 이미 있는 상황에서 간접 신호는 더 약하고, Jaccard 수치 자체도 추상적이라 직관적이지
# 않다는 사용자 피드백. Jaccard 계산은 여전히 37번이 만들고 8번 fig-atlas 번들에
# 원본 데이터로 남아있다 — 이 요약 figure에서만 뺐다.)
#
# 사용법: Rscript 40_compose_go_summary_figure.R <cross_dataset_config.yaml>

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("Usage: Rscript 40_compose_go_summary_figure.R <cross_dataset_config.yaml>")
cross_cfg <- yaml::read_yaml(args[1])
output_dir <- cross_cfg$output_dir %||% stop("[FATAL] output_dir not set.")
go_dir <- file.path(output_dir, "pattern_class_go")

pval_cut <- 0.05
qval_cut <- 0.25

pattern_order <- c("acute1d_only", "acute_track_only", "intermittent_chronic_reopening",
                    "delayed_chronic_onset", "persistent_up")
conc_levels <- c("concordant", "discordant_atac_only", "discordant_opposite")
cross_classes <- c("acute1d_only", "intermittent_chronic_reopening", "delayed_chronic_onset")
cross_conc    <- c("concordant", "discordant_atac_only")

# 축 라벨에 GO 입력 유전자 수(n=)를 항상 같이 표기 — 클래스/조합별 표본 크기가 크게
# 달라(343~3082) 통계적 무게가 다르므로 dot plot만 봐서는 이걸 알 수 없다는 피드백.
pat_csv  <- file.path(output_dir, "temporal_pattern_genes_human_Acute_1D_vs_Control_Promoter_up.csv")
conc_csv <- file.path(output_dir, "temporal_pattern_genes_human_Acute_1D_vs_Control_Promoter_up_rna_concordance.csv")
pat_df  <- read.csv(pat_csv, check.names = FALSE, stringsAsFactors = FALSE)
conc_df <- read.csv(conc_csv, check.names = FALSE, stringsAsFactors = FALSE)
conc_col <- "concordance_Acute_1D_vs_Control"
tested_col <- "rna_tested_Acute_1D_vs_Control"
conc_pool_df <- conc_df[conc_df[[tested_col]] == TRUE, ]

pattern_n <- setNames(sapply(pattern_order, function(pc) length(unique(pat_df$human_symbol[pat_df$pattern_class == pc]))), pattern_order)
conc_n <- setNames(sapply(conc_levels, function(cl) sum(conc_pool_df[[conc_col]] == cl, na.rm = TRUE)), conc_levels)
combo_order_n <- unlist(lapply(cross_classes, function(pc) paste0(pc, "_x_", cross_conc)))
combo_n <- setNames(sapply(combo_order_n, function(lbl) {
  parts <- regmatches(lbl, regexpr("_x_(concordant|discordant_atac_only)$", lbl))
  cl <- sub("^_x_", "", parts)
  pc <- sub(sprintf("_x_%s$", cl), "", lbl)
  sum(conc_df$pattern_class == pc & conc_df[[conc_col]] == cl, na.rm = TRUE)
}), combo_order_n)

build_bubble <- function(combined, class_col, class_levels, title, subtitle, n_map, top_n = 5) {
  sig <- combined %>% dplyr::filter(p.adjust <= pval_cut, qvalue <= qval_cut)
  if (nrow(sig) == 0) return(NULL)
  top <- sig %>% dplyr::group_by(.data[[class_col]]) %>% dplyr::arrange(p.adjust) %>%
    dplyr::slice_head(n = top_n) %>% dplyr::ungroup()
  term_order <- unique(top$Description)
  # 2026-09-02 수정: 이전엔 combined(비유의 term 포함 전체)에서 term_order만 필터해
  # 유의하지 않은 칸도 옅은 점으로 그렸다 — sig(p.adjust<=pval_cut & qvalue<=qval_cut
  # 통과분)만 남겨서, 유의하지 않은 클래스/조합 칸은 아예 빈칸으로 둔다(사용자 확인:
  # "실제로 유의한 것만 남기고 단순화").
  plot_df <- sig %>%
    dplyr::filter(Description %in% term_order) %>%
    dplyr::group_by(.data[[class_col]], Description) %>%
    dplyr::slice_min(p.adjust, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      GeneRatioNum = sapply(strsplit(GeneRatio, "/"), function(x) as.numeric(x[1]) / as.numeric(x[2])),
      Description = factor(Description, levels = rev(term_order)),
      ClassF = factor(.data[[class_col]], levels = class_levels)
    )
  class_labels <- setNames(sprintf("%s\n(n=%d)", class_levels, n_map[class_levels]), class_levels)
  ggplot(plot_df, aes(x = ClassF, y = Description, size = GeneRatioNum, color = -log10(p.adjust))) +
    geom_point() +
    scale_size_continuous(name = "GeneRatio", range = c(0.8, 5)) +
    scale_color_viridis_c(name = "-log10\n(p.adj)") +
    scale_x_discrete(labels = class_labels) +
    labs(x = NULL, y = NULL, title = title, subtitle = subtitle) +
    theme_bw(base_size = 8) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 6.5),
          axis.text.y = element_text(size = 6),
          plot.title = element_text(face = "bold", size = 9.5),
          plot.subtitle = element_text(size = 6.5),
          legend.key.size = unit(0.3, "cm"), legend.text = element_text(size = 6), legend.title = element_text(size = 6))
}

# ── Panel A: 패턴 클래스 GO (36번) ──
pc_files <- file.path(go_dir, sprintf("pattern_class_%s_BP.csv", pattern_order))
pc_combined <- dplyr::bind_rows(Map(function(f, pc) {
  if (!file.exists(f)) return(NULL)
  d <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE); d$pattern_class <- pc; d
}, pc_files, pattern_order))
panel_a <- build_bubble(pc_combined, "pattern_class", pattern_order,
                         "A. What do the 5 temporal pattern classes do?", "36수: pattern_class GO(BP)", pattern_n)

# ── Panel B: concordance GO (37 Step1) ──
conc_files <- file.path(go_dir, sprintf("concordance_%s_BP.csv", conc_levels))
conc_combined <- dplyr::bind_rows(Map(function(f, cl) {
  if (!file.exists(f)) return(NULL)
  d <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE); d$concordance_class <- cl; d
}, conc_files, conc_levels))
panel_b <- build_bubble(conc_combined, "concordance_class", conc_levels,
                         "B. What does each concordance category do?", "37수 Step1: concordance GO(BP)", conc_n)

# Jaccard 교차(37 Step2)는 계산은 유효하지만(8번 fig-atlas 번들에 원본 데이터로 보존),
# summary figure에서는 제외한다 — 사용자 확인(2026-09-02): "D가 있는 상황에서 C는 D보다
# 약한 간접 신호이고, 결과 자체(Jaccard 수치)도 추상적이라 직관적이지 않음".

# ── Panel D: gene-level 교차 GO (38번) — 직접 확인 ──
cross_files <- list.files(go_dir, pattern = "^cross_.*_BP\\.csv$", full.names = TRUE)
cross_labels <- sub("^cross_(.*)_BP\\.csv$", "\\1", basename(cross_files))
combo_order <- unlist(lapply(cross_classes, function(pc) paste0(pc, "_x_", cross_conc)))
cross_combined <- dplyr::bind_rows(Map(function(f, label) {
  d <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE); d$combo <- label; d
}, cross_files, cross_labels))
panel_c <- build_bubble(cross_combined, "combo", combo_order,
                         "C. Direct gene-level intersection: what does A ∩ B actually do?",
                         "38수: pattern_class ∩ concordance, 직접 GO(BP). 큰 3개 클래스 x concordant/atac_only만 포함 — 나머지는 표본 부족으로 제외",
                         combo_n)

# ── 합성 ──
top_row <- patchwork::wrap_plots(list(panel_a, panel_b), ncol = 2, widths = c(1, 0.75))
final_fig <- patchwork::wrap_plots(list(top_row, panel_c), ncol = 1, heights = c(1.6, 1.6))
final_fig <- final_fig + patchwork::plot_annotation(
  title = "GO(BP) Summary: Pattern Class × ATAC-RNA Concordance",
  subtitle = "A/B로 두 축을 따로 보고 → C로 gene-level 직접 교집합 확인 (간접 term-level 교차는 8번 번들 참고)",
  theme = theme(plot.title = element_text(face = "bold", size = 13), plot.subtitle = element_text(size = 9))
)

out_png <- file.path(go_dir, "go_summary_figure.png")
out_pdf <- file.path(go_dir, "go_summary_figure.pdf")
ggsave(out_png, final_fig, width = 13, height = 11, bg = "white", dpi = 300, limitsize = FALSE)
ggsave(out_pdf, final_fig, width = 13, height = 11, bg = "white", limitsize = FALSE)
message(sprintf("[40_compose_go_summary_figure] 저장: %s / %s", out_png, out_pdf))

prov_df <- data.frame(
  Panel = c("A", "B", "C"),
  `Source File` = c(paste(pc_files, collapse = " | "), paste(conc_files, collapse = " | "),
                     paste(cross_files, collapse = " | ")),
  Processing = c(
    "36번 pattern_class GO 원본 5개 CSV 결합, top5/class(p.adjust<=0.05,qvalue<=0.25) 합집합 bubble, 축 라벨에 GO 입력 유전자 수(n=) 표기",
    "37번 Step1 concordance GO 원본 3개 CSV 결합, top5/category bubble, 축 라벨에 n= 표기",
    "38번 gene-level 교차 GO 원본 6개 CSV 결합, top5/combo bubble, 축 라벨에 교집합 유전자 수(n=) 표기. (구 Panel C: 37번 Step2 Jaccard 교차 — summary figure에서 제외, 8번 fig-atlas 번들에 원본 데이터로 보존)"
  ),
  check.names = FALSE, stringsAsFactors = FALSE
)
write.csv(prov_df, file.path(go_dir, "go_summary_figure_provenance.csv"), row.names = FALSE)

message("\n[40_compose_go_summary_figure] Done.")
