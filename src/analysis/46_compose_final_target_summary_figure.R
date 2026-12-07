#!/usr/bin/env Rscript
# 46_compose_final_target_summary_figure.R
#
# 29(mouse 반전 후보)->42(concordant 필터+GO 멤버십)->44(tier)->45(gene 주석)->43(motif
# 개별확인) 전체 최종 후보 발굴 과정을 3-패널 종합 figure로 묶는다.
#   A: Funnel — 1505(mouse 반전) -> 1296(human anchor population 교집합) ->
#      322(RNA-concordant), 세로 막대(순차 부분집합 구조라 Venn/UpSet 대신 막대가
#      맞다고 확인함, 2026-09-02)
#   B: Tier 구성 — Tier1~4/0 유전자 수
#   C: 유전자 x headline motif 존재 매트릭스 — Tier1(전부) + Tier2(전부) +
#      Tier3 상위(motif 개수순 15개), tier 색상 row annotation
#
# 사용법: Rscript 46_compose_final_target_summary_figure.R <cross_dataset_config.yaml>

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(pheatmap)
  library(png)
  library(grid)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("Usage: Rscript 46_compose_final_target_summary_figure.R <cross_dataset_config.yaml>")
cross_cfg <- yaml::read_yaml(args[1])
output_dir <- cross_cfg$output_dir %||% stop("[FATAL] output_dir not set.")

anchor_key <- "human_Acute_1D_vs_Control"
rev_csv <- file.path(output_dir, sprintf("target_candidates_reversal_%s.csv", anchor_key))
conc_csv <- file.path(output_dir, "temporal_pattern_genes_human_Acute_1D_vs_Control_Promoter_up_rna_concordance.csv")
final_csv <- file.path(output_dir, "final_target_gene_table_annotated.csv")

rev  <- read.csv(rev_csv, check.names = FALSE, stringsAsFactors = FALSE)
conc <- read.csv(conc_csv, check.names = FALSE, stringsAsFactors = FALSE)
final_tbl <- read.csv(final_csv, check.names = FALSE, stringsAsFactors = FALSE)

n_rev <- nrow(rev)
n_anchor_overlap <- length(intersect(rev$human_symbol, conc$human_symbol))
n_concordant <- nrow(final_tbl)
message(sprintf("[46] Funnel: %d -> %d -> %d", n_rev, n_anchor_overlap, n_concordant))

# ── Panel A: Funnel ──
funnel_stages <- c("1. Mouse reversal\ncandidates", "2. ∩ human anchor\npopulation", "3. ∩ RNA-\nconcordant")
funnel_df <- data.frame(stage = factor(funnel_stages, levels = funnel_stages),
                         n = c(n_rev, n_anchor_overlap, n_concordant))
panel_a <- ggplot(funnel_df, aes(x = stage, y = n)) +
  geom_col(width = 0.55, fill = "#4575B4") +
  geom_text(aes(label = format(n, big.mark = ",")), vjust = -0.4, size = 3.4, fontface = "bold") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = "count", title = "A. Final Target Discovery Funnel") +
  theme_bw(base_size = 9) +
  theme(plot.title = element_text(face = "bold", size = 11))

# ── Panel B: Tier 구성 ──
tier_order <- c("1", "2", "3", "4", "0")
tier_labels <- c(`1` = "Tier1: mouse+persistent_up\n+concordant", `2` = "Tier2: mouse 4/4 반전",
                  `3` = "Tier3: motif≥5", `4` = "Tier4: GO 멤버십", `0` = "Tier0: baseline")
tier_colors <- c(`1` = "#D73027", `2` = "#FC8D59", `3` = "#FEE08B", `4` = "#91BFDB", `0` = "grey70")
tier_df <- final_tbl %>% dplyr::count(tier, name = "n_genes")
tier_df$tier <- as.character(tier_df$tier)
tier_df$label <- tier_labels[tier_df$tier]
tier_df$label <- factor(tier_df$label, levels = rev(tier_labels[tier_order]))
panel_b <- ggplot(tier_df, aes(x = label, y = n_genes, fill = tier)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = n_genes), hjust = -0.15, size = 3.2) +
  scale_fill_manual(values = tier_colors, guide = "none") +
  coord_flip(clip = "off") +
  labs(x = NULL, y = "n genes", title = "B. Tier Composition (n=322)") +
  theme_bw(base_size = 9) +
  theme(plot.title = element_text(face = "bold", size = 11),
        plot.margin = margin(5.5, 30, 5.5, 5.5))

# ── Panel C: 유전자 x headline motif 존재 매트릭스 ──
has_cols <- grep("^has_", colnames(final_tbl), value = TRUE)
t1 <- final_tbl[final_tbl$tier == 1, ]
t2 <- final_tbl[final_tbl$tier == 2, ]
t3 <- final_tbl[final_tbl$tier == 3, ]
t3 <- t3[order(-t3$n_headline_motifs_present), ][seq_len(min(15, nrow(t3))), ]
sel <- dplyr::bind_rows(t1, t2, t3)
message(sprintf("[46] Panel C 대상: Tier1=%d, Tier2=%d, Tier3(top)=%d, 합계=%d", nrow(t1), nrow(t2), nrow(t3), nrow(sel)))

mat <- as.matrix(sel[, has_cols])
mat <- matrix(as.numeric(mat), nrow = nrow(mat), dimnames = list(sel$human_symbol, sub("^has_", "", has_cols)))
ann_row <- data.frame(Tier = factor(sel$tier, levels = c("1", "2", "3")), row.names = sel$human_symbol)

heatmap_png <- file.path(output_dir, "final_target_summary_panelC_tmp.png")
png(heatmap_png, width = 1400, height = max(700, nrow(mat) * 22 + 250), res = 150)
pheatmap(
  mat, cluster_rows = FALSE, cluster_cols = FALSE,
  annotation_row = ann_row,
  annotation_colors = list(Tier = c(`1` = "#D73027", `2` = "#FC8D59", `3` = "#FEE08B")),
  color = c("grey95", "#2C7FB8"), legend_breaks = c(0, 1), legend_labels = c("absent", "present"),
  show_rownames = TRUE, show_colnames = TRUE, fontsize = 9, fontsize_row = 8,
  main = sprintf("C. Headline Motif Presence (Tier1+2+top Tier3, n=%d)", nrow(mat))
)
dev.off()

panel_c_img <- png::readPNG(heatmap_png)
panel_c <- patchwork::wrap_elements(grid::rasterGrob(panel_c_img, interpolate = TRUE))

# ── 합성 ──
top_row <- patchwork::wrap_plots(list(panel_a, panel_b), ncol = 2, widths = c(1, 1.2))
final_fig <- patchwork::wrap_plots(list(top_row, panel_c), ncol = 1, heights = c(1, 2.2))
final_fig <- final_fig + patchwork::plot_annotation(
  title = "Final Cross-Species Target Discovery Summary",
  subtitle = "A: mouse 반전 후보 → human 검증 → concordant로 좁힌다 | B: 증거별 tier | C: 상위 후보의 개별 motif 확인",
  theme = theme(plot.title = element_text(face = "bold", size = 14), plot.subtitle = element_text(size = 9))
)

out_png <- file.path(output_dir, "final_target_summary_figure.png")
out_pdf <- file.path(output_dir, "final_target_summary_figure.pdf")
ggsave(out_png, final_fig, width = 12, height = 13, bg = "white", dpi = 300, limitsize = FALSE)
ggsave(out_pdf, final_fig, width = 12, height = 13, bg = "white", limitsize = FALSE)
file.remove(heatmap_png)
message(sprintf("[46_compose_final_target_summary_figure] 저장: %s / %s", out_png, out_pdf))

# ── provenance ──
prov_df <- data.frame(
  Panel = c("A", "B", "C"),
  `Source File` = c(paste(c(rev_csv, conc_csv), collapse = " | "), final_csv, final_csv),
  Processing = c(
    "29번 mouse 반전 후보(1505) -> 31번 human anchor population(concordance CSV)과 human_symbol 교집합(1296) -> 45번 최종 concordant 테이블 행 수(322), 3단계 세로 막대 funnel",
    "45번 tier 컬럼 유전자 수 집계, 가로 막대",
    "45번 Tier1(전부)+Tier2(전부)+Tier3(motif 개수순 상위 15개) 유전자의 15개 headline motif has_* 컬럼, pheatmap(row annotation=tier)"
  ),
  check.names = FALSE, stringsAsFactors = FALSE
)
write.csv(prov_df, file.path(output_dir, "final_target_summary_figure_provenance.csv"), row.names = FALSE)

message("\n[46_compose_final_target_summary_figure] Done.")
