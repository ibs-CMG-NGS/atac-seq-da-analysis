#!/usr/bin/env Rscript
# 34_compose_anchor_discovery_figure.R
#
# human 전용 "anchor gene 발굴" 종합 figure. 30(temporal pattern)/31(ATAC-RNA
# concordance) 결과를 재사용한다.
#
# cross-species target matrix(29번, mouse+human 8조건)는 이 그림에서 제외 —
# 사용자 확인(2026-09-01): "추후 human-mouse cross species 결과 정리 때 활용".
#
# 레이아웃(3열, 사용자 확인 2026-09-01):
#   좌: (a) DA volcano / (b) Pattern class 크기 bar
#   중(좁게, 세로로 길게): (c)-(g) 패턴 클래스 5개 x [heatmap + mean±SE trend]
#   우: (h) ATAC vs RNA scatter(구간 음영, RNA 미검정 유전자 제외) /
#       (i) ATAC-RNA concordance stacked bar by pattern class(rna_untested 포함 4구간)
#
# 수정 이력(2026-09-01):
#   - heatmap: gene별 row-wise Z-score -> RAW signed -log10(FDR) (클래스가 절대
#     유의성으로 정의되므로 상대 정규화하면 클래스 간 구분이 무너짐)
#   - spaghetti(개별 유전자 궤적, 알파블렌딩) -> mean ± SE 트렌드로 교체 (스케일 차이로
#     개별 궤적은 패턴이 잘 안 보인다는 피드백)
#   - heatmap 색: 연속형 -> NS/p<0.05/p<0.01/p<0.001 4구간 범주화, viridis 팔레트
#   - heatmap 행 정렬: 값 기준 정렬(큰 단색 블록) -> hclust(dist) 기반 정렬(자연스럽게
#     섞인 패턴, 오름/내림차순 아님)
#   - concordance scatter: quadrant 대신 RNA 축 기준 3구간(concordant/atac-only/
#     discordant) 배경 음영 (x축(ATAC)은 이미 anchor에서 UP 고정 population이라
#     quadrant 구조가 없음)
#   - concordance 카테고리별 RNA log2FC histogram(i/j/k) -> ATAC-RNA concordance
#     stacked bar by pattern class(구버전 D)로 재교체(사용자 확인: 패턴 클래스별 분해가
#     RNA log2FC 분포보다 유용)
#
# 사용법: Rscript 34_compose_anchor_discovery_figure.R <cross_dataset_config.yaml>

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(RColorBrewer)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript 34_compose_anchor_discovery_figure.R <cross_dataset_config.yaml>")
cross_cfg <- yaml::read_yaml(args[1])
output_dir <- cross_cfg$output_dir %||% stop("[FATAL] output_dir not set.")
pairs <- cross_cfg$pairs
fdr_cutoff <- cross_cfg$fdr_cutoff %||% 0.05
thr <- -log10(fdr_cutoff)

datasets_cfg <- cross_cfg$datasets
project_cfgs <- lapply(datasets_cfg, function(d) yaml::read_yaml(d$config))
names(project_cfgs) <- vapply(datasets_cfg, function(d) d$label, character(1))
species_of <- setNames(vapply(names(project_cfgs), function(lbl) project_cfgs[[lbl]]$species, character(1)), names(project_cfgs))
human_label <- names(species_of)[species_of == "human"]

anchor_key <- "human_Acute_1D_vs_Control"
tm_csv   <- file.path(output_dir, sprintf("target_matrix_full_%s.csv", anchor_key))
pat_csv  <- file.path(output_dir, "temporal_pattern_genes_human_Acute_1D_vs_Control_Promoter_up.csv")
conc_csv <- file.path(output_dir, "temporal_pattern_genes_human_Acute_1D_vs_Control_Promoter_up_rna_concordance.csv")

tm   <- read.csv(tm_csv, check.names = FALSE, stringsAsFactors = FALSE)
pat  <- read.csv(pat_csv, check.names = FALSE, stringsAsFactors = FALSE)
conc <- read.csv(conc_csv, check.names = FALSE, stringsAsFactors = FALSE)
message(sprintf("[34_compose_anchor_discovery_figure] tm=%d, pattern=%d, concordance=%d rows",
                 nrow(tm), nrow(pat), nrow(conc)))

pattern_order <- c("acute1d_only", "acute_track_only", "intermittent_chronic_reopening",
                    "delayed_chronic_onset", "persistent_up")
pattern_order <- pattern_order[pattern_order %in% unique(pat$pattern_class)]
pattern_colors <- setNames(colorRampPalette(brewer.pal(max(3, min(length(pattern_order), 9)), "Set2"))(length(pattern_order)),
                            pattern_order)

# ── (a) DA volcano + (b) Pattern class size — 왼쪽 열 ──
anchor_da_path <- file.path(project_cfgs[[human_label]]$output_dir, "pairwise", "Acute_1D_vs_Control", "final_da_results.csv")
anchor_da <- read.csv(anchor_da_path, check.names = FALSE, stringsAsFactors = FALSE)
human_padj_cutoff  <- project_cfgs[[human_label]]$da_analysis$padj_cutoff %||% fdr_cutoff
human_lfc_cutoff   <- project_cfgs[[human_label]]$da_analysis$log2fc_cutoff %||% 0
up_color   <- project_cfgs[[human_label]]$plot_aesthetics$volcano$up_color   %||% "#FF5733"
down_color <- project_cfgs[[human_label]]$plot_aesthetics$volcano$down_color %||% "#3375FF"

anchor_da$Group <- with(anchor_da, ifelse(!is.na(padj) & padj < human_padj_cutoff & log2FoldChange >  human_lfc_cutoff, "UP",
                                    ifelse(!is.na(padj) & padj < human_padj_cutoff & log2FoldChange < -human_lfc_cutoff, "DOWN", "NS")))
n_peaks <- sum(anchor_da$Group != "NS")
n_genes <- nrow(tm)
n_promoter_up <- nrow(pat)
message(sprintf("[Panel a] %d peaks -> %d genes -> %d Promoter&UP", n_peaks, n_genes, n_promoter_up))

panel_a <- ggplot(anchor_da, aes(x = log2FoldChange, y = -log10(pmax(padj, 1e-300)), color = Group)) +
  geom_point(size = 0.5, alpha = 0.4) +
  geom_vline(xintercept = c(-human_lfc_cutoff, human_lfc_cutoff), linetype = "dashed", color = "grey50", linewidth = 0.3) +
  geom_hline(yintercept = -log10(human_padj_cutoff), linetype = "dashed", color = "grey50", linewidth = 0.3) +
  scale_color_manual(values = c(UP = up_color, DOWN = down_color, NS = "grey75"), guide = "none") +
  labs(x = "log2FoldChange", y = "-log10(padj)",
       title = "a. human Acute_1D_vs_Control DA Peaks",
       subtitle = sprintf("UP=%d, DOWN=%d, NS=%d", sum(anchor_da$Group == "UP"), sum(anchor_da$Group == "DOWN"), sum(anchor_da$Group == "NS"))) +
  theme_bw(base_size = 9) +
  theme(plot.title = element_text(face = "bold", size = 10.5), plot.subtitle = element_text(size = 7.5))

size_df <- pat[pat$pattern_class %in% pattern_order, ] %>% dplyr::count(pattern_class, name = "n_genes")
size_df$pattern_class <- factor(size_df$pattern_class, levels = pattern_order)
size_df <- size_df[order(size_df$pattern_class), ]
panel_b <- ggplot(size_df, aes(x = reorder(pattern_class, n_genes), y = n_genes, fill = pattern_class)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = n_genes), hjust = -0.15, size = 2.6) +
  scale_fill_manual(values = pattern_colors, guide = "none") +
  coord_flip(clip = "off") +
  labs(x = NULL, y = "n genes", title = "b. Pattern Class Size") +
  theme_bw(base_size = 8) +
  theme(plot.title = element_text(face = "bold", size = 10),
        plot.margin = margin(5.5, 18, 5.5, 5.5))

funnel_stages <- c("1. Significant\nDA peaks", "2. Unique\ngenes", "3. Promoter\n& UP")
funnel_df <- data.frame(stage = factor(funnel_stages, levels = funnel_stages),
                         n = c(n_peaks, n_genes, n_promoter_up))
panel_funnel <- ggplot(funnel_df, aes(x = stage, y = n)) +
  geom_col(width = 0.55, fill = "#4575B4") +
  geom_text(aes(label = format(n, big.mark = ",")), vjust = -0.4, size = 2.8, fontface = "bold") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = "count",
       title = "Anchor Population Narrowing",
       subtitle = sprintf("FDR<%.2g & |log2FC|>=%.3g -> peak-to-gene -> Promoter&UP", human_padj_cutoff, human_lfc_cutoff)) +
  theme_bw(base_size = 8) +
  theme(plot.title = element_text(face = "bold", size = 9), plot.subtitle = element_text(size = 6),
        axis.text.x = element_text(size = 6.5))

left_col <- patchwork::wrap_plots(list(panel_a, panel_funnel, panel_b), ncol = 1, heights = c(1.3, 1, 1))

# ── (c)-(g): 패턴 클래스별 heatmap + mean±SE trend — 가운데 열(좁게) ──
human_cols <- paste0("human::", pairs, "__signed")

# 주의(2026-09-01): heatmap은 gene별 row-wise Z-score가 아니라 RAW signed -log10(FDR)를
# 쓴다 — 클래스가 절대 유의성(UP/DOWN/NS, thr 기준)으로 정의되므로 상대 정규화를 하면
# "4개 조건 내내 유의 UP"과 "1개 조건만 유의 UP"이 시각적으로 구분되지 않는 문제가 있었다.
# spaghetti(개별 궤적)는 클래스별 y축 스케일이 달라 패턴이 잘 안 보인다는 피드백으로
# mean ± SE 트렌드로 교체했다(수정 전 panel_b와 동일 관례).
# 색 스케일(2026-09-01 추가 수정): 연속형 gradient 대신 통상적인 유의성 구간
# (NS/p<0.05/p<0.01/p<0.001, 이 population엔 음수가 없어 DOWN 구간 불필요)으로 범주화하고
# viridis 팔레트 사용 — 사용자 확인.
sig_breaks <- c(-Inf, thr, 2, 3, Inf)
sig_labels <- c("NS", "p<0.05", "p<0.01", "p<0.001")

build_class_block <- function(pc, tag, color) {
  sub <- pat[pat$pattern_class == pc, ]
  mat <- as.matrix(sub[, human_cols])
  colnames(mat) <- pairs
  rownames(mat) <- make.unique(sub$human_symbol)
  # 정렬(2026-09-01 재수정): 값(또는 bin) 기준 오름/내림차순 정렬은 큰 단색 사각 블록만
  # 만들어 부자연스럽다는 피드백 — 대신 hierarchical clustering(전체 4개 조건의 유사도
  # 기준)으로 정렬해, 비슷한 유전자끼리는 가깝게 배치하되 완전한 단조 정렬은 아닌
  # 자연스럽게 섞인 줄무늬 패턴이 되도록 한다.
  ord <- tryCatch(stats::hclust(stats::dist(mat))$order, error = function(e) order(-mat[, 1]))
  mat_ord <- mat[ord, , drop = FALSE]

  hm_long <- as.data.frame(as.table(mat_ord))
  colnames(hm_long) <- c("Gene", "Pair", "Signed")
  hm_long$Gene <- factor(hm_long$Gene, levels = rownames(mat_ord))
  hm_long$Pair <- factor(hm_long$Pair, levels = pairs)
  hm_long$SigBin <- cut(hm_long$Signed, breaks = sig_breaks, labels = sig_labels, right = FALSE)
  p_hm <- ggplot(hm_long, aes(x = Pair, y = Gene, fill = SigBin)) +
    geom_tile() +
    scale_fill_viridis_d(name = "FDR", drop = FALSE) +
    labs(x = NULL, y = NULL, title = sprintf("%s. %s (n=%d)", tag, pc, nrow(mat_ord))) +
    theme_minimal(base_size = 7) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          plot.title = element_text(face = "bold", size = 8, color = color),
          legend.key.size = unit(0.25, "cm"), legend.text = element_text(size = 5.5),
          legend.title = element_text(size = 5.5))

  n_gene <- nrow(mat_ord)
  trend_df <- data.frame(
    pair_idx = seq_along(pairs),
    mean_signed = colMeans(mat_ord, na.rm = TRUE),
    se_signed = apply(mat_ord, 2, function(v) sd(v, na.rm = TRUE) / sqrt(sum(!is.na(v))))
  )
  p_tr <- ggplot(trend_df, aes(x = pair_idx, y = mean_signed)) +
    geom_hline(yintercept = c(-thr, thr), linetype = "dashed", color = "grey70", linewidth = 0.3) +
    geom_hline(yintercept = 0, color = "grey40", linewidth = 0.3) +
    geom_ribbon(aes(ymin = mean_signed - se_signed, ymax = mean_signed + se_signed), fill = color, alpha = 0.25) +
    geom_line(color = color, linewidth = 1) +
    geom_point(color = color, size = 1.4) +
    scale_x_continuous(breaks = seq_along(pairs), labels = pairs, expand = expansion(add = 0.15)) +
    labs(x = NULL, y = "mean ± SE") +
    theme_bw(base_size = 7) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 5.5))

  list(hm = p_hm, tr = p_tr)
}

class_tags <- letters[3:(2 + length(pattern_order))]
class_blocks <- Map(function(pc, tag) build_class_block(pc, tag, pattern_colors[[pc]]), pattern_order, class_tags)
flat_mid <- unlist(lapply(class_blocks, function(b) list(b$hm, b$tr)), recursive = FALSE)
mid_col <- patchwork::wrap_plots(flat_mid, ncol = 1, heights = rep(c(1.6, 1), length(class_blocks)))

# ── (h)-(k): ATAC vs RNA concordance — 오른쪽 열 ──
anchor_conc_col   <- "concordance_Acute_1D_vs_Control"
anchor_tested_col <- "rna_tested_Acute_1D_vs_Control"
conc_levels_scatter <- c("concordant", "discordant_atac_only", "discordant_opposite")
conc_colors <- c(concordant = "#2E8B57", discordant_atac_only = "#8C8C8C",
                  discordant_opposite = "#D62728", rna_untested = "#F0E442")

scatter_df <- conc[conc[[anchor_tested_col]] == TRUE, ]
scatter_df$rna_signed_anchor <- scatter_df[["rna_signed_Acute_1D_vs_Control"]]
scatter_df$concordance_anchor <- factor(scatter_df[[anchor_conc_col]], levels = conc_levels_scatter)
scatter_df <- scatter_df[!is.na(scatter_df$concordance_anchor), ]
message(sprintf("[Panel h] RNA-tested anchor 유전자: %d (concordant=%d, atac_only=%d, opposite=%d)",
                 nrow(scatter_df), sum(scatter_df$concordance_anchor == "concordant"),
                 sum(scatter_df$concordance_anchor == "discordant_atac_only"),
                 sum(scatter_df$concordance_anchor == "discordant_opposite")))

y_max <- max(abs(scatter_df$rna_signed_anchor), thr * 1.2, na.rm = TRUE)
panel_h <- ggplot(scatter_df, aes(x = anchor_signed, y = rna_signed_anchor, color = concordance_anchor)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = thr, ymax = Inf, fill = conc_colors["concordant"], alpha = 0.08) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -thr, ymax = thr, fill = conc_colors["discordant_atac_only"], alpha = 0.10) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = -thr, fill = conc_colors["discordant_opposite"], alpha = 0.08) +
  geom_hline(yintercept = c(-thr, thr), linetype = "dashed", color = "grey50", linewidth = 0.3) +
  geom_point(size = 0.8, alpha = 0.65) +
  scale_color_manual(values = conc_colors, name = "ATAC-RNA", guide = "none") +
  coord_cartesian(ylim = c(-y_max, y_max)) +
  labs(x = "ATAC signed -log10(FDR)\n(human Acute_1D)", y = "RNA signed -log10(FDR)\n(human Acute_1D)",
       title = "h. ATAC vs RNA (RNA-tested anchor genes)",
       subtitle = "배경 음영 = concordant(위) / atac-only(중간) / discordant(아래) 구간") +
  theme_bw(base_size = 8) +
  theme(plot.title = element_text(face = "bold", size = 9.5), plot.subtitle = element_text(size = 6.5))

# ── i: ATAC-RNA concordance stacked bar by pattern class (rna_untested 포함 4구간) ──
conc_levels_bar <- c("concordant", "discordant_atac_only", "discordant_opposite", "rna_untested")
conc_in_scope <- conc[conc$pattern_class %in% pattern_order, ]
cross_tbl <- as.data.frame(table(pattern_class = conc_in_scope$pattern_class, concordance_class = conc_in_scope[[anchor_conc_col]]))
colnames(cross_tbl) <- c("pattern_class", "concordance_class", "n_genes")
cross_tbl <- cross_tbl[cross_tbl$n_genes > 0, ]
cross_tbl$pattern_class <- factor(cross_tbl$pattern_class, levels = pattern_order)
cross_tbl$concordance_class <- factor(cross_tbl$concordance_class, levels = conc_levels_bar)

panel_i <- ggplot(cross_tbl, aes(x = pattern_class, y = n_genes, fill = concordance_class)) +
  geom_col(position = "fill", width = 0.75) +
  scale_fill_manual(values = conc_colors, name = "ATAC-RNA") +
  scale_y_continuous(labels = scales::percent) +
  labs(x = NULL, y = "Proportion", title = "i. ATAC-RNA Concordance by Pattern Class") +
  theme_bw(base_size = 8) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 6.5),
        plot.title = element_text(face = "bold", size = 9.5),
        legend.text = element_text(size = 6), legend.key.size = unit(0.32, "cm"))

right_col <- patchwork::wrap_plots(list(panel_h, panel_i), ncol = 1, heights = c(1.4, 1))

# ── 합성: 좌(volcano+funnel+size) | 중(패턴 클래스, 좁게) | 우(concordance) ──
final_fig <- patchwork::wrap_plots(list(left_col, mid_col, right_col), ncol = 3, widths = c(1.3, 1, 1.3))
final_fig <- final_fig + patchwork::plot_annotation(
  title = "Human Anchor Gene Discovery: Acute_1D_vs_Control (Promoter & UP)",
  theme = theme(plot.title = element_text(face = "bold", size = 13))
)

out_png <- file.path(output_dir, "anchor_discovery_figure.png")
out_pdf <- file.path(output_dir, "anchor_discovery_figure.pdf")
fig_height <- max(11, 2.6 * length(class_blocks) + 2)
ggsave(out_png, final_fig, width = 15, height = fig_height, bg = "white", dpi = 300, limitsize = FALSE)
ggsave(out_pdf, final_fig, width = 15, height = fig_height, bg = "white", limitsize = FALSE)
message(sprintf("[34_compose_anchor_discovery_figure] 저장: %s / %s (height=%.1f)", out_png, out_pdf, fig_height))

# ── provenance ──
prov_df <- data.frame(
  Panel = c("a", "funnel", "b", "c-g", "h", "i"),
  `Source File` = c(
    anchor_da_path,
    paste(c(anchor_da_path, tm_csv, pat_csv), collapse = " | "),
    pat_csv, pat_csv, conc_csv, conc_csv
  ),
  Processing = c(
    sprintf("human Acute_1D final_da_results.csv 전체 peak, padj<%.2g & log2FC 기준 UP/DOWN/NS 색상 volcano plot", human_padj_cutoff),
    sprintf("padj<%.2g & |log2FC|>=%.3g peak 수(%d) -> 29번 target_matrix_full 행 수(peak-to-gene 대표값, %d) -> 30번 Promoter&UP 행 수(%d), 3단계 세로 막대 funnel",
            human_padj_cutoff, human_lfc_cutoff, n_peaks, n_genes, n_promoter_up),
    "30번 pattern_class별 유전자 수 집계, bar",
    "패턴 클래스별 human 4조건 RAW signed -log10(FDR) 값(z-score 아님)을 NS/p<0.05/p<0.01/p<0.001 4구간으로 범주화(cut), viridis discrete 팔레트 heatmap + mean±SE 트렌드 페어(±thr 점선 포함); 행 정렬은 값 기준 오름/내림차순이 아니라 hclust(dist(4조건 raw signed 값))로 정렬 — 단색 블록이 아닌 자연스럽게 섞인 패턴",
    "31번 anchor(Acute_1D) 중 rna_tested==TRUE인 유전자만, ATAC signed(anchor_signed) vs RNA signed(rna_signed_Acute_1D_vs_Control) 산점도, concordant/atac-only/discordant 3구간 배경 음영(quadrant 대신 — ATAC축은 이미 anchor에서 UP 고정 population이라 quadrant 구조가 없음)",
    "31번 anchor(Acute_1D) concordance 라벨(rna_untested 포함 4구간) x pattern_class 교차표, stacked proportion bar"
  ),
  check.names = FALSE, stringsAsFactors = FALSE
)
write.csv(prov_df, file.path(output_dir, "anchor_discovery_figure_provenance.csv"), row.names = FALSE)

message("\n[34_compose_anchor_discovery_figure] Done.")
