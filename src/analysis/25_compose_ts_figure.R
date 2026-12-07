#!/usr/bin/env Rscript
# 25_compose_ts_figure.R
#
# 한 프로젝트의 masigpro time-series variant(예: "chronic" = Control/Chronic_24H/
# Chronic_48H) 결과를 RNA-seq 쪽 reference figure(a. 유의 gene 수 bar, b. 두 pair
# 간 Venn overlap, c. Common DEG heatmap, d~o. cluster별 heatmap+pattern+GO+KEGG)와
# 동일한 구성으로 조합한다. 10c_run_masigpro_timeseries.R/09_peak_overlap.R이 이미
# 저장해 둔 source 파일만 재사용(재계산 없음), 단 Common DEG heatmap(panel c)의 VST는
# 이 스크립트에서 새로 계산한다(기존 스크립트 어디에도 "common peak만의 3그룹 VST"가
# 저장되어 있지 않기 때문 — 유일한 예외).
#
# 패널 매핑:
#   a. Significant peak 수 bar (해당 variant의 두 non-control pair, final_da_results.csv)
#   b. Venn(두 pair overlap) — 09_peak_overlap.R이 이미 렌더링한 PNG를 그대로 삽입
#      (VennDiagram 패키지는 ggplot 객체가 아니라 재계산 대신 원본 그림 재사용)
#   c. Common DEG heatmap — peak_membership_matrix.csv에서 두 pair 모두 TRUE인 peak만
#      추려 이 스크립트가 VST 새로 계산 후 z-score heatmap(공통 peak이 0개면 빈 패널)
#   d-o. masigpro cluster별: heatmap+pattern(time_series_significant_peaks.csv의 저장된
#      샘플값 재사용) / Clustered GO dot plot(go_termcluster_masigpro_cluster_{k}_BP.csv)
#      / KEGG barplot(masigpro_cluster_{k}_KEGG.csv) — 클러스터 수만큼 행 반복
#
# 일부 클러스터는 GO/KEGG 소스 파일이 아예 없을 수 있다(유의 term 없음) — 그 경우
# 해당 서브패널만 "데이터 없음" 플레이스홀더로 대체하고 나머지는 정상 출력한다.
#
# 사용법: Rscript 25_compose_ts_figure.R <config_path> <variant_label>
#   예) Rscript 25_compose_ts_figure.R configs/config_2026-ljh-hiy-human-atac.yaml chronic

suppressPackageStartupMessages({
  library(yaml)
  library(ggplot2)
  library(dplyr)
  library(patchwork)
  library(DESeq2)
  library(png)
  library(grid)
})

`%||%` <- function(x, y) if (is.null(x)) y else x
source("src/utils/load_data.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript 25_compose_ts_figure.R <config_path> <variant_label>")
}
config_path   <- args[1]
variant_label <- args[2]

config <- yaml::read_yaml(config_path)
project_dir <- config$output_dir

ms_cfg <- config$timecourse$masigpro
variants_cfg <- ms_cfg$variants
variant <- Filter(function(v) identical(v$label, variant_label), variants_cfg)
if (length(variant) == 0) stop(sprintf("[FATAL] variant '%s' not found in timecourse.masigpro.variants", variant_label))
include_groups <- variant[[1]]$include_groups
non_control_groups <- setdiff(include_groups, "Control")
if (length(non_control_groups) != 2) {
  stop("[FATAL] 이 스크립트는 variant당 non-control 그룹이 정확히 2개(pair)인 경우만 지원합니다.")
}
pairs <- paste0(non_control_groups, "_vs_Control")

padj_cutoff <- config$da_analysis$padj_cutoff   %||% 0.05
lfc_cutoff  <- config$da_analysis$log2fc_cutoff %||% 1.0
up_color    <- config$plot_aesthetics$volcano$up_color   %||% "#FF5733"
down_color  <- config$plot_aesthetics$volcano$down_color %||% "#3375FF"
dot_low     <- config$plot_aesthetics$dotplot$low_color  %||% "#FFC300"
dot_high    <- config$plot_aesthetics$dotplot$high_color %||% "#C70039"

ts_dir <- file.path(project_dir, "time_series", variant_label)
mc_dir <- file.path(project_dir, "multi_comparison")
out_dir <- ts_dir

message(sprintf("[25_compose_ts_figure] variant=%s, pairs=%s", variant_label, paste(pairs, collapse = ", ")))

read_csv_safe <- function(path) {
  if (!file.exists(path)) return(NULL)
  d <- tryCatch(read.csv(path, check.names = FALSE, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(d) || nrow(d) == 0) return(NULL)
  d
}
blank_panel <- function(title, msg = "no data") {
  ggplot() + annotate("text", x = 0, y = 0, label = msg, size = 3.2, color = "grey50") +
    labs(title = title) + theme_void(base_size = 9) +
    theme(plot.title = element_text(size = 9, face = "plain"))
}

prov_rows <- list()
add_prov <- function(panel, title, source_paths, processing) {
  status <- vapply(source_paths, function(p) if (file.exists(p)) "OK" else "MISSING (blank panel로 대체)", character(1))
  prov_rows[[length(prov_rows) + 1]] <<- data.frame(
    Panel = panel, Title = title, `Source File` = source_paths, Status = status,
    Processing = processing, check.names = FALSE, stringsAsFactors = FALSE
  )
}

# ─────────────────────── a. Significant peak 수 bar ───────────────────────
count_rows <- list()
for (pr in pairs) {
  path <- file.path(project_dir, "pairwise", pr, "final_da_results.csv")
  da <- read_csv_safe(path)
  if (is.null(da)) next
  sets <- classify_da_peaks(da, padj_cutoff = padj_cutoff, lfc_cutoff = lfc_cutoff)
  count_rows[[pr]] <- data.frame(Pair = pr, Direction = c("UP", "DOWN"),
                                  N = c(length(sets$up), length(sets$down)))
}
add_prov("a", "Significant Peak Count",
         file.path(project_dir, "pairwise", pairs, "final_da_results.csv"),
         sprintf("classify_da_peaks(padj_cutoff=%s, lfc_cutoff=%s)", padj_cutoff, lfc_cutoff))

if (length(count_rows) > 0) {
  count_df <- bind_rows(count_rows)
  count_df$Pair <- factor(count_df$Pair, levels = pairs)
  count_df$SignedN <- ifelse(count_df$Direction == "UP", count_df$N, -count_df$N)
  count_df$Direction <- factor(count_df$Direction, levels = c("UP", "DOWN"))
  panel_a <- ggplot(count_df, aes(x = Pair, y = SignedN, fill = Direction)) +
    geom_col(width = 0.6) +
    geom_hline(yintercept = 0, color = "grey30") +
    geom_text(aes(label = N, vjust = ifelse(Direction == "UP", -0.3, 1.1)), size = 3) +
    scale_fill_manual(values = c(UP = up_color, DOWN = down_color)) +
    labs(x = NULL, y = "# significant peaks", title = "a. Significant Peaks", fill = NULL) +
    theme_bw(base_size = 10) +
    theme(axis.text.x = element_text(angle = 20, hjust = 1))
} else {
  panel_a <- blank_panel("a. Significant Peaks")
}

# ─────────────────────── b. Venn (기존 렌더링 PNG 재사용) ───────────────────────
venn_path <- file.path(mc_dir, sprintf("venn_%s_%s.png", pairs[1], pairs[2]))
add_prov("b", "Venn Overlap", venn_path,
         "09_peak_overlap.R이 VennDiagram 패키지로 이미 렌더링한 PNG를 그대로 삽입(재계산 없음)")
if (file.exists(venn_path)) {
  img <- png::readPNG(venn_path)
  panel_b <- patchwork::wrap_elements(grid::rasterGrob(img, interpolate = TRUE)) +
    labs(title = "b. Peak Overlap (Venn)") +
    theme(plot.title = element_text(size = 10, hjust = 0.5))
} else {
  panel_b <- blank_panel("b. Peak Overlap (Venn)", "venn PNG not found")
}

# ─────────────────────── c. Common DEG heatmap (VST 새로 계산) ───────────────────────
mm_path <- file.path(mc_dir, "peak_membership_matrix.csv")
mm_df <- read_csv_safe(mm_path)
common_peak_ids <- character(0)
if (!is.null(mm_df) && all(pairs %in% colnames(mm_df))) {
  common_peak_ids <- mm_df$peak_id[mm_df[[pairs[1]]] == TRUE & mm_df[[pairs[2]]] == TRUE]
}
add_prov("c", "Common DEG Heatmap", mm_path,
         sprintf("두 pair 모두 TRUE인 peak(%d개) 추출 후 이 스크립트에서 %s 샘플만으로 DESeq2::vst() 새로 계산 -> z-score",
                 length(common_peak_ids), paste(include_groups, collapse = "/")))

if (length(common_peak_ids) >= 2) {
  metadata <- load_metadata(config$metadata_path)
  data_list <- load_featurecounts(config$count_matrix_path, metadata)
  counts_full <- data_list$count_matrix[, rownames(metadata), drop = FALSE]
  sub_samples <- rownames(metadata)[metadata[[config$da_analysis$group_variable]] %in% include_groups]
  dds <- DESeqDataSetFromMatrix(countData = counts_full[, sub_samples, drop = FALSE],
                                 colData = metadata[sub_samples, , drop = FALSE],
                                 design = ~1)
  vst_mat <- assay(vst(dds, blind = TRUE))
  common_peak_ids <- intersect(common_peak_ids, rownames(vst_mat))
  hm_mat <- vst_mat[common_peak_ids, , drop = FALSE]
  hm_z <- t(scale(t(hm_mat)))
  group_var <- config$da_analysis$group_variable
  sample_order <- unlist(lapply(include_groups, function(grp) sort(sub_samples[metadata[sub_samples, group_var] == grp])))
  hm_z <- hm_z[, sample_order, drop = FALSE]
  hm_long <- as.data.frame(as.table(hm_z))
  colnames(hm_long) <- c("Peak", "Sample", "Zscore")
  hm_long$Sample <- factor(hm_long$Sample, levels = sample_order)
  peak_order <- rownames(hm_z)[hclust(dist(hm_z))$order]
  hm_long$Peak <- factor(hm_long$Peak, levels = peak_order)
  panel_c <- ggplot(hm_long, aes(x = Sample, y = Peak, fill = Zscore)) +
    geom_tile() +
    scale_fill_gradient2(low = down_color, mid = "white", high = up_color, midpoint = 0) +
    labs(x = NULL, y = NULL, title = sprintf("c. Common DEG Heatmap (n=%d)", length(common_peak_ids)), fill = "Z-score") +
    theme_minimal(base_size = 9) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7), axis.text.y = element_blank())
} else {
  panel_c <- blank_panel(sprintf("c. Common DEG Heatmap (n=%d)", length(common_peak_ids)),
                          "no peaks significant in both pairs")
}

# ─────────────────────── d-o. cluster별 heatmap+pattern+GO+KEGG ───────────────────────
sig_path <- file.path(ts_dir, "time_series_significant_peaks.csv")
sig_df <- read_csv_safe(sig_path)
add_prov("d-o(heatmap+pattern)", "Cluster Heatmap + Pattern", sig_path,
         "cluster_id별로 서브셋 후 샘플 컬럼(이미 저장된 값)을 z-score, 그룹 순서대로 정렬해 heatmap+pattern plot")

sample_cols <- setdiff(colnames(sig_df), c("peak_id", "chr", "start", "end", "gene_name", "gene_id",
                                            "annotation", "distance_to_tss", "p_value", "r_squared", "cluster_id"))
metadata_all <- load_metadata(config$metadata_path)
group_var <- config$da_analysis$group_variable
sample_group_map <- setNames(metadata_all[[group_var]], rownames(metadata_all))
group_of <- function(s) unname(sample_group_map[s])
sample_order_ts <- unlist(lapply(include_groups, function(grp) sort(sample_cols[group_of(sample_cols) == grp])))

build_cluster_heatmap <- function(k) {
  d <- sig_df[sig_df$cluster_id == k, c("peak_id", sample_cols)]
  if (nrow(d) == 0) return(blank_panel(sprintf("Cluster %d Heatmap (n=0)", k)))
  mat <- as.matrix(d[, sample_cols]); rownames(mat) <- d$peak_id
  z <- t(scale(t(mat)))[, sample_order_ts, drop = FALSE]
  long <- as.data.frame(as.table(z)); colnames(long) <- c("Peak", "Sample", "Zscore")
  long$Sample <- factor(long$Sample, levels = sample_order_ts)
  ggplot(long, aes(x = Sample, y = Peak, fill = Zscore)) +
    geom_tile() +
    scale_fill_gradient2(low = down_color, mid = "white", high = up_color, midpoint = 0) +
    labs(x = NULL, y = NULL, title = sprintf("Cluster %d Heatmap (n=%d)", k, nrow(d))) +
    theme_minimal(base_size = 8) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6), axis.text.y = element_blank(),
          legend.position = "none")
}
build_cluster_pattern <- function(k) {
  d <- sig_df[sig_df$cluster_id == k, c("peak_id", sample_cols)]
  if (nrow(d) == 0) return(blank_panel(sprintf("Cluster %d Pattern", k)))
  mat <- as.matrix(d[, sample_cols]); rownames(mat) <- d$peak_id
  z <- t(scale(t(mat)))[, sample_order_ts, drop = FALSE]
  long <- as.data.frame(as.table(z)); colnames(long) <- c("Peak", "Sample", "Zscore")
  long$Group <- factor(group_of(as.character(long$Sample)), levels = include_groups)
  mean_df <- long %>% group_by(Group) %>% summarise(MeanZ = mean(Zscore), .groups = "drop")
  ggplot(long, aes(x = Group, y = Zscore, group = Peak)) +
    geom_line(alpha = 0.05, color = up_color) +
    geom_line(data = mean_df, aes(x = Group, y = MeanZ, group = 1), color = "black", linewidth = 1) +
    labs(x = NULL, y = "Z-score", title = sprintf("Cluster %d Pattern", k)) +
    theme_bw(base_size = 8)
}
build_cluster_go <- function(k) {
  path <- file.path(ts_dir, "go_enrichment", sprintf("go_termcluster_masigpro_cluster_%d_BP.csv", k))
  d <- read_csv_safe(path)
  if (is.null(d) || !("cluster" %in% colnames(d))) return(blank_panel(sprintf("Cluster %d GO BP", k)))
  rep_rows <- d %>% group_by(cluster) %>% slice_min(p.adjust, n = 1, with_ties = FALSE) %>% ungroup()
  members <- d %>% dplyr::count(cluster, name = "Members")
  agg <- left_join(rep_rows, members, by = "cluster") %>% arrange(p.adjust) %>% slice_head(n = 15)
  agg$cluster_label <- factor(sprintf("C%02d: %s", agg$cluster, agg$Description),
                               levels = rev(sprintf("C%02d: %s", agg$cluster, agg$Description)))
  ggplot(agg, aes(x = -log10(p.adjust), y = cluster_label)) +
    geom_point(aes(size = Members, color = FoldEnrichment)) +
    scale_color_gradient(low = dot_low, high = dot_high) +
    labs(x = "-Log10(FDR)", y = NULL, title = sprintf("Cluster %d GO BP", k)) +
    theme_bw(base_size = 7) +
    theme(axis.text.y = element_text(size = 6), legend.key.size = unit(0.25, "cm"), legend.text = element_text(size = 6))
}
build_cluster_kegg <- function(k) {
  path <- file.path(ts_dir, "go_enrichment", sprintf("masigpro_cluster_%d_KEGG.csv", k))
  d <- read_csv_safe(path)
  if (is.null(d)) return(blank_panel(sprintf("Cluster %d KEGG", k)))
  d <- d %>% arrange(p.adjust) %>% slice_head(n = 15)
  d$Description <- gsub(" - Mus musculus.*| - Homo sapiens.*", "", d$Description)
  d$Description <- factor(d$Description, levels = rev(d$Description))
  ggplot(d, aes(x = -log10(p.adjust), y = Description)) +
    geom_col(fill = up_color) +
    labs(x = "-Log10(FDR)", y = NULL, title = sprintf("Cluster %d KEGG", k)) +
    theme_bw(base_size = 7) + theme(axis.text.y = element_text(size = 6))
}

# ──────────── 클러스터별 peak genomic feature enrichment vs background ────────────
# 03_peak_annotation_go.R의 fisher.test 방식(DA peak vs background 2x2, feature별
# OddsRatio+BH p_adjust)을 클러스터 단위로 재구현 — 10c는 클러스터별로 이 계산을
# 저장해 두지 않아서(재사용 불가) 새로 계산한다(2026-08-30 추가).
#
# 주의: config$peak_info_path(09c/10c가 gene_name 매핑용으로 쓰는 파일)의 annotation은
# HOMER 스타일("promoter-TSS", "Intergenic", "TTS" 등, 5'/3' UTR 구분 없음)이라
# 03_peak_annotation_go.R/22/23/24가 쓰는 ChIPseeker 스타일("Promoter (<=1kb)",
# "Distal Intergenic" 등)과 카테고리 체계가 달라 그대로 쓰면 안 됨(실측: 첫 구현에서
# 정규식이 전혀 매치 안 돼 모든 패널이 텅 비는 버그로 발견) — 대신 pairwise 디렉토리에
# 이미 있는 peak_annotation_background.csv(ChIPseeker 기반, peak_id 보유, 프로젝트
# 전체에서 사실상 동일)를 peak_id로 join해서 다른 패널들과 동일한 카테고리 체계를 쓴다.
FEATURE_ORDER <- c("Promoter", "5' UTR", "3' UTR", "Exon", "Intron", "Downstream", "Distal Intergenic")
categorize_annotation <- function(annotation_vec) {
  dplyr::case_when(
    grepl("Promoter",   annotation_vec) ~ "Promoter",
    grepl("5' UTR",     annotation_vec) ~ "5' UTR",
    grepl("3' UTR",     annotation_vec) ~ "3' UTR",
    grepl("Exon",       annotation_vec) ~ "Exon",
    grepl("Intron",     annotation_vec) ~ "Intron",
    grepl("Downstream", annotation_vec) ~ "Downstream",
    TRUE                                ~ "Distal Intergenic"
  )
}
bg_annotation_path <- file.path(project_dir, "pairwise", pairs[1], "peak_annotation_background.csv")
bg_info <- read_csv_safe(bg_annotation_path)
bg_feat_table <- if (!is.null(bg_info) && "annotation" %in% colnames(bg_info)) {
  table(factor(categorize_annotation(bg_info$annotation), levels = FEATURE_ORDER))
} else NULL

build_cluster_enrichment <- function(k) {
  d <- sig_df[sig_df$cluster_id == k, ]
  if (nrow(d) == 0 || is.null(bg_feat_table) || !("peak_id" %in% colnames(d))) {
    return(blank_panel(sprintf("Cluster %d Feature Enrichment", k)))
  }
  d <- dplyr::inner_join(d["peak_id"], bg_info[, c("peak_id", "annotation")], by = "peak_id")
  if (nrow(d) == 0) return(blank_panel(sprintf("Cluster %d Feature Enrichment", k)))
  cl_feat <- factor(categorize_annotation(d$annotation), levels = FEATURE_ORDER)
  cl_table <- table(cl_feat)
  cl_n <- sum(cl_table); bg_n <- sum(bg_feat_table)
  rows <- lapply(FEATURE_ORDER, function(feat) {
    cl_in <- unname(cl_table[feat]); bg_in <- unname(bg_feat_table[feat])
    ft <- tryCatch(fisher.test(matrix(c(cl_in, cl_n - cl_in, bg_in, bg_n - bg_in), nrow = 2)),
                    error = function(e) NULL)
    if (is.null(ft)) return(NULL)
    data.frame(Feature = feat, OddsRatio = unname(ft$estimate), p_value = ft$p.value)
  })
  ed <- do.call(rbind, rows)
  if (is.null(ed)) return(blank_panel(sprintf("Cluster %d Feature Enrichment", k)))
  ed$p_adjust <- p.adjust(ed$p_value, method = "BH")
  ed$log2OR <- log2(ed$OddsRatio); ed$log2OR[!is.finite(ed$log2OR)] <- 0
  ed$Sig <- ifelse(!is.na(ed$p_adjust) & ed$p_adjust < 0.05, "FDR < 0.05", "n.s.")

  # 다운스트림에서 재사용할 수 있도록 계산 결과를 CSV로도 저장(그림에만 남기지 않음)
  ed_csv <- ed[, c("Feature", "OddsRatio", "p_value", "p_adjust", "log2OR", "Sig")]
  ed_csv <- ed_csv[order(ed_csv$p_adjust), ]
  ed_out_dir <- file.path(ts_dir, "go_enrichment")
  if (!dir.exists(ed_out_dir)) dir.create(ed_out_dir, recursive = TRUE)
  write.csv(ed_csv, file.path(ed_out_dir, sprintf("masigpro_cluster_%d_feature_enrichment.csv", k)), row.names = FALSE)

  ed$Feature <- factor(ed$Feature, levels = rev(FEATURE_ORDER))
  ggplot(ed, aes(x = Feature, y = log2OR, fill = Sig)) +
    geom_col() +
    geom_hline(yintercept = 0, color = "grey30", linewidth = 0.3) +
    coord_flip() +
    scale_fill_manual(values = c("FDR < 0.05" = "#E57373", "n.s." = "grey70")) +
    labs(x = NULL, y = "log2(OR) vs bg", fill = NULL, title = sprintf("Cluster %d Feature Enrichment", k)) +
    theme_bw(base_size = 7) +
    theme(axis.text.y = element_text(size = 6.5), legend.position = "none")
}

n_clusters <- max(sig_df$cluster_id, na.rm = TRUE)
add_prov("GO(per cluster)", "Clustered GO BP",
         file.path(ts_dir, "go_enrichment", sprintf("go_termcluster_masigpro_cluster_%d_BP.csv", seq_len(n_clusters))),
         "cluster별 대표 term(최소 p.adjust), size=Members, color=Fold Enrichment")
add_prov("KEGG(per cluster)", "KEGG Barplot",
         file.path(ts_dir, "go_enrichment", sprintf("masigpro_cluster_%d_KEGG.csv", seq_len(n_clusters))),
         "p.adjust 오름차순 상위 15개")
cluster_rows <- lapply(seq_len(n_clusters), function(k) {
  left <- (build_cluster_heatmap(k) / build_cluster_pattern(k))
  (left | build_cluster_go(k) | build_cluster_kegg(k) | build_cluster_enrichment(k)) +
    plot_layout(widths = c(1, 1, 1, 1))
})

# build_cluster_enrichment()가 위 lapply 실행 중에 CSV를 저장하므로, provenance는
# 그 뒤에 기록해야 file.exists() 상태가 정확하다.
add_prov("Feature enrichment(per cluster)", "Peak Feature Enrichment vs Background",
         file.path(ts_dir, "go_enrichment", sprintf("masigpro_cluster_%d_feature_enrichment.csv", seq_len(n_clusters))),
         sprintf("03_peak_annotation_go.R과 동일한 ChIPseeker 카테고리 체계(%s를 peak_id로 join) + fisher.test 방식(cluster peak vs background peak 2x2, feature별 OddsRatio+BH p_adjust)을 이 스크립트에서 클러스터 단위로 새로 계산해 CSV로 저장",
                 bg_annotation_path))
rows_combined <- Reduce(`/`, cluster_rows)

top_row <- (panel_a | panel_b | panel_c) + plot_layout(widths = c(1, 1, 1.3))
combined <- (top_row / rows_combined) +
  plot_layout(heights = c(1, 0.9 * n_clusters)) +
  plot_annotation(
    title = sprintf("Time-Series Summary: %s variant (%s)", variant_label, basename(project_dir)),
    theme = theme(plot.title = element_text(size = 13, face = "bold"))
  )

prov_df <- do.call(rbind, prov_rows)
prov_csv <- file.path(out_dir, sprintf("ts_figure_%s_provenance.csv", variant_label))
write.csv(prov_df, prov_csv, row.names = FALSE)
message(sprintf("[25_compose_ts_figure] provenance table saved: %s", prov_csv))

out_png <- file.path(out_dir, sprintf("ts_figure_%s.png", variant_label))
ggsave(out_png, plot = combined, width = 20, height = max(10, 3.2 * n_clusters + 3), dpi = 200, bg = "white", limitsize = FALSE)
message(sprintf("[25_compose_ts_figure] saved: %s", out_png))

out_pdf <- file.path(out_dir, sprintf("ts_figure_%s.pdf", variant_label))
ggsave(out_pdf, plot = combined, width = 20, height = max(10, 3.2 * n_clusters + 3), bg = "white", limitsize = FALSE)
message(sprintf("[25_compose_ts_figure] saved: %s", out_pdf))

message("\n[25_compose_ts_figure] Done.")
