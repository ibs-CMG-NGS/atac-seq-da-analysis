#!/usr/bin/env Rscript
# 30_cluster_anchor_temporal_pattern.R
#
# 29_run_target_discovery_matrix.R가 만든 target_matrix_full_{anchor}.csv를 입력으로
# 받아, anchor 조건(기본: human Acute_1D_vs_Control)에서 열리는 Promoter 유전자들이
# human의 나머지 3개 조건(Acute_3D, Chronic_24H, Chronic_48H)에서 어떤 패턴을 보이는지
# 그룹(=cluster)으로 나눈다.
#
# Acute(1D/3D)와 Chronic(24H/48H)은 같은 연속 시간축이 아니라 서로 다른 노출
# 패러다임의 시점이므로, 4개 조건을 "연속 시간"으로 보고 kmeans/hclust를 억지로
# 적용하기보다 조건별 유의성/방향(UP/DOWN/NS, fdr_cutoff 기준)을 규칙 기반으로
# 조합해 해석 가능한 패턴 클래스로 묶는다 (예: "Acute_1D부터 Chronic_48H까지 계속
# 열려있음" = persistent_up 클래스).
#
# 사용법: Rscript 30_cluster_anchor_temporal_pattern.R <cross_dataset_config.yaml>
#           <anchor_dataset_label> <anchor_pair> [feature_filter=Promoter] [direction=up]
#   예) Rscript 30_cluster_anchor_temporal_pattern.R \
#         configs/cross_dataset_hiy-mouse-vs-human.yaml human Acute_1D_vs_Control

suppressPackageStartupMessages({
  library(yaml)
  library(ggplot2)
  library(dplyr)
  library(pheatmap)
  library(RColorBrewer)
})

`%||%` <- function(x, y) if (is.null(x)) y else x

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript 30_cluster_anchor_temporal_pattern.R <cross_dataset_config.yaml> <anchor_dataset_label> <anchor_pair> [feature_filter=Promoter] [direction=up]")
}
cross_cfg    <- yaml::read_yaml(args[1])
anchor_label <- args[2]
anchor_pair  <- args[3]
feature_filter <- if (length(args) >= 4) args[4] else "Promoter"
direction_filter <- if (length(args) >= 5) args[5] else "up"

output_dir <- cross_cfg$output_dir %||% stop("[FATAL] output_dir not set in config.")
fdr_cutoff <- cross_cfg$fdr_cutoff %||% 0.05
thr <- -log10(fdr_cutoff)

anchor_key <- paste(anchor_label, anchor_pair, sep = "::")
anchor_key_flat <- gsub("::", "_", anchor_key)
full_csv <- file.path(output_dir, sprintf("target_matrix_full_%s.csv", anchor_key_flat))
if (!file.exists(full_csv)) {
  stop(sprintf("[FATAL] %s 없음 — 먼저 29_run_target_discovery_matrix.R을 이 anchor로 실행하세요.", full_csv))
}
mat <- read.csv(full_csv, check.names = FALSE, stringsAsFactors = FALSE)
message(sprintf("[30_cluster_anchor_temporal_pattern] anchor=%s, feature_filter=%s, direction=%s, 입력 유전자=%d",
                 anchor_key, feature_filter, direction_filter, nrow(mat)))

datasets_cfg <- cross_cfg$datasets
project_cfgs <- lapply(datasets_cfg, function(d) yaml::read_yaml(d$config))
names(project_cfgs) <- vapply(datasets_cfg, function(d) d$label, character(1))
species_of <- setNames(vapply(names(project_cfgs), function(lbl) project_cfgs[[lbl]]$species, character(1)), names(project_cfgs))
human_label <- names(species_of)[species_of == "human"]
pairs <- cross_cfg$pairs
if (!(anchor_pair %in% pairs)) stop("[FATAL] anchor_pair가 config$pairs에 없습니다.")
# Acute_1D를 항상 첫 컬럼으로 오도록, config의 pairs 순서를 human 시간축 순서로 그대로 사용
human_cols <- paste0(human_label, "::", pairs, "__signed")
if (!all(human_cols %in% colnames(mat))) {
  stop("[FATAL] target_matrix_full CSV에 human 4개 조건 컬럼이 모두 없습니다. 29번을 human=human_label로 다시 실행했는지 확인하세요.")
}

# --- 모집단 필터: Promoter & anchor에서 UP(=열림) ---
pop <- mat
if (!identical(feature_filter, "all")) {
  pop <- pop[!is.na(pop$anchor_feature) & pop$anchor_feature == feature_filter, ]
}
if (identical(direction_filter, "up")) {
  pop <- pop[pop$anchor_signed > 0, ]
} else if (identical(direction_filter, "down")) {
  pop <- pop[pop$anchor_signed < 0, ]
}
message(sprintf("[30_cluster_anchor_temporal_pattern] 필터 후 모집단: %d개 유전자", nrow(pop)))
if (nrow(pop) == 0) stop("[FATAL] 필터 후 남은 유전자가 없습니다.")

# --- 조건별 UP/DOWN/NS 방향 콜 ---
call_direction <- function(v) dplyr::case_when(v >= thr ~ "UP", v <= -thr ~ "DOWN", TRUE ~ "NS")
dir_mat <- as.data.frame(lapply(human_cols, function(cn) call_direction(pop[[cn]])), stringsAsFactors = FALSE)
colnames(dir_mat) <- pairs
pop <- cbind(pop, setNames(dir_mat, paste0("dir_", pairs)))

# --- 규칙 기반 패턴 클래스 ---
# pairs[1] = anchor 조건(UP 고정), pairs[2..4]가 이후 조건들
p2 <- dir_mat[[2]]; p3 <- dir_mat[[3]]; p4 <- dir_mat[[4]]
classify_pattern <- function(a2, a3, a4) {
  if (a2 == "UP") {
    if (a3 == "UP" && a4 == "UP") return("persistent_up")
    if (a3 == "DOWN" || a4 == "DOWN") return("reversed_within_human")
    if (a3 == "NS" && a4 == "NS") return("acute_track_only")
    return("intermittent_chronic_reopening")  # (UP,NS) or (NS,UP): 24H/48H 중 한 쪽만 다시 UP
  } else {
    if (a3 == "DOWN" || a4 == "DOWN") return("reversed_within_human")
    if (a3 == "UP" || a4 == "UP") return("delayed_chronic_onset")
    return("acute1d_only")
  }
}
pop$pattern_class <- mapply(classify_pattern, p2, p3, p4)

pattern_labels_kr <- c(
  persistent_up               = "지속 열림 (Acute_1D~Chronic_48H 전부 UP)",
  acute_track_only             = "급성기만 유지 (Acute만 UP, Chronic은 NS/DOWN)",
  acute1d_only                 = "1일째만 반응 (Acute_1D만 UP, 이후 전부 NS/DOWN)",
  delayed_chronic_onset        = "만성기 지연 재개방 (Acute_3D는 NS/DOWN인데 Chronic에서 다시 UP)",
  intermittent_chronic_reopening = "간헐적 재개방 (Chronic_24H/48H 중 한쪽만 다시 UP)",
  reversed_within_human        = "human 내 자체 반전 (Acute_3D/Chronic 중 하나가 DOWN)"
)
pop$pattern_label_kr <- pattern_labels_kr[pop$pattern_class]

summary_tbl <- pop %>%
  dplyr::count(pattern_class, name = "n_genes") %>%
  dplyr::mutate(pattern_label_kr = pattern_labels_kr[pattern_class]) %>%
  dplyr::arrange(dplyr::desc(n_genes))
message("[30_cluster_anchor_temporal_pattern] 패턴 클래스 분포:")
print(summary_tbl)

out_prefix <- sprintf("%s_%s_%s", anchor_key_flat, feature_filter, direction_filter)
full_out_csv <- file.path(output_dir, sprintf("temporal_pattern_genes_%s.csv", out_prefix))
write.csv(pop, full_out_csv, row.names = FALSE)
summary_csv <- file.path(output_dir, sprintf("temporal_pattern_summary_%s.csv", out_prefix))
write.csv(summary_tbl, summary_csv, row.names = FALSE)
message(sprintf("[30_cluster_anchor_temporal_pattern] 유전자별 패턴: %s", full_out_csv))
message(sprintf("[30_cluster_anchor_temporal_pattern] 패턴 요약: %s", summary_csv))

# --- Heatmap: 유전자 x 4개 human 조건, pattern_class로 정렬 + annotation ---
pattern_order <- summary_tbl$pattern_class
pop$pattern_class <- factor(pop$pattern_class, levels = pattern_order)
row_order <- order(pop$pattern_class, -pop$anchor_signed)
heat_mat <- as.matrix(pop[row_order, human_cols])
colnames(heat_mat) <- pairs
rownames(heat_mat) <- pop$human_symbol[row_order]
heat_mat_capped <- pmin(pmax(heat_mat, -10), 10)

ann_row <- data.frame(Pattern = pop$pattern_class[row_order], row.names = rownames(heat_mat))
n_pat <- length(pattern_order)
pattern_colors <- setNames(colorRampPalette(brewer.pal(max(3, min(n_pat, 9)), "Set2"))(n_pat), pattern_order)

heatmap_png <- file.path(output_dir, sprintf("temporal_pattern_heatmap_%s.png", out_prefix))
png(heatmap_png, width = 950, height = min(4200, max(700, nrow(heat_mat) * 3 + 300)), res = 130)
pheatmap(
  heat_mat_capped,
  cluster_rows = FALSE, cluster_cols = FALSE,
  annotation_row = ann_row,
  annotation_colors = list(Pattern = pattern_colors),
  color = colorRampPalette(rev(brewer.pal(9, "RdBu")))(100),
  show_rownames = nrow(heat_mat) <= 80,
  show_colnames = TRUE, fontsize = 10,
  main = sprintf("Human Temporal Pattern: anchor=%s, %s & %s-in-anchor (n=%d)",
                  anchor_key, feature_filter, direction_filter, nrow(heat_mat))
)
dev.off()
message(sprintf("[30_cluster_anchor_temporal_pattern] heatmap 저장: %s", heatmap_png))

# --- Trend plot: 패턴 클래스별 mean +/- SE of signed_log10, 4개 조건 (facet) ---
trend_rows <- list()
for (pc in pattern_order) {
  sub <- pop[pop$pattern_class == pc, ]
  for (i in seq_along(pairs)) {
    v <- sub[[human_cols[i]]]
    trend_rows[[length(trend_rows) + 1]] <- data.frame(
      pattern_class = pc, pair = pairs[i], pair_idx = i,
      mean_signed = mean(v, na.rm = TRUE),
      se_signed = sd(v, na.rm = TRUE) / sqrt(sum(!is.na(v))),
      n = nrow(sub), stringsAsFactors = FALSE
    )
  }
}
trend_df <- do.call(rbind, trend_rows)
trend_df$pair <- factor(trend_df$pair, levels = pairs)
trend_df$pattern_class <- factor(trend_df$pattern_class, levels = pattern_order)
trend_df$facet_label <- sprintf("%s (n=%d)", trend_df$pattern_class, trend_df$n)
trend_df$facet_label <- factor(trend_df$facet_label, levels = unique(trend_df$facet_label[order(trend_df$pattern_class)]))

p_trend <- ggplot(trend_df, aes(x = pair, y = mean_signed, group = pattern_class, color = pattern_class)) +
  geom_hline(yintercept = c(-thr, thr), linetype = "dashed", color = "grey70") +
  geom_hline(yintercept = 0, color = "grey40") +
  geom_ribbon(aes(ymin = mean_signed - se_signed, ymax = mean_signed + se_signed, fill = pattern_class),
              alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2.3) +
  facet_wrap(~ facet_label, ncol = 2, scales = "free_y") +
  scale_color_manual(values = pattern_colors, guide = "none") +
  scale_fill_manual(values = pattern_colors, guide = "none") +
  labs(x = NULL, y = "Mean signed -log10(FDR)",
       title = sprintf("Human Temporal Pattern Classes: anchor=%s (%s, %s)", anchor_key, feature_filter, direction_filter),
       subtitle = sprintf("점선 = FDR<%.2g 유의 경계, n=패턴별 유전자 수", fdr_cutoff)) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), plot.title = element_text(face = "bold"))

trend_png <- file.path(output_dir, sprintf("temporal_pattern_trend_%s.png", out_prefix))
ggsave(trend_png, plot = p_trend, width = 10, height = max(5, 2.4 * ceiling(n_pat / 2)), bg = "white")
message(sprintf("[30_cluster_anchor_temporal_pattern] trend plot 저장: %s", trend_png))

# --- provenance ---
prov_df <- data.frame(
  Item = c("입력 매트릭스", "패턴 분류 규칙", "heatmap", "trend plot"),
  `Source File` = c(full_csv, full_csv, full_out_csv, full_out_csv),
  Processing = c(
    sprintf("anchor_feature=='%s' & anchor_signed %s 0 로 모집단 필터", feature_filter,
            if (direction_filter == "up") ">" else if (direction_filter == "down") "<" else "(필터없음)"),
    sprintf("human 4개 조건을 UP/DOWN/NS로 콜(|signed|>=%.3f=thr), 순서(%s)에 따라 규칙기반으로 %d개 패턴 클래스에 배정",
            thr, paste(pairs, collapse = "->"), n_pat),
    "pattern_class로 행 정렬 후 signed_log10 값(±10 capped) pheatmap",
    "패턴 클래스별 signed_log10 평균±SE를 4개 조건에 대해 facet plot"
  ),
  check.names = FALSE, stringsAsFactors = FALSE
)
write.csv(prov_df, file.path(output_dir, sprintf("temporal_pattern_provenance_%s.csv", out_prefix)), row.names = FALSE)

message("\n[30_cluster_anchor_temporal_pattern] Done.")
