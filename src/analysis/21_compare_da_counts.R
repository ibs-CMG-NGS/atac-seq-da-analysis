#!/usr/bin/env Rscript
# 21_compare_da_counts.R
#
# Cross-dataset DA peak 수 비교 (docs/plan_cross_dataset_atac_comparison.md §3, scope D).
# 각 데이터셋의 매칭 pair에서 final_da_results.csv를 읽어 classify_da_peaks()
# (src/utils/load_data.R)로 up/down 개수를 센 뒤 데이터셋 x pair 그룹 막대그래프로
# 그린다. 카운트 비교는 기술 통계라 통계 검정은 하지 않는다(카이제곱 검정이 필요한
# 비율 비교는 22_compare_peak_annotation.R에서 다룬다).
#
# 20_run_cross_species_go_comparison.R과 동일한 cross_dataset config
# (datasets/pairs)을 그대로 사용한다.
#
# 사용법: Rscript 21_compare_da_counts.R <cross_dataset_config.yaml>
#   예) Rscript 21_compare_da_counts.R configs/cross_dataset_hiy-mouse-vs-human.yaml

suppressPackageStartupMessages({
  library(yaml)
  library(ggplot2)
  library(dplyr)
})

source("src/utils/load_data.R")

`%||%` <- function(x, y) if (is.null(x)) y else x

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) {
  stop("Usage: Rscript 21_compare_da_counts.R <cross_dataset_config.yaml>")
}
cross_cfg <- yaml::read_yaml(args[1])

output_dir <- cross_cfg$output_dir %||% stop("[FATAL] output_dir not set in config.")
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

datasets_cfg <- cross_cfg$datasets
if (is.null(datasets_cfg) || length(datasets_cfg) < 2) {
  stop("[FATAL] at least 2 datasets are required in config$datasets.")
}
pairs <- cross_cfg$pairs
if (is.null(pairs) || length(pairs) == 0) stop("[FATAL] config$pairs is empty.")

dataset_labels <- vapply(datasets_cfg, function(d) d$label, character(1))
project_cfgs <- lapply(datasets_cfg, function(d) yaml::read_yaml(d$config))
names(project_cfgs) <- dataset_labels

up_color   <- project_cfgs[[dataset_labels[1]]]$plot_aesthetics$volcano$up_color   %||% "#FF5733"
down_color <- project_cfgs[[dataset_labels[1]]]$plot_aesthetics$volcano$down_color %||% "#3375FF"

message(sprintf("[21_compare_da_counts] Datasets (%d): %s",
                 length(dataset_labels), paste(dataset_labels, collapse = ", ")))
message(sprintf("[21_compare_da_counts] Pairs (%d): %s",
                 length(pairs), paste(pairs, collapse = ", ")))

# --- 데이터셋 x pair 마다 final_da_results.csv 로드 -> up/down 카운트 ---
rows <- list()
for (lbl in dataset_labels) {
  pcfg <- project_cfgs[[lbl]]
  project_dir <- pcfg$output_dir
  padj_cutoff <- pcfg$da_analysis$padj_cutoff   %||% 0.05
  lfc_cutoff  <- pcfg$da_analysis$log2fc_cutoff %||% 1.0

  for (pr in pairs) {
    path <- file.path(project_dir, "pairwise", pr, "final_da_results.csv")
    if (!file.exists(path)) {
      message(sprintf("  [%s / %s] final_da_results.csv 없음 — 건너뜀 (%s)", lbl, pr, path))
      next
    }
    da_results <- load_da_results(path)
    sets <- classify_da_peaks(da_results, padj_cutoff = padj_cutoff, lfc_cutoff = lfc_cutoff)
    n_up <- length(sets$up); n_down <- length(sets$down)
    message(sprintf("  [%s / %s] up=%d, down=%d (padj<%.3g, |log2FC|>%.3g)",
                     lbl, pr, n_up, n_down, padj_cutoff, lfc_cutoff))
    rows[[length(rows) + 1]] <- data.frame(
      Dataset = lbl, Pair = pr, Direction = "UP",   N = n_up,
      stringsAsFactors = FALSE
    )
    rows[[length(rows) + 1]] <- data.frame(
      Dataset = lbl, Pair = pr, Direction = "DOWN", N = n_down,
      stringsAsFactors = FALSE
    )
  }
}

if (length(rows) == 0) stop("[FATAL] No DA results loaded for any dataset/pair.")
count_df <- do.call(rbind, rows)
count_df$Pair <- factor(count_df$Pair, levels = pairs)
count_df$Dataset <- factor(count_df$Dataset, levels = dataset_labels)

csv_path <- file.path(output_dir, "da_count_comparison.csv")
write.csv(count_df, csv_path, row.names = FALSE)
message(sprintf("[21_compare_da_counts] CSV saved: %s", csv_path))

# --- 막대그래프: pair(x축) x dataset(facet) x direction(fill, UP 위/DOWN 아래) ---
plot_df <- count_df
plot_df$SignedN <- ifelse(plot_df$Direction == "UP", plot_df$N, -plot_df$N)
plot_df$Direction <- factor(plot_df$Direction, levels = c("UP", "DOWN"))

p <- ggplot(plot_df, aes(x = Pair, y = SignedN, fill = Direction)) +
  geom_col(position = "identity", width = 0.7) +
  geom_hline(yintercept = 0, color = "grey30") +
  geom_text(aes(label = N, vjust = ifelse(Direction == "UP", -0.3, 1.1)), size = 3) +
  facet_wrap(~ Dataset, nrow = 1) +
  scale_fill_manual(values = c(UP = up_color, DOWN = down_color)) +
  labs(x = NULL, y = "# DA peaks (UP above 0 / DOWN below 0)",
       title = "DA Peak Count Comparison Across Datasets",
       fill = NULL) +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1),
        strip.text = element_text(face = "bold"))

png_path <- file.path(output_dir, "da_count_comparison.png")
ggsave(png_path, plot = p,
       width = max(7, 2.2 * length(pairs) * length(dataset_labels)), height = 6,
       bg = "white", limitsize = FALSE)
message(sprintf("[21_compare_da_counts] Plot saved: %s", png_path))

message("\n[21_compare_da_counts] Done.")
