#!/usr/bin/env Rscript
# 35_compose_motif_figure.R
#
# 32번(HOMER motif enrichment by pattern) 결과를 2-패널 종합 figure로 합성한다.
#   A: Task A bubble grid — 5개 패턴 클래스 x 상위 motif(distinct union), dot 크기=-log10(P), 색=log2(fold enrichment)
#   B: Task B lollipop — persistent_up vs acute1d_only 직접대조, bZIP/AP-1 계열 강조
#
# 33번 fig-atlas 번들의 example/plot.png 생성 코드와 동일 로직이지만, 여기서는 두 패널을
# 하나의 patchwork figure로 나란히 합성한다(자체 완결된 리뷰용 이미지).
#
# 사용법: Rscript 35_compose_motif_figure.R <cross_dataset_config.yaml>

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("Usage: Rscript 35_compose_motif_figure.R <cross_dataset_config.yaml>")
cross_cfg <- yaml::read_yaml(args[1])
output_dir <- cross_cfg$output_dir %||% stop("[FATAL] output_dir not set.")
motif_dir  <- file.path(output_dir, "motif_by_pattern")

shorten_motif <- function(x) trimws(sub("\\(.*", "", as.character(x)))
read_known <- function(path) read.table(path, header = TRUE, sep = "\t", fill = TRUE,
                                         check.names = FALSE, quote = "", comment.char = "")

classes <- c("acute1d_only", "acute_track_only", "intermittent_chronic_reopening",
             "delayed_chronic_onset", "persistent_up")
class_dirs <- file.path(motif_dir, "taskA", classes)
names(class_dirs) <- classes
class_dirs <- class_dirs[dir.exists(class_dirs)]

pattern_csv <- file.path(output_dir, "temporal_pattern_genes_human_Acute_1D_vs_Control_Promoter_up.csv")
pop <- read.csv(pattern_csv, check.names = FALSE, stringsAsFactors = FALSE)
pattern_counts <- table(pop$pattern_class)

all_known <- lapply(names(class_dirs), function(pc) {
  d <- read_known(file.path(class_dirs[[pc]], "knownResults.txt"))
  d$pattern_class <- pc
  d$n_target <- as.integer(pattern_counts[[pc]])
  d
})
combined_known <- dplyr::bind_rows(all_known)
message(sprintf("[35_compose_motif_figure] Task A combined: %d rows (%d classes)", nrow(combined_known), length(class_dirs)))

# ── Panel A: bubble grid ──
top_per_class <- combined_known %>%
  dplyr::mutate(tf = shorten_motif(`Motif Name`)) %>%
  dplyr::group_by(pattern_class) %>%
  dplyr::arrange(`P-value`) %>%
  dplyr::slice_head(n = 5) %>%
  dplyr::ungroup()
motif_order <- unique(top_per_class$tf)

plot_dfA <- combined_known %>%
  dplyr::mutate(tf = shorten_motif(`Motif Name`),
                pct_target = suppressWarnings(as.numeric(sub("%", "", `% of Target Sequences with Motif`))),
                pct_bg = suppressWarnings(as.numeric(sub("%", "", `% of Background Sequences with Motif`)))) %>%
  dplyr::filter(tf %in% motif_order) %>%
  dplyr::group_by(pattern_class, tf) %>%
  dplyr::slice_min(`P-value`, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(log2fc = log2((pct_target + 0.1) / (pct_bg + 0.1)),
                neglog10p = -`Log P-value` / log(10),
                tf = factor(tf, levels = rev(motif_order)),
                pattern_class = factor(pattern_class, levels = classes))

panel_a <- ggplot(plot_dfA, aes(x = pattern_class, y = tf, size = neglog10p, color = log2fc)) +
  geom_point() +
  scale_size_continuous(name = "-log10(P)", range = c(1, 7)) +
  scale_color_gradient2(low = "#4575B4", mid = "grey90", high = "#D73027", midpoint = 0, name = "log2(FC)") +
  labs(x = NULL, y = NULL, title = "A. HOMER Known Motif Enrichment by Temporal Pattern Class",
       subtitle = "Target = pattern class peaks, Background = all anchor Promoter&UP peaks (n=8302)") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 8),
        plot.title = element_text(face = "bold", size = 11))

# ── Panel B: lollipop, Task B ──
taskB_dir <- file.path(motif_dir, "taskB", "persistent_up_vs_acute1d_only")
taskB_known <- read_known(file.path(taskB_dir, "knownResults.txt"))
bzip_family <- c("Bach2", "Atf7", "Jun-AP1", "Fosl2", "NF-E2", "AP-1", "Bach1", "Fos", "Jun", "Atf3")
plot_dfB <- taskB_known %>%
  dplyr::mutate(tf = shorten_motif(`Motif Name`), neglog10p = -`Log P-value` / log(10),
                is_bzip = tf %in% bzip_family) %>%
  dplyr::arrange(`P-value`) %>%
  dplyr::slice_head(n = 15) %>%
  dplyr::mutate(tf = make.unique(tf), tf = factor(tf, levels = rev(tf)))

panel_b <- ggplot(plot_dfB, aes(x = neglog10p, y = tf, color = is_bzip)) +
  geom_segment(aes(x = 0, xend = neglog10p, y = tf, yend = tf), linewidth = 0.8) +
  geom_point(size = 3) +
  scale_color_manual(values = c(`TRUE` = "#D73027", `FALSE` = "grey50"), guide = "none") +
  labs(x = "-log10(P-value)", y = NULL,
       title = "B. persistent_up vs acute1d_only: Direct Motif Contrast",
       subtitle = "Target=persistent_up(n=48), Background=acute1d_only(n=3082); red=bZIP/AP-1 family") +
  theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 11))

final_fig <- panel_a / panel_b + patchwork::plot_layout(heights = c(1.3, 1))
final_fig <- final_fig + patchwork::plot_annotation(
  title = "HOMER Motif Enrichment: Human Temporal Pattern Classes (H2O2 oxidative-stress ATAC)",
  theme = theme(plot.title = element_text(face = "bold", size = 13))
)

out_png <- file.path(output_dir, "motif_enrichment_figure.png")
out_pdf <- file.path(output_dir, "motif_enrichment_figure.pdf")
ggsave(out_png, final_fig, width = 11, height = 12, bg = "white", dpi = 300)
ggsave(out_pdf, final_fig, width = 11, height = 12, bg = "white")
message(sprintf("[35_compose_motif_figure] 저장: %s / %s", out_png, out_pdf))

# ── provenance ──
prov_df <- data.frame(
  Panel = c("A", "B"),
  `Source File` = c(
    paste(file.path(class_dirs, "knownResults.txt"), collapse = " | "),
    file.path(taskB_dir, "knownResults.txt")
  ),
  Processing = c(
    "32번 Task A: 클래스별 knownResults.txt 전체를 pattern_class로 결합, 클래스별 top5 motif(TF명 기준) 합집합만 y축으로 필터해 bubble grid(size=-log10P, color=log2(%target/%bg))",
    "32번 Task B: persistent_up target/acute1d_only background 직접대조 knownResults.txt, top15 motif lollipop, bZIP/AP-1 계열 강조색"
  ),
  check.names = FALSE, stringsAsFactors = FALSE
)
write.csv(prov_df, file.path(output_dir, "motif_enrichment_figure_provenance.csv"), row.names = FALSE)

message("\n[35_compose_motif_figure] Done.")
