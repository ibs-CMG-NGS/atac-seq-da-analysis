#!/usr/bin/env Rscript
# 41_compose_motif_summary_figure.R
#
# 40번(GO summary)과 동일한 A/B/C 논리 구조를 motif enrichment에 적용한다.
#   A: 5개 시간 패턴 클래스는 어떤 TF에 의해 열리는가 (32번 Task A)
#   B: concordance 3분류는 어떤 TF에 의해 열리는가 (39번 Task C)
#   C: gene-level 교차 조합(39번 Task D)은 어떤 TF에 의해 열리는가 — 결론
#
# (2026-09-02 수정: A/B 간접 Jaccard 교차 패널을 제거했다 — 40번과 동일 이유. 유의
# motif(q-value(Benjamini)<=0.05, TF명은 shorten_motif로 정규화) Jaccard 계산 자체는
# 이 스크립트가 여전히 만들어 12번 fig-atlas 번들에 원본 데이터로 남긴다.)
#
# 사용법: Rscript 41_compose_motif_summary_figure.R <cross_dataset_config.yaml>

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("Usage: Rscript 41_compose_motif_summary_figure.R <cross_dataset_config.yaml>")
cross_cfg <- yaml::read_yaml(args[1])
output_dir <- cross_cfg$output_dir %||% stop("[FATAL] output_dir not set.")
motif_dir <- file.path(output_dir, "motif_by_pattern")

QVAL_CUT <- 0.05
shorten_motif <- function(x) trimws(sub("\\(.*", "", as.character(x)))
read_known <- function(path) {
  if (!file.exists(path)) return(NULL)
  tryCatch(read.table(path, header = TRUE, sep = "\t", fill = TRUE, check.names = FALSE, quote = "", comment.char = ""),
           error = function(e) NULL)
}

pattern_order <- c("acute1d_only", "acute_track_only", "intermittent_chronic_reopening",
                    "delayed_chronic_onset", "persistent_up")
conc_levels <- c("concordant", "discordant_atac_only", "discordant_opposite")
cross_classes <- c("acute1d_only", "intermittent_chronic_reopening", "delayed_chronic_onset")
cross_conc    <- c("concordant", "discordant_atac_only")
combo_order <- unlist(lapply(cross_classes, function(pc) paste0(pc, "_x_", cross_conc)))

load_known_set <- function(dirs, labels, class_col) {
  rows <- Map(function(d, lbl) {
    kn <- read_known(file.path(d, "knownResults.txt"))
    if (is.null(kn)) return(NULL)
    kn[[class_col]] <- lbl
    kn
  }, dirs, labels)
  dplyr::bind_rows(rows[!vapply(rows, is.null, logical(1))])
}

taskA_dirs <- file.path(motif_dir, "taskA", pattern_order)
taskA <- load_known_set(taskA_dirs, pattern_order, "pattern_class")
taskC_dirs <- file.path(motif_dir, "taskC", conc_levels)
taskC <- load_known_set(taskC_dirs, conc_levels, "concordance_class")
taskD_dirs <- file.path(motif_dir, "taskD", combo_order)
taskD <- load_known_set(taskD_dirs, combo_order, "combo")

# 축 라벨에 target peak 수(n=) 표기 — 40번(GO)과 동일 이유(클래스/조합별 표본 크기가
# 크게 달라 통계적 무게가 다름).
pat_csv  <- file.path(output_dir, "temporal_pattern_genes_human_Acute_1D_vs_Control_Promoter_up.csv")
conc_csv <- file.path(output_dir, "temporal_pattern_genes_human_Acute_1D_vs_Control_Promoter_up_rna_concordance.csv")
pat_df  <- read.csv(pat_csv, check.names = FALSE, stringsAsFactors = FALSE)
conc_df <- read.csv(conc_csv, check.names = FALSE, stringsAsFactors = FALSE)
conc_col <- "concordance_Acute_1D_vs_Control"
tested_col <- "rna_tested_Acute_1D_vs_Control"
conc_pool_df <- conc_df[conc_df[[tested_col]] == TRUE, ]
pattern_n <- setNames(sapply(pattern_order, function(pc) sum(pat_df$pattern_class == pc)), pattern_order)
conc_n <- setNames(sapply(conc_levels, function(cl) sum(conc_pool_df[[conc_col]] == cl, na.rm = TRUE)), conc_levels)
combo_n <- setNames(sapply(combo_order, function(lbl) {
  parts <- regmatches(lbl, regexpr("_x_(concordant|discordant_atac_only)$", lbl))
  cl <- sub("^_x_", "", parts)
  pc <- sub(sprintf("_x_%s$", cl), "", lbl)
  sum(conc_df$pattern_class == pc & conc_df[[conc_col]] == cl, na.rm = TRUE)
}), combo_order)

build_motif_bubble <- function(combined, class_col, class_levels, title, subtitle, n_map, top_n = 5) {
  if (is.null(combined) || nrow(combined) == 0) return(NULL)
  d <- combined %>%
    dplyr::mutate(tf = shorten_motif(`Motif Name`),
                  pct_target = suppressWarnings(as.numeric(sub("%", "", `% of Target Sequences with Motif`))),
                  pct_bg = suppressWarnings(as.numeric(sub("%", "", `% of Background Sequences with Motif`))),
                  neglog10p = -`Log P-value` / log(10))
  top <- d %>% dplyr::group_by(.data[[class_col]]) %>% dplyr::arrange(`P-value`) %>%
    dplyr::slice_head(n = top_n) %>% dplyr::ungroup()
  tf_order <- unique(top$tf)
  plot_df <- d %>%
    dplyr::filter(tf %in% tf_order) %>%
    dplyr::group_by(.data[[class_col]], tf) %>%
    dplyr::slice_min(`P-value`, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(log2fc = log2((pct_target + 0.1) / (pct_bg + 0.1)),
                  tf = factor(tf, levels = rev(tf_order)),
                  ClassF = factor(.data[[class_col]], levels = class_levels))
  class_labels <- setNames(sprintf("%s\n(n=%d)", class_levels, n_map[class_levels]), class_levels)
  ggplot(plot_df, aes(x = ClassF, y = tf, size = neglog10p, color = log2fc)) +
    geom_point() +
    scale_size_continuous(name = "-log10(P)", range = c(0.8, 5)) +
    scale_color_gradient2(low = "#4575B4", mid = "grey90", high = "#D73027", midpoint = 0, name = "log2(FC)") +
    scale_x_discrete(labels = class_labels) +
    labs(x = NULL, y = NULL, title = title, subtitle = subtitle) +
    theme_bw(base_size = 8) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 6.5),
          axis.text.y = element_text(size = 6.5),
          plot.title = element_text(face = "bold", size = 9.5),
          plot.subtitle = element_text(size = 6.5),
          legend.key.size = unit(0.3, "cm"), legend.text = element_text(size = 6), legend.title = element_text(size = 6))
}

panel_a <- build_motif_bubble(taskA, "pattern_class", pattern_order,
                               "A. Which TFs open each temporal pattern class?", "32수 Task A: motif enrichment", pattern_n)
panel_b <- build_motif_bubble(taskC, "concordance_class", conc_levels,
                               "B. Which TFs open each concordance category?", "39수 Task C: motif enrichment", conc_n)

# ── Panel C: 유의 motif(TF) Jaccard 교차 — A와 B를 잇는 다리 (신규 계산) ──
sig_tf_set <- function(combined, class_col, class_val) {
  sub <- combined[combined[[class_col]] == class_val, ]
  if (nrow(sub) == 0) return(character(0))
  qv <- suppressWarnings(as.numeric(sub[["q-value (Benjamini)"]]))
  unique(shorten_motif(sub$`Motif Name`[!is.na(qv) & qv <= QVAL_CUT]))
}
jaccard <- function(a, b) if (length(a) == 0 || length(b) == 0) 0 else length(intersect(a, b)) / length(union(a, b))

jac_rows <- list()
for (pc in pattern_order) {
  a_set <- sig_tf_set(taskA, "pattern_class", pc)
  for (cl in conc_levels) {
    b_set <- sig_tf_set(taskC, "concordance_class", cl)
    j <- jaccard(a_set, b_set)
    jac_rows[[length(jac_rows) + 1]] <- data.frame(
      pattern_class = pc, concordance_class = cl, jaccard = j,
      n_shared_tf = length(intersect(a_set, b_set)), n_pattern_tf = length(a_set), n_conc_tf = length(b_set)
    )
  }
}
jac_df <- dplyr::bind_rows(jac_rows)
jac_csv <- file.path(motif_dir, "pattern_x_concordance_motif_jaccard.csv")
write.csv(jac_df, jac_csv, row.names = FALSE)
message(sprintf("[41] motif Jaccard 교차표 저장: %s (기준: q-value(Benjamini)<=%.2g)", jac_csv, QVAL_CUT))
print(jac_df[order(-jac_df$jaccard), ])

# Jaccard 교차 히트맵은 계산/CSV는 유지(12번 fig-atlas 번들에 원본 데이터로 보존)하되
# summary figure에서는 제외한다 — 40번(GO)과 동일 이유(사용자 확인 2026-09-02):
# "D가 있는 상황에서 간접 신호는 더 약하고, Jaccard 수치 자체도 추상적".

# ── Panel C: gene-level 교차(Task D) — 직접 확인 ──
panel_c <- build_motif_bubble(taskD, "combo", combo_order,
                               "C. Direct gene-level intersection: which TFs open A ∩ B?", "39수 Task D: motif enrichment", combo_n)

# ── 합성 ──
top_row <- patchwork::wrap_plots(list(panel_a, panel_b), ncol = 2, widths = c(1, 0.75))
final_fig <- patchwork::wrap_plots(list(top_row, panel_c), ncol = 1, heights = c(1.6, 1.6))
final_fig <- final_fig + patchwork::plot_annotation(
  title = "Motif Enrichment Summary: Pattern Class × ATAC-RNA Concordance",
  subtitle = "A/B로 두 축을 따로 보고 → C로 gene-level 직접 교집합 확인 (간접 term-level 교차는 12번 번들 참고)",
  theme = theme(plot.title = element_text(face = "bold", size = 13), plot.subtitle = element_text(size = 9))
)

out_png <- file.path(motif_dir, "motif_summary_figure.png")
out_pdf <- file.path(motif_dir, "motif_summary_figure.pdf")
ggsave(out_png, final_fig, width = 13, height = 11, bg = "white", dpi = 300, limitsize = FALSE)
ggsave(out_pdf, final_fig, width = 13, height = 11, bg = "white", limitsize = FALSE)
message(sprintf("[41_compose_motif_summary_figure] 저장: %s / %s", out_png, out_pdf))

prov_df <- data.frame(
  Panel = c("A", "B", "C"),
  `Source File` = c(paste(file.path(taskA_dirs, "knownResults.txt"), collapse = " | "),
                     paste(file.path(taskC_dirs, "knownResults.txt"), collapse = " | "),
                     paste(file.path(taskD_dirs, "knownResults.txt"), collapse = " | ")),
  Processing = c(
    "32번 Task A 5개 클래스 knownResults.txt 결합, top5/class(P-value asc) 합집합 bubble(size=-log10P, color=log2 fold enrichment)",
    "39번 Task C 3개 카테고리 knownResults.txt 결합, top5/category bubble",
    "39번 Task D 6개 조합 knownResults.txt 결합, top5/combo bubble. (구 Panel C: 32번 Task A / 39번 Task C 유의 motif Jaccard — summary figure에서 제외, 12번 fig-atlas 번들에 원본 데이터로 보존)"
  ),
  check.names = FALSE, stringsAsFactors = FALSE
)
write.csv(prov_df, file.path(motif_dir, "motif_summary_figure_provenance.csv"), row.names = FALSE)

message("\n[41_compose_motif_summary_figure] Done.")
