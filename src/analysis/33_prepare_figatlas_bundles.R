#!/usr/bin/env Rscript
# 33_prepare_figatlas_bundles.R
#
# docs/contracts/new_plot_type_contract.md(fig-atlas-template)에 맞춰, 이번 세션에서
# 만든 결과 중 기존 10개 plot_type(volcano/go_cluster_dot/.../cross_condition_*)에
# 해당하지 않는 "신규 타입" 4개를 raw_data/ 번들로 패키징한다.
#   - motif_enrichment_by_pattern  (32번 Task A: 패턴 클래스 5개 x 공통 background)
#   - motif_enrichment_persistent_vs_acute1d (32번 Task B: 직접 대조)
#   - ts_clusters(temporal_pattern)  (30번: anchor 유전자의 human 시간 패턴 클래스)
#   - atac_rna_concordance  (31번: ATAC-RNA concordance)
#
# 번들 구조(계약서 §1):
#   raw_data/<study>/<project_name>/<bundle_name>/
#     inputs/data.csv        전체 원본 행(유의성 필터/절삭/로그변환 없음)
#     metadata/metadata.yaml figure_id, plot_type, data_source, plot_params
#     example/plot.png       참고용 렌더 이미지
#     example/script.R       원본 생성 스크립트
#
# target_matrix heatmap(29번, cross_condition_heatmap 계약서 대상 추정)은 해당
# 계약서를 받는 대로 별도 스크립트에서 처리한다 — 이 스크립트 범위 밖.
#
# 사용법: Rscript 33_prepare_figatlas_bundles.R <cross_dataset_config.yaml>

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
  library(ggplot2)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("Usage: Rscript 33_prepare_figatlas_bundles.R <cross_dataset_config.yaml>")
cross_cfg <- yaml::read_yaml(args[1])
output_dir <- cross_cfg$output_dir %||% stop("[FATAL] output_dir not set.")
motif_dir  <- file.path(output_dir, "motif_by_pattern")

study        <- "cross_species_hiy-mouse-vs-human"
project_name <- "anchor_human_Acute_1D_vs_Control"
raw_root <- file.path("raw_data", study, project_name)
dir.create(raw_root, recursive = TRUE, showWarnings = FALSE)
message(sprintf("[33_prepare_figatlas_bundles] 번들 루트: %s", raw_root))

make_bundle_dirs <- function(bundle_name) {
  b <- file.path(raw_root, bundle_name)
  for (sub in c("inputs", "metadata", "example")) dir.create(file.path(b, sub), recursive = TRUE, showWarnings = FALSE)
  b
}

write_metadata <- function(bundle_dir, figure_id, plot_type, data_source, plot_params) {
  meta <- list(figure_id = figure_id, plot_type = plot_type, data_source = data_source, plot_params = plot_params)
  yaml::write_yaml(meta, file.path(bundle_dir, "metadata", "metadata.yaml"))
}

shorten_motif <- function(x) trimws(sub("\\(.*", "", as.character(x)))

read_known <- function(path) {
  read.table(path, header = TRUE, sep = "\t", fill = TRUE, check.names = FALSE, quote = "", comment.char = "")
}

# =================================================================
# Bundle 1: motif_enrichment_by_pattern (Task A, 5개 클래스 전체)
# =================================================================
message("\n[Bundle 1] motif_enrichment_by_pattern")
b1 <- make_bundle_dirs("motif_enrichment_by_pattern")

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
write.csv(combined_known, file.path(b1, "inputs", "data.csv"), row.names = FALSE)
message(sprintf("  data.csv: %d rows (%d classes x ~%d motifs)", nrow(combined_known), length(class_dirs), nrow(all_known[[1]])))

# 참고용 example plot: 클래스별 top5 distinct motif(TF명 기준) 합집합 x 클래스 bubble grid
top_per_class <- combined_known %>%
  dplyr::mutate(tf = shorten_motif(`Motif Name`),
                pct_target = suppressWarnings(as.numeric(sub("%", "", `% of Target Sequences with Motif`))),
                pct_bg = suppressWarnings(as.numeric(sub("%", "", `% of Background Sequences with Motif`)))) %>%
  dplyr::group_by(pattern_class) %>%
  dplyr::arrange(`P-value`) %>%
  dplyr::slice_head(n = 5) %>%
  dplyr::ungroup()
motif_order <- unique(top_per_class$tf)
plot_df <- combined_known %>%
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
                pattern_class = factor(pattern_class, levels = c("acute1d_only", "acute_track_only",
                                                                  "intermittent_chronic_reopening",
                                                                  "delayed_chronic_onset", "persistent_up")))
p1 <- ggplot(plot_df, aes(x = pattern_class, y = tf, size = neglog10p, color = log2fc)) +
  geom_point() +
  scale_size_continuous(name = "-log10(P)", range = c(1, 8)) +
  scale_color_gradient2(low = "#4575B4", mid = "grey90", high = "#D73027", midpoint = 0, name = "log2(FC)") +
  labs(x = NULL, y = NULL, title = "HOMER Known Motif Enrichment by Temporal Pattern Class",
       subtitle = "Target = pattern class peaks, Background = all anchor Promoter&UP peaks (n=8302)") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), plot.title = element_text(face = "bold"))
ggsave(file.path(b1, "example", "plot.png"), p1, width = 9, height = 7, bg = "white")
file.copy("src/analysis/32_motif_enrichment_by_pattern.R", file.path(b1, "example", "script.R"), overwrite = TRUE)

write_metadata(
  b1, figure_id = "motif_enrichment_by_pattern", plot_type = "motif_enrichment_bubble_grid",
  data_source = "HOMER findMotifsGenome.pl 4.11 (32_motif_enrichment_by_pattern.R Task A)",
  plot_params = list(
    class_col = "pattern_class", motif_col = "Motif Name", pvalue_col = "P-value",
    logp_col = "Log P-value", pct_target_col = "% of Target Sequences with Motif",
    pct_bg_col = "% of Background Sequences with Motif", n_target_col = "n_target",
    class_order = c("acute1d_only", "acute_track_only", "intermittent_chronic_reopening",
                     "delayed_chronic_onset", "persistent_up"),
    top_n_per_class_for_example = 5,
    background_description = "shared across all classes: all anchor(human Acute_1D_vs_Control) Promoter&UP peaks, n=8302",
    dot_size_field = "neglog10_pvalue", dot_color_field = "log2_fold_enrichment(pct_target/pct_bg)"
  )
)
message(sprintf("  Bundle 저장 완료: %s", b1))

# =================================================================
# Bundle 2: motif_enrichment_persistent_vs_acute1d (Task B)
# =================================================================
message("\n[Bundle 2] motif_enrichment_persistent_vs_acute1d")
b2 <- make_bundle_dirs("motif_enrichment_persistent_vs_acute1d")

taskB_dir <- file.path(motif_dir, "taskB", "persistent_up_vs_acute1d_only")
taskB_known <- read_known(file.path(taskB_dir, "knownResults.txt"))
write.csv(taskB_known, file.path(b2, "inputs", "data.csv"), row.names = FALSE)
message(sprintf("  data.csv: %d rows", nrow(taskB_known)))

bzip_family <- c("Bach2", "Atf7", "Jun-AP1", "Fosl2", "NF-E2", "AP-1", "Bach1", "Fos", "Jun", "Atf3")
plotB_df <- taskB_known %>%
  dplyr::mutate(tf = shorten_motif(`Motif Name`),
                pct_target = suppressWarnings(as.numeric(sub("%", "", `% of Target Sequences with Motif`))),
                pct_bg = suppressWarnings(as.numeric(sub("%", "", `% of Background Sequences with Motif`))),
                neglog10p = -`Log P-value` / log(10),
                is_bzip = tf %in% bzip_family) %>%
  dplyr::arrange(`P-value`) %>%
  dplyr::slice_head(n = 15) %>%
  dplyr::mutate(tf = make.unique(tf), tf = factor(tf, levels = rev(tf)))

p2 <- ggplot(plotB_df, aes(x = neglog10p, y = tf, color = is_bzip)) +
  geom_segment(aes(x = 0, xend = neglog10p, y = tf, yend = tf), linewidth = 0.9) +
  geom_point(size = 3.5) +
  scale_color_manual(values = c(`TRUE` = "#D73027", `FALSE` = "grey50"), guide = "none") +
  labs(x = "-log10(P-value)", y = NULL,
       title = "persistent_up vs acute1d_only: Direct Motif Contrast",
       subtitle = "Target = persistent_up (n=48), Background = acute1d_only (n=3082); red = bZIP/AP-1 family") +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))
ggsave(file.path(b2, "example", "plot.png"), p2, width = 8, height = 6, bg = "white")
file.copy("src/analysis/32_motif_enrichment_by_pattern.R", file.path(b2, "example", "script.R"), overwrite = TRUE)

write_metadata(
  b2, figure_id = "motif_enrichment_persistent_vs_acute1d", plot_type = "motif_enrichment_lollipop",
  data_source = "HOMER findMotifsGenome.pl 4.11 (32_motif_enrichment_by_pattern.R Task B)",
  plot_params = list(
    motif_col = "Motif Name", pvalue_col = "P-value", logp_col = "Log P-value",
    pct_target_col = "% of Target Sequences with Motif", pct_bg_col = "% of Background Sequences with Motif",
    target_class = "persistent_up (n=48)", background_class = "acute1d_only (n=3082)",
    top_n_for_example = 15, highlight_family = "bZIP/AP-1", highlight_members = bzip_family
  )
)
message(sprintf("  Bundle 저장 완료: %s", b2))

# =================================================================
# Bundle 3: ts_clusters(temporal_pattern) — 30번 결과, 전체 원본
# =================================================================
message("\n[Bundle 3] ts_clusters(temporal_pattern)")
b3 <- make_bundle_dirs("ts_clusters_temporal_pattern")
file.copy(pattern_csv, file.path(b3, "inputs", "data.csv"), overwrite = TRUE)
message(sprintf("  data.csv: %d rows (30번 출력 그대로)", nrow(pop)))

trend_png <- file.path(output_dir, "temporal_pattern_trend_human_Acute_1D_vs_Control_Promoter_up.png")
if (file.exists(trend_png)) file.copy(trend_png, file.path(b3, "example", "plot.png"), overwrite = TRUE)
file.copy("src/analysis/30_cluster_anchor_temporal_pattern.R", file.path(b3, "example", "script.R"), overwrite = TRUE)

human_cols <- grep("__signed$", colnames(pop), value = TRUE)
write_metadata(
  b3, figure_id = "ts_clusters_temporal_pattern", plot_type = "ts_clusters",
  data_source = "29/30_run_target_discovery_matrix.R & cluster_anchor_temporal_pattern.R (fdr_cutoff=0.05)",
  plot_params = list(
    gene_col = "human_symbol", class_col = "pattern_class",
    condition_cols = human_cols,
    condition_order = c("Acute_1D_vs_Control", "Acute_3D_vs_Control", "Chronic_24H_vs_Control", "Chronic_48H_vs_Control"),
    value_type = "signed -log10(padj), sign=direction of log2FoldChange",
    fdr_cutoff = 0.05,
    population_filter = "anchor_feature=='Promoter' & anchor_signed>0 (human Acute_1D anchor)"
  )
)
message(sprintf("  Bundle 저장 완료: %s", b3))

# =================================================================
# Bundle 4: atac_rna_concordance — 31번 결과, 전체 원본
# =================================================================
message("\n[Bundle 4] atac_rna_concordance")
b4 <- make_bundle_dirs("atac_rna_concordance")
conc_csv <- file.path(output_dir, "temporal_pattern_genes_human_Acute_1D_vs_Control_Promoter_up_rna_concordance.csv")
file.copy(conc_csv, file.path(b4, "inputs", "data.csv"), overwrite = TRUE)
conc_df <- read.csv(conc_csv, check.names = FALSE, stringsAsFactors = FALSE)
message(sprintf("  data.csv: %d rows", nrow(conc_df)))

bar_png <- file.path(output_dir, "temporal_pattern_genes_human_Acute_1D_vs_Control_Promoter_up_rna_concordance_by_pattern.png")
if (file.exists(bar_png)) file.copy(bar_png, file.path(b4, "example", "plot.png"), overwrite = TRUE)
file.copy("src/analysis/31_match_atac_rna_concordance.R", file.path(b4, "example", "script.R"), overwrite = TRUE)

concordance_cols <- grep("^concordance_", colnames(conc_df), value = TRUE)
write_metadata(
  b4, figure_id = "atac_rna_concordance", plot_type = "concordance_stacked_bar",
  data_source = "31_match_atac_rna_concordance.R (RNA-Seq_DE_GO_analysis/2026-06-hiy-human-rna-qcpass-1, fdr_cutoff=0.05)",
  plot_params = list(
    gene_col = "human_symbol", class_col = "pattern_class",
    concordance_cols = concordance_cols,
    concordance_levels = c("concordant", "discordant_atac_only", "discordant_opposite", "rna_untested"),
    concordance_colors = list(concordant = "#2E8B57", discordant_atac_only = "#BDBDBD",
                               discordant_opposite = "#D62728", rna_untested = "#F0E442"),
    default_anchor_condition = "Acute_1D_vs_Control"
  )
)
message(sprintf("  Bundle 저장 완료: %s", b4))

# =================================================================
# Bundle 5: cross_species_target_matrix — 29번 결과, 전체 원본
#
# cross_condition_bundle_contract.md(GO/KEGG term x condition 전용)와
# integrated_bundle_contract.md(같은 종 내 sample-level raw expression 전용)를 검토한
# 결과 둘 다 스키마가 안 맞음(우리 데이터는 유전자 단위 + 종간 pair-level signed 통계량) —
# new_plot_type_contract.md 기준 신규 타입으로 제출한다.
# =================================================================
message("\n[Bundle 5] cross_species_target_matrix")
b5 <- make_bundle_dirs("cross_species_target_matrix")

tm_csv <- file.path(output_dir, "target_matrix_full_human_Acute_1D_vs_Control.csv")
tm_df <- read.csv(tm_csv, check.names = FALSE, stringsAsFactors = FALSE)
file.copy(tm_csv, file.path(b5, "inputs", "data.csv"), overwrite = TRUE)
message(sprintf("  data.csv: %d rows (29번 출력 그대로, 절삭 없음)", nrow(tm_df)))

tm_png <- file.path(output_dir, "target_matrix_heatmap_human_Acute_1D_vs_Control.png")
if (file.exists(tm_png)) file.copy(tm_png, file.path(b5, "example", "plot.png"), overwrite = TRUE)
file.copy("src/analysis/29_run_target_discovery_matrix.R", file.path(b5, "example", "script.R"), overwrite = TRUE)

signed_cols <- grep("__signed$", colnames(tm_df), value = TRUE)
tested_cols <- grep("__tested$", colnames(tm_df), value = TRUE)
write_metadata(
  b5, figure_id = "cross_species_target_matrix", plot_type = "cross_species_target_matrix",
  data_source = "29_run_target_discovery_matrix.R (babelgene ortholog mapping, fdr_cutoff=0.05)",
  plot_params = list(
    gene_col = "human_symbol", anchor_gene_col = "anchor_gene_name", anchor_peak_col = "anchor_peak_id",
    anchor_feature_col = "anchor_feature", value_type = "signed -log10(padj), sign=direction of log2FoldChange",
    condition_signed_cols = signed_cols, condition_tested_cols = tested_cols,
    species_condition_order = c(paste0("mouse::", cross_cfg$pairs), paste0("human::", cross_cfg$pairs)),
    ranking_metric_for_example = "mouse_reversal_persistence (desc), then abs(anchor_signed) (desc)",
    top_n_for_example = 40,
    fdr_cutoff = 0.05,
    anchor = "human::Acute_1D_vs_Control",
    caveat = "nearest-gene assignment reliability is asymmetric between species (promoter-proximal human peaks more reliable than distal/intronic-skewed mouse peaks)"
  )
)
message(sprintf("  Bundle 저장 완료: %s", b5))

# =================================================================
# Bundle 6-9: GO enrichment (36/37/38번) — de_go_bundle_contract.md의
# go_cluster_dot(UP/DOWN 2방향, 사전 클러스터링된 대표 term)과 스키마가 안 맞음
# (우리는 5개 패턴 클래스/3개 concordance 카테고리/6개 교차 조합이고, 클러스터링도
# 안 함) — new_plot_type_contract.md 기준 신규 타입으로 제출.
# =================================================================
go_dir <- file.path(output_dir, "pattern_class_go")

# ---- Bundle 6: pattern_class_go (36번, 5개 클래스) ----
message("\n[Bundle 6] pattern_class_go")
b6 <- make_bundle_dirs("pattern_class_go")
pc_files <- list.files(go_dir, pattern = "^pattern_class_.*_BP\\.csv$", full.names = TRUE)
pc_names <- sub("^pattern_class_(.*)_BP\\.csv$", "\\1", basename(pc_files))
pc_combined <- dplyr::bind_rows(Map(function(f, pc) {
  d <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  d$pattern_class <- pc
  d
}, pc_files, pc_names))
write.csv(pc_combined, file.path(b6, "inputs", "data.csv"), row.names = FALSE)
message(sprintf("  data.csv: %d rows (%d classes)", nrow(pc_combined), length(pc_files)))
bubble6_png <- file.path(go_dir, "pattern_class_go_bubble.png")
if (file.exists(bubble6_png)) file.copy(bubble6_png, file.path(b6, "example", "plot.png"), overwrite = TRUE)
file.copy("src/analysis/36_run_pattern_class_go.R", file.path(b6, "example", "script.R"), overwrite = TRUE)
write_metadata(
  b6, figure_id = "pattern_class_go", plot_type = "go_enrichment_bubble_grid",
  data_source = "clusterProfiler::enrichGO 4.x (36_run_pattern_class_go.R, ont=BP)",
  plot_params = list(
    class_col = "pattern_class", term_id_col = "ID", description_col = "Description",
    generatio_col = "GeneRatio", bgratio_col = "BgRatio", pvalue_col = "pvalue",
    padj_col = "p.adjust", qvalue_col = "qvalue", count_col = "Count",
    class_order = pc_names, pvalue_cutoff_for_example = 0.05, qvalue_cutoff_for_example = 0.25,
    top_n_per_class_for_example = 5, universe = "whole-genome (not specified, org.Hs.eg.db default)"
  )
)
message(sprintf("  Bundle 저장 완료: %s", b6))

# ---- Bundle 7: concordance_go (37번 GO part, 3개 카테고리) ----
message("\n[Bundle 7] concordance_go")
b7 <- make_bundle_dirs("concordance_go")
conc_levels <- c("concordant", "discordant_atac_only", "discordant_opposite")
conc_files <- file.path(go_dir, sprintf("concordance_%s_BP.csv", conc_levels))
conc_combined <- dplyr::bind_rows(Map(function(f, cl) {
  if (!file.exists(f)) return(NULL)
  d <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  d$concordance_class <- cl
  d
}, conc_files, conc_levels))
write.csv(conc_combined, file.path(b7, "inputs", "data.csv"), row.names = FALSE)
message(sprintf("  data.csv: %d rows (%d categories)", nrow(conc_combined), length(conc_levels)))

# 참고용 example plot (37번은 Jaccard heatmap만 만들었으므로 여기서 즉석 생성)
# sig_conc(유의만)를 베이스로 써서 유의하지 않은 칸은 빈칸으로 둔다(40번과 동일 관례,
# 2026-09-02 확인).
sig_conc <- conc_combined %>% dplyr::filter(p.adjust <= 0.05, qvalue <= 0.25)
top5_conc <- sig_conc %>%
  dplyr::group_by(concordance_class) %>%
  dplyr::arrange(p.adjust) %>%
  dplyr::slice_head(n = 5) %>%
  dplyr::ungroup()
if (nrow(top5_conc) > 0) {
  term_order7 <- unique(top5_conc$Description)
  plot_df7 <- sig_conc %>%
    dplyr::filter(Description %in% term_order7) %>%
    dplyr::group_by(concordance_class, Description) %>%
    dplyr::slice_min(p.adjust, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(GeneRatioNum = sapply(strsplit(GeneRatio, "/"), function(x) as.numeric(x[1]) / as.numeric(x[2])),
                  Description = factor(Description, levels = rev(term_order7)),
                  concordance_class = factor(concordance_class, levels = conc_levels))
  conc_pool_df7 <- conc_df[conc_df[["rna_tested_Acute_1D_vs_Control"]] == TRUE, ]
  conc_n7 <- setNames(sapply(conc_levels, function(cl) sum(conc_pool_df7[["concordance_Acute_1D_vs_Control"]] == cl, na.rm = TRUE)), conc_levels)
  conc_labels7 <- setNames(sprintf("%s\n(n=%d)", conc_levels, conc_n7), conc_levels)
  p7 <- ggplot(plot_df7, aes(x = concordance_class, y = Description, size = GeneRatioNum, color = -log10(p.adjust))) +
    geom_point() +
    scale_size_continuous(name = "GeneRatio", range = c(1, 7)) +
    scale_color_viridis_c(name = "-log10\n(p.adjust)") +
    scale_x_discrete(labels = conc_labels7) +
    labs(x = NULL, y = NULL, title = "GO(BP) Enrichment by ATAC-RNA Concordance Category") +
    theme_bw(base_size = 9) +
    theme(axis.text.x = element_text(angle = 20, hjust = 1), plot.title = element_text(face = "bold", size = 11))
  ggsave(file.path(b7, "example", "plot.png"), p7, width = 9, height = max(5, 0.32 * length(term_order7) + 2), bg = "white")
}
file.copy("src/analysis/37_run_concordance_go_and_cross_compare.R", file.path(b7, "example", "script.R"), overwrite = TRUE)
write_metadata(
  b7, figure_id = "concordance_go", plot_type = "go_enrichment_bubble_grid",
  data_source = "clusterProfiler::enrichGO 4.x (37_run_concordance_go_and_cross_compare.R Step 1, ont=BP)",
  plot_params = list(
    class_col = "concordance_class", term_id_col = "ID", description_col = "Description",
    generatio_col = "GeneRatio", bgratio_col = "BgRatio", pvalue_col = "pvalue",
    padj_col = "p.adjust", qvalue_col = "qvalue", count_col = "Count",
    class_order = conc_levels, pvalue_cutoff_for_example = 0.05, qvalue_cutoff_for_example = 0.25,
    top_n_per_class_for_example = 5, population = "human Acute_1D anchor genes with rna_tested==TRUE (n=5184), pooled across all pattern classes"
  )
)
message(sprintf("  Bundle 저장 완료: %s", b7))

# ---- Bundle 8: pattern_x_concordance_go_jaccard (37번 Step 2) ----
message("\n[Bundle 8] pattern_x_concordance_go_jaccard")
b8 <- make_bundle_dirs("pattern_x_concordance_go_jaccard")
jac_csv <- file.path(go_dir, "pattern_x_concordance_go_jaccard.csv")
file.copy(jac_csv, file.path(b8, "inputs", "data.csv"), overwrite = TRUE)
jac_df <- read.csv(jac_csv, check.names = FALSE, stringsAsFactors = FALSE)
message(sprintf("  data.csv: %d rows (5 classes x 3 concordance)", nrow(jac_df)))
jac_png <- file.path(go_dir, "pattern_x_concordance_go_jaccard.png")
if (file.exists(jac_png)) file.copy(jac_png, file.path(b8, "example", "plot.png"), overwrite = TRUE)
file.copy("src/analysis/37_run_concordance_go_and_cross_compare.R", file.path(b8, "example", "script.R"), overwrite = TRUE)
write_metadata(
  b8, figure_id = "pattern_x_concordance_go_jaccard", plot_type = "go_term_jaccard_heatmap",
  data_source = "37_run_concordance_go_and_cross_compare.R Step 2",
  plot_params = list(
    row_col = "pattern_class", col_col = "concordance_class", value_col = "jaccard",
    n_shared_col = "n_shared_terms", n_row_terms_col = "n_pattern_terms", n_col_terms_col = "n_conc_terms",
    row_order = c("acute1d_only", "acute_track_only", "intermittent_chronic_reopening", "delayed_chronic_onset", "persistent_up"),
    col_order = conc_levels,
    definition = "Jaccard of significant(p.adjust<=0.05, qvalue<=0.25) GO(BP) ID sets between 36번(pattern class) and 37번(concordance category) independently-run enrichments"
  )
)
message(sprintf("  Bundle 저장 완료: %s", b8))

# ---- Bundle 9: gene_level_cross_go (38번, 6개 교차 조합) ----
message("\n[Bundle 9] gene_level_cross_go")
b9 <- make_bundle_dirs("gene_level_cross_go")
cross_files <- list.files(go_dir, pattern = "^cross_.*_BP\\.csv$", full.names = TRUE)
cross_labels <- sub("^cross_(.*)_BP\\.csv$", "\\1", basename(cross_files))
cross_combined <- dplyr::bind_rows(Map(function(f, label) {
  d <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  m <- regmatches(label, regexpr("_x_(concordant|discordant_atac_only)$", label))
  cl <- sub("^_x_", "", m)
  pc <- sub(sprintf("_x_%s$", cl), "", label)
  d$pattern_class <- pc
  d$concordance_class <- cl
  d
}, cross_files, cross_labels))
write.csv(cross_combined, file.path(b9, "inputs", "data.csv"), row.names = FALSE)
message(sprintf("  data.csv: %d rows (%d combos)", nrow(cross_combined), length(cross_files)))
bubble9_png <- file.path(go_dir, "gene_level_cross_go_bubble.png")
if (file.exists(bubble9_png)) file.copy(bubble9_png, file.path(b9, "example", "plot.png"), overwrite = TRUE)
file.copy("src/analysis/38_run_gene_level_cross_go.R", file.path(b9, "example", "script.R"), overwrite = TRUE)
write_metadata(
  b9, figure_id = "gene_level_cross_go", plot_type = "go_enrichment_bubble_grid",
  data_source = "clusterProfiler::enrichGO 4.x (38_run_gene_level_cross_go.R, ont=BP)",
  plot_params = list(
    class_col = "pattern_class", subclass_col = "concordance_class",
    term_id_col = "ID", description_col = "Description",
    generatio_col = "GeneRatio", bgratio_col = "BgRatio", pvalue_col = "pvalue",
    padj_col = "p.adjust", qvalue_col = "qvalue", count_col = "Count",
    combo_order = cross_labels, pvalue_cutoff_for_example = 0.05, qvalue_cutoff_for_example = 0.25,
    top_n_per_combo_for_example = 5,
    scope = "3 largest pattern classes (acute1d_only/intermittent_chronic_reopening/delayed_chronic_onset) x (concordant/discordant_atac_only); persistent_up/acute_track_only/discordant_opposite excluded for insufficient power"
  )
)
message(sprintf("  Bundle 저장 완료: %s", b9))

# =================================================================
# Bundle 10-12: motif enrichment by concordance / gene-level cross / Jaccard
# (39/41번) — motif_enrichment_by_pattern(Bundle 1)과 동일 관례, concordance 축과
# gene-level 교차 축으로 확장한 버전. 신규 타입.
# =================================================================
conc_levels_m <- c("concordant", "discordant_atac_only", "discordant_opposite")
cross_classes_m <- c("acute1d_only", "intermittent_chronic_reopening", "delayed_chronic_onset")
cross_conc_m    <- c("concordant", "discordant_atac_only")
combo_order_m <- unlist(lapply(cross_classes_m, function(pc) paste0(pc, "_x_", cross_conc_m)))

# ---- Bundle 10: motif_enrichment_by_concordance (39번 Task C) ----
message("\n[Bundle 10] motif_enrichment_by_concordance")
b10 <- make_bundle_dirs("motif_enrichment_by_concordance")
taskC_dirs <- file.path(motif_dir, "taskC", conc_levels_m)
taskC_combined <- dplyr::bind_rows(Map(function(d, cl) {
  kn <- read_known(file.path(d, "knownResults.txt"))
  if (is.null(kn)) return(NULL)
  kn$concordance_class <- cl
  kn
}, taskC_dirs, conc_levels_m))
write.csv(taskC_combined, file.path(b10, "inputs", "data.csv"), row.names = FALSE)
message(sprintf("  data.csv: %d rows (%d categories)", nrow(taskC_combined), length(conc_levels_m)))

top5_c10 <- taskC_combined %>%
  dplyr::mutate(tf = shorten_motif(`Motif Name`)) %>%
  dplyr::group_by(concordance_class) %>% dplyr::arrange(`P-value`) %>% dplyr::slice_head(n = 5) %>% dplyr::ungroup()
tf_order10 <- unique(top5_c10$tf)
plot_df10 <- taskC_combined %>%
  dplyr::mutate(tf = shorten_motif(`Motif Name`),
                pct_target = suppressWarnings(as.numeric(sub("%", "", `% of Target Sequences with Motif`))),
                pct_bg = suppressWarnings(as.numeric(sub("%", "", `% of Background Sequences with Motif`)))) %>%
  dplyr::filter(tf %in% tf_order10) %>%
  dplyr::group_by(concordance_class, tf) %>% dplyr::slice_min(`P-value`, n = 1, with_ties = FALSE) %>% dplyr::ungroup() %>%
  dplyr::mutate(log2fc = log2((pct_target + 0.1) / (pct_bg + 0.1)), neglog10p = -`Log P-value` / log(10),
                tf = factor(tf, levels = rev(tf_order10)), concordance_class = factor(concordance_class, levels = conc_levels_m))
conc_labels10 <- setNames(sprintf("%s\n(n=%d)", conc_levels_m, conc_n7[conc_levels_m]), conc_levels_m)
p10 <- ggplot(plot_df10, aes(x = concordance_class, y = tf, size = neglog10p, color = log2fc)) +
  geom_point() +
  scale_size_continuous(name = "-log10(P)", range = c(1, 7)) +
  scale_color_gradient2(low = "#4575B4", mid = "grey90", high = "#D73027", midpoint = 0, name = "log2(FC)") +
  scale_x_discrete(labels = conc_labels10) +
  labs(x = NULL, y = NULL, title = "HOMER Known Motif Enrichment by ATAC-RNA Concordance",
       subtitle = "Target = concordance category peaks, Background = RNA-tested anchor peaks (n=5184)") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1, size = 8), plot.title = element_text(face = "bold", size = 11))
ggsave(file.path(b10, "example", "plot.png"), p10, width = 8, height = 6, bg = "white")
file.copy("src/analysis/39_motif_enrichment_by_concordance.R", file.path(b10, "example", "script.R"), overwrite = TRUE)
write_metadata(
  b10, figure_id = "motif_enrichment_by_concordance", plot_type = "motif_enrichment_bubble_grid",
  data_source = "HOMER findMotifsGenome.pl 4.11 (39_motif_enrichment_by_concordance.R Task C)",
  plot_params = list(
    class_col = "concordance_class", motif_col = "Motif Name", pvalue_col = "P-value",
    logp_col = "Log P-value", pct_target_col = "% of Target Sequences with Motif",
    pct_bg_col = "% of Background Sequences with Motif",
    class_order = conc_levels_m, top_n_per_class_for_example = 5,
    background_description = "shared: RNA-tested anchor(human Acute_1D_vs_Control) peaks, n=5184"
  )
)
message(sprintf("  Bundle 저장 완료: %s", b10))

# ---- Bundle 11: motif_enrichment_gene_level_cross (39번 Task D) ----
message("\n[Bundle 11] motif_enrichment_gene_level_cross")
b11 <- make_bundle_dirs("motif_enrichment_gene_level_cross")
taskD_dirs <- file.path(motif_dir, "taskD", combo_order_m)
taskD_combined <- dplyr::bind_rows(Map(function(d, label) {
  kn <- read_known(file.path(d, "knownResults.txt"))
  if (is.null(kn)) return(NULL)
  m <- regmatches(label, regexpr("_x_(concordant|discordant_atac_only)$", label))
  cl <- sub("^_x_", "", m)
  pc <- sub(sprintf("_x_%s$", cl), "", label)
  kn$pattern_class <- pc
  kn$concordance_class <- cl
  kn
}, taskD_dirs, combo_order_m))
write.csv(taskD_combined, file.path(b11, "inputs", "data.csv"), row.names = FALSE)
message(sprintf("  data.csv: %d rows (%d combos)", nrow(taskD_combined), length(combo_order_m)))

taskD_combined$combo <- paste0(taskD_combined$pattern_class, "_x_", taskD_combined$concordance_class)
top5_d11 <- taskD_combined %>%
  dplyr::mutate(tf = shorten_motif(`Motif Name`)) %>%
  dplyr::group_by(combo) %>% dplyr::arrange(`P-value`) %>% dplyr::slice_head(n = 5) %>% dplyr::ungroup()
tf_order11 <- unique(top5_d11$tf)
plot_df11 <- taskD_combined %>%
  dplyr::mutate(tf = shorten_motif(`Motif Name`),
                pct_target = suppressWarnings(as.numeric(sub("%", "", `% of Target Sequences with Motif`))),
                pct_bg = suppressWarnings(as.numeric(sub("%", "", `% of Background Sequences with Motif`)))) %>%
  dplyr::filter(tf %in% tf_order11) %>%
  dplyr::group_by(combo, tf) %>% dplyr::slice_min(`P-value`, n = 1, with_ties = FALSE) %>% dplyr::ungroup() %>%
  dplyr::mutate(log2fc = log2((pct_target + 0.1) / (pct_bg + 0.1)), neglog10p = -`Log P-value` / log(10),
                tf = factor(tf, levels = rev(tf_order11)), combo = factor(combo, levels = combo_order_m))
combo_n_m <- setNames(sapply(combo_order_m, function(lbl) {
  parts <- regmatches(lbl, regexpr("_x_(concordant|discordant_atac_only)$", lbl))
  cl <- sub("^_x_", "", parts)
  pc <- sub(sprintf("_x_%s$", cl), "", lbl)
  sum(conc_df$pattern_class == pc & conc_df[["concordance_Acute_1D_vs_Control"]] == cl, na.rm = TRUE)
}), combo_order_m)
combo_labels11 <- setNames(sprintf("%s\n(n=%d)", combo_order_m, combo_n_m), combo_order_m)
p11 <- ggplot(plot_df11, aes(x = combo, y = tf, size = neglog10p, color = log2fc)) +
  geom_point() +
  scale_x_discrete(labels = combo_labels11) +
  scale_size_continuous(name = "-log10(P)", range = c(1, 6)) +
  scale_color_gradient2(low = "#4575B4", mid = "grey90", high = "#D73027", midpoint = 0, name = "log2(FC)") +
  labs(x = NULL, y = NULL, title = "HOMER Known Motif Enrichment: Pattern Class x Concordance (direct intersection)",
       subtitle = "Target = pattern_class ∩ concordance peaks, Background = RNA-tested anchor peaks (n=5184)") +
  theme_bw(base_size = 9) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1, size = 7), plot.title = element_text(face = "bold", size = 10))
ggsave(file.path(b11, "example", "plot.png"), p11, width = 11, height = 6.5, bg = "white")
file.copy("src/analysis/39_motif_enrichment_by_concordance.R", file.path(b11, "example", "script.R"), overwrite = TRUE)
write_metadata(
  b11, figure_id = "motif_enrichment_gene_level_cross", plot_type = "motif_enrichment_bubble_grid",
  data_source = "HOMER findMotifsGenome.pl 4.11 (39_motif_enrichment_by_concordance.R Task D)",
  plot_params = list(
    class_col = "pattern_class", subclass_col = "concordance_class",
    motif_col = "Motif Name", pvalue_col = "P-value", logp_col = "Log P-value",
    pct_target_col = "% of Target Sequences with Motif", pct_bg_col = "% of Background Sequences with Motif",
    combo_order = combo_order_m, top_n_per_combo_for_example = 5,
    background_description = "shared: RNA-tested anchor(human Acute_1D_vs_Control) peaks, n=5184",
    scope = "3 largest pattern classes x (concordant/discordant_atac_only); persistent_up/acute_track_only/discordant_opposite excluded for insufficient power"
  )
)
message(sprintf("  Bundle 저장 완료: %s", b11))

# ---- Bundle 12: pattern_x_concordance_motif_jaccard (41번) ----
message("\n[Bundle 12] pattern_x_concordance_motif_jaccard")
b12 <- make_bundle_dirs("pattern_x_concordance_motif_jaccard")
mjac_csv <- file.path(motif_dir, "pattern_x_concordance_motif_jaccard.csv")
file.copy(mjac_csv, file.path(b12, "inputs", "data.csv"), overwrite = TRUE)
mjac_df <- read.csv(mjac_csv, check.names = FALSE, stringsAsFactors = FALSE)
message(sprintf("  data.csv: %d rows (5 classes x 3 concordance)", nrow(mjac_df)))
pattern_order_m <- c("acute1d_only", "acute_track_only", "intermittent_chronic_reopening", "delayed_chronic_onset", "persistent_up")
mjac_df$pattern_class <- factor(mjac_df$pattern_class, levels = pattern_order_m)
mjac_df$concordance_class <- factor(mjac_df$concordance_class, levels = conc_levels_m)
p12 <- ggplot(mjac_df, aes(x = concordance_class, y = pattern_class, fill = jaccard)) +
  geom_tile(color = "white") +
  geom_text(aes(label = ifelse(n_shared_tf > 0, sprintf("%.2f(%d)", jaccard, n_shared_tf), "")), size = 3) +
  scale_fill_gradient(low = "white", high = "#D73027", limits = c(0, max(0.01, max(mjac_df$jaccard))), name = "Jaccard") +
  labs(x = NULL, y = NULL, title = "Pattern Class x Concordance: Significant Motif (TF) Overlap",
       subtitle = "Jaccard(유의 motif q<=0.05 TF명 집합), 괄호 = 공유 TF 수") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1), plot.title = element_text(face = "bold", size = 11))
ggsave(file.path(b12, "example", "plot.png"), p12, width = 8, height = 6, bg = "white")
file.copy("src/analysis/41_compose_motif_summary_figure.R", file.path(b12, "example", "script.R"), overwrite = TRUE)
write_metadata(
  b12, figure_id = "pattern_x_concordance_motif_jaccard", plot_type = "motif_jaccard_heatmap",
  data_source = "41_compose_motif_summary_figure.R Panel C",
  plot_params = list(
    row_col = "pattern_class", col_col = "concordance_class", value_col = "jaccard",
    n_shared_col = "n_shared_tf", n_row_tf_col = "n_pattern_tf", n_col_tf_col = "n_conc_tf",
    row_order = pattern_order_m, col_order = conc_levels_m,
    definition = "Jaccard of significant(q-value(Benjamini)<=0.05) motif TF-name(shorten_motif) sets between 32번(pattern class, Task A) and 39번(concordance category, Task C) independently-run HOMER runs"
  )
)
message(sprintf("  Bundle 저장 완료: %s", b12))

message("\n[33_prepare_figatlas_bundles] Done. 12개 신규 타입 번들 생성 완료.")
