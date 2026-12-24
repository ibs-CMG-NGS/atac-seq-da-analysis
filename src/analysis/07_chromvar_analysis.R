#!/usr/bin/env Rscript
# 07_chromvar_analysis.R
# TF Activity Analysis using chromVAR + JASPAR2020
# Global analysis: deviation scores computed across ALL samples once,
# then differential TF test run for each pairwise comparison in config.
#
# Usage:
#   Rscript src/analysis/07_chromvar_analysis.R <config> <output_dir>

suppressPackageStartupMessages({
  library(yaml)
  library(chromVAR)
  library(motifmatchr)
  library(SummarizedExperiment)
  library(GenomicRanges)
  library(BiocParallel)
  library(JASPAR2020)
  library(TFBSTools)
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(RColorBrewer)
  library(openxlsx)
})

source("src/utils/load_data.R")
source("src/utils/seqviewer_extra.R")
source("src/utils/tf_deviation_test.R")

`%||%` <- function(a, b) if (!is.null(a)) a else b

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript 07_chromvar_analysis.R <config> <output_dir>")
}
config_file <- args[1]
output_dir  <- args[2]

config <- yaml::read_yaml(config_file)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output_dir, "differential_tf"), recursive = TRUE, showWarnings = FALSE)

message("\n=== chromVAR TF Activity Analysis (Global) ===\n")

# ── Config ─────────────────────────────────────────────────────
chromvar_cfg      <- config$chromvar %||% list()
species           <- config$species
db_cfg            <- config$databases[[species]]
bsgenome_pkg      <- db_cfg$bsgenome
top_tfs_n         <- chromvar_cfg$top_tfs_n         %||% 30
jaspar_collection <- chromvar_cfg$jaspar_collection %||% "CORE"
n_workers         <- chromvar_cfg$n_workers         %||% 1
padj_cutoff       <- config$da_analysis$padj_cutoff  %||% 0.05
group_var         <- config$da_analysis$group_variable
pairs             <- config$da_analysis$pairwise_comparisons

if (.Platform$OS.type == "unix" && n_workers > 1) {
  register(MulticoreParam(n_workers))
} else {
  register(SerialParam())
}

# ── Load BSgenome ──────────────────────────────────────────────
message("BSgenome 로딩: ", bsgenome_pkg)
library(bsgenome_pkg, character.only = TRUE)
bsgenome <- get(bsgenome_pkg)

# ── Load ALL samples ───────────────────────────────────────────
metadata     <- load_metadata(config$metadata_path)
data_list    <- load_featurecounts(config$count_matrix_path, metadata)
count_matrix <- data_list$count_matrix
peak_info    <- data_list$peak_info

message(sprintf("전체 샘플: %d, peaks: %d", ncol(count_matrix), nrow(count_matrix)))

# Peak filtering (전체 샘플 기준)
min_count    <- config$da_analysis$min_peak_count %||% 10
min_sample_n <- config$da_analysis$min_sample_n   %||% 2
keep_peaks   <- rowSums(count_matrix >= min_count) >= min_sample_n
count_matrix <- count_matrix[keep_peaks, , drop = FALSE]
peak_info    <- peak_info[keep_peaks, , drop = FALSE]
message(sprintf("필터링 후 peaks: %d", nrow(count_matrix)))

# ── Build SummarizedExperiment (전체 샘플) ─────────────────────
chr_names <- peak_info$Chr
if (!any(grepl("^chr", chr_names))) {
  chr_names <- paste0("chr", chr_names)
  message("  'chr' prefix 추가 (UCSC 형식)")
}

# 표준 염색체만 유지 (GRCh38/GRCm39 primary_assembly의 unplaced/alt scaffold
# accession들 — 예: GL000008.2, KI270762v1_alt — 은 UCSC BSgenome에 없거나
# 이름이 달라 addGCBias()에서 실패하므로 제외)
keep_chr <- chr_names %in% GenomeInfoDb::standardChromosomes(bsgenome)
if (!all(keep_chr)) {
  message(sprintf("  표준 염색체만 유지: %d -> %d peaks (scaffold/alt %d개 제외)",
                   length(keep_chr), sum(keep_chr), sum(!keep_chr)))
  count_matrix <- count_matrix[keep_chr, , drop = FALSE]
  peak_info    <- peak_info[keep_chr, , drop = FALSE]
  chr_names    <- chr_names[keep_chr]
}

peaks_gr <- GRanges(
  seqnames = chr_names,
  ranges   = IRanges(start = as.integer(peak_info$Start),
                     end   = as.integer(peak_info$End))
)
se <- SummarizedExperiment(
  assays    = list(counts = count_matrix),
  rowRanges = peaks_gr,
  colData   = DataFrame(metadata[colnames(count_matrix), , drop = FALSE])
)

# ── GC bias ────────────────────────────────────────────────────
message("GC bias 계산 중...")
se <- addGCBias(se, genome = bsgenome)

# ── JASPAR2020 motifs ──────────────────────────────────────────
message("JASPAR2020 motif 로딩: collection = ", jaspar_collection)
motifs <- getMatrixSet(
  JASPAR2020,
  opts = list(collection   = jaspar_collection,
              tax_group    = "vertebrates",
              all_versions = FALSE)
)
message(sprintf("  %d motifs 로드됨", length(motifs)))

# ── Motif-peak matching ────────────────────────────────────────
message("Motif-peak 매칭 중...")
motif_ix <- matchMotifs(motifs, se, genome = bsgenome)

# ── Background peaks ───────────────────────────────────────────
message("Background peaks 계산 중...")
set.seed(chromvar_cfg$seed %||% 1)   # 배경 peak 추출이 무작위라 다시 돌려도 같은 값이 나오게 한다
bg <- getBackgroundPeaks(se, niterations = 200)

# ── Compute deviations (전체 샘플, 1회) ───────────────────────
message("Chromatin deviations 계산 중...")
dev   <- computeDeviations(object = se, annotations = motif_ix,
                           background_peaks = bg)
z_mat <- deviationScores(dev)   # motifs × all samples

# ── SeqViewer: 시료별 deviation 행렬, peak별 motif 자리 ────────
if (config$seqviewer$run_export %||% TRUE) {
  tf_names   <- setNames(name(motifs), ID(motifs))
  conditions <- paste(unique(metadata[colnames(z_mat), group_var]), collapse = " / ")
  motif_note <- sprintf("JASPAR2020 %s vertebrates", jaspar_collection)

  sv_export_extra(
    data.frame(motif_id = rownames(z_mat), tf = unname(tf_names[rownames(z_mat)]),
               z_mat, check.names = FALSE, row.names = NULL),
    "chromvar_dev",
    list(alias = "chromVAR deviation z-scores (all samples)", dataset_type = "sample_matrix",
         matrix_kind = "chromvar_dev", experiment_condition = conditions,
         samples = as.list(colnames(z_mat)), notes = paste("chromVAR deviationScores,", motif_note),
         tags = list("chromVAR", "TF", "ATAC")),
    config)

  # 위 motif_ix와 같은 매칭을 점수와 함께 다시 구한다 (chromVAR 입력은 건드리지 않는다)
  scored <- matchMotifs(motifs, se, genome = bsgenome, out = "scores")
  hits   <- as(motifMatches(scored), "TsparseMatrix")
  hits   <- cbind(hits@i + 1L, hits@j + 1L)
  sites  <- data.frame(
    peak_id   = peak_info$Geneid[hits[, 1]],
    motif_id  = ID(motifs)[hits[, 2]],
    tf        = unname(tf_names[ID(motifs)[hits[, 2]]]),
    evidence  = "motif_match",
    condition = NA_character_,
    score     = round(as.numeric(motifScores(scored)[hits]), 2)
  ) %>% arrange(motif_id, peak_id)
  sv_export_extra(
    arrow_table(sites, schema = schema(peak_id = string(), motif_id = string(), tf = string(),
                                       evidence = string(), condition = string(), score = float32())),
    "peak_motif_match",
    list(alias = "TF motif sites per peak", dataset_type = "peak_tf_sites", evidence = "motif_match",
         experiment_condition = conditions, notes = paste("motifmatchr p < 5e-5,", motif_note),
         tags = list("motif", "TF", "ATAC")),
    config, compression = "zstd", chunk_size = 500000L)
}

# ── TF variability (전체 샘플 기준) ───────────────────────────
var_res <- computeVariability(dev)
var_df  <- as.data.frame(var_res) %>%
  rownames_to_column("motif") %>%
  arrange(desc(variability))

write.csv(var_df, file.path(output_dir, "tf_variability.csv"), row.names = FALSE)
message(sprintf("TF variability 저장: %d motifs", nrow(var_df)))

# Variability barplot (전체 샘플)
top_var <- var_df %>% slice_head(n = top_tfs_n)
p_var <- ggplot(top_var, aes(x = reorder(motif, variability), y = variability)) +
  geom_col(fill = "#5B8DB8", alpha = 0.85) +
  coord_flip() +
  labs(title = sprintf("Top %d Variable TFs (All Samples)", top_tfs_n),
       x = NULL, y = "Variability") +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))
ggsave(file.path(output_dir, "tf_variability_plot.png"),
       p_var, width = 8, height = max(4, top_tfs_n * 0.32), dpi = 150)

# ── Deviation heatmap (전체 샘플 × top TFs) ───────────────────
top_motifs <- head(var_df$motif, top_tfs_n)
heat_mat   <- z_mat[top_motifs, , drop = FALSE]

conditions  <- metadata[colnames(heat_mat), group_var, drop = TRUE]
cond_levels <- unique(conditions)
n_grp  <- length(cond_levels)
pal    <- setNames(
  colorRampPalette(brewer.pal(min(n_grp, 9), "Set1"))(n_grp),
  cond_levels
)
ann_col <- data.frame(condition = conditions, row.names = colnames(heat_mat))

png(file.path(output_dir, "tf_deviation_heatmap.png"),
    width = max(900, ncol(heat_mat) * 40 + 300),
    height = max(600, top_tfs_n * 22), res = 120)
pheatmap(heat_mat,
         annotation_col    = ann_col,
         annotation_colors = list(condition = pal),
         scale             = "row",
         show_rownames     = TRUE,
         show_colnames     = TRUE,
         fontsize_row      = 8,
         fontsize          = 10,
         main = sprintf("TF Activity Z-score — All Samples (top %d TFs)", top_tfs_n))
dev.off()
message("TF deviation heatmap 저장 완료")

# ── Group-mean heatmap (조건별 평균 deviation score) ──────────
message("Group-mean heatmap 생성 중...")
group_mean_mat <- sapply(cond_levels, function(cond) {
  samp_idx <- which(metadata[colnames(z_mat), group_var] == cond)
  rowMeans(z_mat[top_motifs, samp_idx, drop = FALSE], na.rm = TRUE)
})
colnames(group_mean_mat) <- cond_levels

png(file.path(output_dir, "tf_activity_heatmap_by_group.png"),
    width  = max(600, n_grp * 80 + 350),
    height = max(600, top_tfs_n * 22),
    res    = 120)
pheatmap(group_mean_mat,
         scale         = "row",
         cluster_cols  = FALSE,
         show_rownames = TRUE,
         fontsize_row  = 8,
         fontsize      = 10,
         color         = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
         main = sprintf("TF Activity — Group Means (top %d TFs)", top_tfs_n))
dev.off()
message("Group-mean heatmap 저장 완료")

# ── Pairwise differential TF activity ─────────────────────────
message("\n=== Pairwise Differential TF Analysis ===")
tf_fit <- fit_tf_deviation(z_mat, metadata[colnames(z_mat), group_var, drop = TRUE])
diff_results <- list()   # 나중에 Excel 요약에 사용

for (pair in pairs) {
  compare_group <- pair[[1]]
  base_group    <- pair[[2]]
  pair_name     <- sprintf("%s_vs_%s", compare_group, base_group)
  message(sprintf("\n  [%s]", pair_name))

  compare_idx <- which(metadata[colnames(z_mat), group_var] == compare_group)
  base_idx    <- which(metadata[colnames(z_mat), group_var] == base_group)

  if (length(compare_idx) == 0 || length(base_idx) == 0) {
    message(sprintf("    경고: 그룹 없음 (%s 또는 %s), 건너뜀", compare_group, base_group))
    next
  }

  g1 <- z_mat[, compare_idx, drop = FALSE]
  g2 <- z_mat[, base_idx,    drop = FALSE]
  diff_df <- data.frame(
    motif        = rownames(z_mat),
    mean_compare = rowMeans(g1, na.rm = TRUE),
    mean_base    = rowMeans(g2, na.rm = TRUE),
    row.names    = NULL
  )
  diff_df$delta   <- diff_df$mean_compare - diff_df$mean_base
  diff_df$p_value <- test_tf_deviation(tf_fit, compare_group, base_group)
  diff_df$padj <- p.adjust(diff_df$p_value, method = "BH")
  diff_df      <- diff_df %>% arrange(padj, p_value)

  out_csv <- file.path(output_dir, "differential_tf", sprintf("%s_diff_tf.csv", pair_name))
  write.csv(diff_df, out_csv, row.names = FALSE)
  n_sig <- sum(!is.na(diff_df$padj) & diff_df$padj < padj_cutoff)
  message(sprintf("    저장: %s (significant: %d)", basename(out_csv), n_sig))

  diff_results[[pair_name]] <- diff_df   # Excel 요약용 수집

  # Top differential TF barplot
  top_diff <- diff_df %>%
    filter(!is.na(padj)) %>%
    slice_head(n = min(20, nrow(.)))
  if (nrow(top_diff) > 0) {
    top_diff$direction <- ifelse(top_diff$delta > 0, "Up", "Down")
    p_diff <- ggplot(top_diff,
                     aes(x = reorder(motif, delta), y = delta,
                         fill = direction)) +
      geom_col(alpha = 0.85) +
      scale_fill_manual(values = c("Up" = "#E57373", "Down" = "#64B5F6")) +
      coord_flip() +
      labs(title = sprintf("Differential TF Activity: %s", pair_name),
           x = NULL, y = "Delta Z-score (compare - base)", fill = NULL) +
      theme_bw(base_size = 11) +
      theme(plot.title = element_text(face = "bold"), legend.position = "bottom")
    out_png <- file.path(output_dir, "differential_tf",
                         sprintf("%s_diff_tf_plot.png", pair_name))
    ggsave(out_png, p_diff, width = 8, height = max(4, nrow(top_diff) * 0.35), dpi = 150)
  }

  # Volcano plot: delta z-score vs -log10(padj)
  plot_vol <- diff_df %>% filter(!is.na(padj))
  if (nrow(plot_vol) > 0) {
    sig_tfs <- plot_vol %>% filter(padj < padj_cutoff)
    p_vol <- ggplot(plot_vol,
                    aes(x = delta, y = -log10(pmax(padj, 1e-300)))) +
      geom_point(aes(color = padj < padj_cutoff), size = 1.5, alpha = 0.7) +
      geom_text_repel(data = sig_tfs,
                      aes(label = motif), size = 3, max.overlaps = 20,
                      show.legend = FALSE) +
      scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "#E57373"),
                         labels = c("ns", sprintf("padj < %.2f", padj_cutoff)),
                         name   = NULL) +
      geom_vline(xintercept = 0, linetype = "dashed", alpha = 0.4) +
      geom_hline(yintercept = -log10(padj_cutoff), linetype = "dashed",
                 color = "red", alpha = 0.4) +
      labs(title    = sprintf("chromVAR Differential TF: %s", pair_name),
           subtitle = sprintf("%d significant TFs (padj < %.2f)", n_sig, padj_cutoff),
           x        = "Delta Z-score (compare - base)",
           y        = bquote(-log[10](padj))) +
      theme_bw(base_size = 11) +
      theme(plot.title = element_text(face = "bold"), legend.position = "bottom")
    out_vol <- file.path(output_dir, "differential_tf",
                         sprintf("%s_diff_tf_volcano.png", pair_name))
    ggsave(out_vol, p_vol, width = 8, height = 7, dpi = 150)
    message(sprintf("    Volcano plot 저장: %s", basename(out_vol)))
  }
}

# ── Excel 요약 ─────────────────────────────────────────────────
message("\n=== chromVAR Excel 요약 생성 ===")

wb <- createWorkbook()

# TF_Variability 시트
addWorksheet(wb, "TF_Variability")
writeData(wb, "TF_Variability",
          var_df %>%
            mutate(rank = seq_len(nrow(.))) %>%
            select(rank, motif, variability))

# 비교군별 DiffTF 시트 (전체 TF, padj 오름차순 정렬 + significant 컬럼)
for (pn in names(diff_results)) {
  df    <- diff_results[[pn]]
  sheet_df <- df %>%
    mutate(
      direction   = ifelse(delta > 0, "UP", "DOWN"),
      significant = !is.na(padj) & padj < padj_cutoff
    ) %>%
    arrange(padj) %>%
    select(motif, direction, significant, delta, mean_compare, mean_base, p_value, padj)
  sheet <- substr(pn, 1, 31)   # Excel 시트명 31자 제한
  addWorksheet(wb, sheet)
  writeData(wb, sheet, sheet_df)
  n_sig <- sum(sheet_df$significant, na.rm = TRUE)
  message(sprintf("  [%s] %d TFs (significant: %d)", sheet, nrow(sheet_df), n_sig))
}

# DiffTF_Summary 시트: 비교군 간 delta score 비교표 (전체 TF)
if (length(diff_results) > 1) {
  all_tfs <- unique(unlist(lapply(diff_results, `[[`, "motif")))
  summary_df <- data.frame(motif = all_tfs, stringsAsFactors = FALSE)
  for (pn in names(diff_results)) {
    col_name <- substr(pn, 1, 31)
    tf_data  <- diff_results[[pn]] %>%
      mutate(direction = ifelse(delta > 0, "UP", "DOWN"),
             significant = !is.na(padj) & padj < padj_cutoff)
    summary_df[[paste0(col_name, "_dir")]] <-
      tf_data$direction[match(summary_df$motif, tf_data$motif)]
    summary_df[[paste0(col_name, "_delta")]] <-
      tf_data$delta[match(summary_df$motif, tf_data$motif)]
    summary_df[[paste0(col_name, "_padj")]] <-
      tf_data$padj[match(summary_df$motif, tf_data$motif)]
    summary_df[[paste0(col_name, "_sig")]] <-
      tf_data$significant[match(summary_df$motif, tf_data$motif)]
  }
  # 유의한 비교군 수 기준 정렬, 없으면 첫 번째 비교군 padj 기준
  sig_cols <- grep("_sig$", names(summary_df), value = TRUE)
  summary_df$n_significant <- rowSums(summary_df[, sig_cols, drop = FALSE], na.rm = TRUE)
  padj_col1 <- paste0(substr(names(diff_results)[1], 1, 31), "_padj")
  summary_df <- summary_df %>%
    arrange(desc(n_significant), !!sym(padj_col1))

  addWorksheet(wb, "DiffTF_Summary")
  writeData(wb, "DiffTF_Summary", summary_df)
}

excel_path <- file.path(output_dir, "chromvar_summary.xlsx")
saveWorkbook(wb, excel_path, overwrite = TRUE)
message(sprintf("chromVAR Excel 저장: %s", excel_path))

message(sprintf("\nchromVAR 분석 완료. 출력: %s", output_dir))
