#!/usr/bin/env Rscript
# 29_run_target_discovery_matrix.R
#
# 27_run_ortholog_comparison.R이 pair 단위로 mouse-human ortholog 유전자 concordance를
# 계산한 것을, 하나의 "anchor" 조건(기본: human Acute_1D_vs_Control)의 유의 유전자
# 집합을 기준으로 mouse 4개 pair + human 4개 pair 전부에 대해 signed -log10(padj)를
# 한 줄에 늘어놓는 "유전자 x (종x조건) 8칸 매트릭스"로 확장한다.
#
# 목적: "종간에 교차되는(mouse-human 반대 방향) 패턴이 어느 조건에서도 반복되는
# 유전자"를 좁혀서 최종 타겟 후보를 뽑는다 — 27이 pair 하나씩 따로 보여주던 것을
# anchor 유전자 집합 기준으로 종단(temporal) + 횡단(cross-species) 두 축을 한 표에서
# 같이 본다.
#
# 방법(사용자 확인, 2026-08-31):
#   - peak_id/interval_id는 mouse-human 간 좌표계가 달라 비교 불가 -> ortholog 유전자
#     심볼(babelgene)을 공통 키로 사용(27과 동일 로직 재사용).
#   - 유전자당 대표 peak은 해당 (dataset,pair)에서 padj가 가장 작은 peak(27과 동일).
#   - 주의(caveat): nearest-gene 근사는 promoter-proximal peak(human)에서 더 신뢰할
#     수 있고, distal/intron 위주인 mouse에서는 상대적으로 약하다(peak_annotation
#     _enrichment.csv에서 이미 확인된 mouse의 promoter 결핍 패턴 참고) — 결과 해석 시
#     명시할 것.
#
# 사용법: Rscript 29_run_target_discovery_matrix.R <cross_dataset_config.yaml>
#           <anchor_dataset_label> <anchor_pair>
#   예) Rscript 29_run_target_discovery_matrix.R \
#         configs/cross_dataset_hiy-mouse-vs-human.yaml human Acute_1D_vs_Control

suppressPackageStartupMessages({
  library(yaml)
  library(ggplot2)
  library(dplyr)
  library(babelgene)
})

`%||%` <- function(x, y) if (is.null(x)) y else x

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) {
  stop("Usage: Rscript 29_run_target_discovery_matrix.R <cross_dataset_config.yaml> <anchor_dataset_label> <anchor_pair>")
}
cross_cfg      <- yaml::read_yaml(args[1])
anchor_label   <- args[2]
anchor_pair    <- args[3]

output_dir <- cross_cfg$output_dir %||% stop("[FATAL] output_dir not set in config.")
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

datasets_cfg <- cross_cfg$datasets
pairs <- cross_cfg$pairs
fdr_cutoff <- cross_cfg$fdr_cutoff %||% 0.05
thr <- -log10(fdr_cutoff)

dataset_labels <- vapply(datasets_cfg, function(d) d$label, character(1))
project_cfgs <- lapply(datasets_cfg, function(d) yaml::read_yaml(d$config))
names(project_cfgs) <- dataset_labels
species_of <- setNames(vapply(dataset_labels, function(lbl) project_cfgs[[lbl]]$species, character(1)), dataset_labels)
mouse_label <- names(species_of)[species_of == "mouse"]
human_label <- names(species_of)[species_of == "human"]
if (length(mouse_label) != 1 || length(human_label) != 1) {
  stop("[FATAL] 이 스크립트는 정확히 mouse 1개 + human 1개 데이터셋 조합만 지원합니다.")
}
if (!(anchor_label %in% dataset_labels) || !(anchor_pair %in% pairs)) {
  stop(sprintf("[FATAL] anchor_dataset_label('%s')/anchor_pair('%s')가 config와 안 맞습니다.", anchor_label, anchor_pair))
}

message(sprintf("[29_run_target_discovery_matrix] anchor=%s::%s, mouse=%s, human=%s",
                 anchor_label, anchor_pair, mouse_label, human_label))

read_csv_safe <- function(path) {
  if (!file.exists(path)) return(NULL)
  d <- tryCatch(read.csv(path, check.names = FALSE, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(d) || nrow(d) == 0) return(NULL)
  d
}

# --- 유전자별 대표 peak(padj 최소)으로 축약한 signed -log10(padj) 테이블 ---
# (27_run_ortholog_comparison.R의 gene_level_table()과 동일 로직 — peak_id도 같이 반환)
gene_level_table <- function(project_dir, pair, peak_info_path) {
  da_path <- file.path(project_dir, "pairwise", pair, "final_da_results.csv")
  da_df <- read_csv_safe(da_path)
  if (is.null(da_df)) return(NULL)
  da_df <- da_df[!is.na(da_df$padj), ]

  pinfo <- read_csv_safe(peak_info_path)
  if (is.null(pinfo) || !all(c("peak_id", "gene_name") %in% colnames(pinfo))) return(NULL)
  pinfo <- pinfo[!is.na(pinfo$gene_name) & pinfo$gene_name != "", c("peak_id", "gene_name")]

  merged <- dplyr::inner_join(da_df, pinfo, by = "peak_id")
  if (nrow(merged) == 0) return(NULL)

  merged %>%
    dplyr::group_by(gene_name) %>%
    dplyr::slice_min(padj, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    dplyr::transmute(
      gene_name, peak_id, padj, log2FoldChange,
      signed_log10 = ifelse(log2FoldChange > 0, 1, -1) * -log10(pmax(padj, 1e-300))
    )
}

# --- 8개(dataset x pair) 조합 모두 gene-level 테이블 계산 + human_symbol로 통일 ---
combo_tables <- list()
for (lbl in dataset_labels) {
  proj_dir  <- project_cfgs[[lbl]]$output_dir
  peak_info <- project_cfgs[[lbl]]$peak_info_path
  for (pr in pairs) {
    key <- paste(lbl, pr, sep = "::")
    message(sprintf("  로딩: %s", key))
    tbl <- gene_level_table(proj_dir, pr, peak_info)
    if (is.null(tbl)) { combo_tables[[key]] <- NULL; next }
    if (lbl == mouse_label) {
      orth <- tryCatch(babelgene::orthologs(genes = tbl$gene_name, species = "Mus musculus", human = FALSE),
                        error = function(e) NULL)
      if (is.null(orth) || nrow(orth) == 0) { combo_tables[[key]] <- NULL; next }
      orth <- orth[!duplicated(orth$symbol), c("symbol", "human_symbol")]
      tbl <- dplyr::inner_join(tbl, orth, by = c("gene_name" = "symbol"))
    } else {
      tbl$human_symbol <- toupper(tbl$gene_name)
    }
    combo_tables[[key]] <- tbl
  }
}

anchor_key <- paste(anchor_label, anchor_pair, sep = "::")
anchor_tbl <- combo_tables[[anchor_key]]
if (is.null(anchor_tbl)) stop("[FATAL] anchor 조합에 데이터가 없습니다.")
anchor_sig <- anchor_tbl[abs(anchor_tbl$signed_log10) >= thr, ]
message(sprintf("[29_run_target_discovery_matrix] anchor 유의 유전자: %d개 (UP %d / DOWN %d)",
                 nrow(anchor_sig), sum(anchor_sig$signed_log10 > 0), sum(anchor_sig$signed_log10 < 0)))
if (nrow(anchor_sig) == 0) stop("[FATAL] anchor 조합에 유의 유전자가 없습니다.")

# --- anchor 대표 peak의 genomic feature(ChIPseeker, peak_annotation_background.csv 기준) ---
anchor_bg_path <- file.path(project_cfgs[[anchor_label]]$output_dir, "pairwise", anchor_pair, "peak_annotation_background.csv")
anchor_bg <- read_csv_safe(anchor_bg_path)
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
if (!is.null(anchor_bg)) {
  anchor_bg$Feature <- categorize_annotation(anchor_bg$annotation)
  anchor_sig <- dplyr::left_join(anchor_sig, anchor_bg[, c("peak_id", "Feature")], by = "peak_id")
} else {
  anchor_sig$Feature <- NA_character_
}

# --- 매트릭스 조립: row=human_symbol(anchor 유의 유전자), col=8개 (dataset::pair) signed 값 ---
combo_keys <- unlist(lapply(dataset_labels, function(lbl) paste(lbl, pairs, sep = "::")))
mat <- data.frame(human_symbol = anchor_sig$human_symbol,
                   anchor_gene_name = anchor_sig$gene_name,
                   anchor_peak_id = anchor_sig$peak_id,
                   anchor_feature = anchor_sig$Feature,
                   anchor_signed = anchor_sig$signed_log10,
                   stringsAsFactors = FALSE)
for (key in combo_keys) {
  tbl <- combo_tables[[key]]
  col_signed <- rep(0, nrow(mat))
  col_tested <- rep(FALSE, nrow(mat))
  if (!is.null(tbl)) {
    idx <- match(mat$human_symbol, tbl$human_symbol)
    found <- !is.na(idx)
    col_signed[found] <- tbl$signed_log10[idx[found]]
    col_tested[found] <- TRUE
  }
  mat[[paste0(key, "__signed")]] <- col_signed
  mat[[paste0(key, "__tested")]] <- col_tested
}

# --- persistence 점수 ---
anchor_sign <- sign(mat$anchor_signed)
human_pairs_other <- setdiff(paste(human_label, pairs, sep = "::"), anchor_key)
mouse_pairs_all <- paste(mouse_label, pairs, sep = "::")

mat$human_persistence <- rowSums(sapply(human_pairs_other, function(key) {
  v <- mat[[paste0(key, "__signed")]]
  as.integer(abs(v) >= thr & sign(v) == anchor_sign)
}))
mat$mouse_reversal_persistence <- rowSums(sapply(mouse_pairs_all, function(key) {
  v <- mat[[paste0(key, "__signed")]]
  as.integer(abs(v) >= thr & sign(v) == -anchor_sign)
}))
mat$mouse_concordant_persistence <- rowSums(sapply(mouse_pairs_all, function(key) {
  v <- mat[[paste0(key, "__signed")]]
  as.integer(abs(v) >= thr & sign(v) == anchor_sign)
}))

mat <- mat[order(-mat$mouse_reversal_persistence, -abs(mat$anchor_signed)), ]

full_csv <- file.path(output_dir, sprintf("target_matrix_full_%s.csv", anchor_key |> gsub("::", "_", x = _)))
write.csv(mat, full_csv, row.names = FALSE)
message(sprintf("[29_run_target_discovery_matrix] 전체 매트릭스 저장: %s (%d genes)", full_csv, nrow(mat)))

candidates <- mat[mat$mouse_reversal_persistence >= 1, ]
cand_csv <- file.path(output_dir, sprintf("target_candidates_reversal_%s.csv", anchor_key |> gsub("::", "_", x = _)))
write.csv(candidates, cand_csv, row.names = FALSE)
message(sprintf("[29_run_target_discovery_matrix] 종간 반전 후보(mouse_reversal_persistence>=1): %d개 -> %s",
                 nrow(candidates), cand_csv))

# --- anchor set genomic feature 요약(human vs mouse 대표 peak 기준, 참고용) ---
feat_summary <- as.data.frame(table(Feature = factor(mat$anchor_feature, levels = FEATURE_ORDER)))
feat_csv <- file.path(output_dir, sprintf("target_matrix_anchor_feature_summary_%s.csv", anchor_key |> gsub("::", "_", x = _)))
write.csv(feat_summary, feat_csv, row.names = FALSE)

# --- heatmap: 상위 후보(최대 40개) x 8조건 signed 값 ---
top_n <- min(40, nrow(candidates))
if (top_n > 0) {
  top_genes <- candidates$human_symbol[seq_len(top_n)]
  long_rows <- list()
  for (g in top_genes) {
    row <- mat[mat$human_symbol == g, ]
    for (key in combo_keys) {
      long_rows[[length(long_rows) + 1]] <- data.frame(
        Gene = g, Combo = key, Signed = row[[paste0(key, "__signed")]],
        Tested = row[[paste0(key, "__tested")]], stringsAsFactors = FALSE
      )
    }
  }
  long_df <- do.call(rbind, long_rows)
  long_df$Gene <- factor(long_df$Gene, levels = rev(top_genes))
  long_df$Combo <- factor(long_df$Combo, levels = combo_keys)
  up_color   <- project_cfgs[[human_label]]$plot_aesthetics$volcano$up_color   %||% "#FF5733"
  down_color <- project_cfgs[[human_label]]$plot_aesthetics$volcano$down_color %||% "#3375FF"

  p <- ggplot(long_df, aes(x = Combo, y = Gene, fill = Signed)) +
    geom_tile(color = "white") +
    geom_point(data = long_df[!long_df$Tested, ], shape = 4, size = 1.2, color = "grey50") +
    scale_fill_gradient2(low = down_color, mid = "white", high = up_color, midpoint = 0,
                          name = "signed\n-log10(FDR)") +
    labs(x = NULL, y = NULL,
         title = sprintf("Target Discovery Matrix: anchor=%s (top %d by mouse reversal persistence)", anchor_key, top_n),
         subtitle = "x = × 표시는 해당 조건에서 이 유전자가 아예 테스트/매핑 안 됨(ortholog 없음 등)") +
    theme_minimal(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8), axis.text.y = element_text(size = 7))
  out_png <- file.path(output_dir, sprintf("target_matrix_heatmap_%s.png", anchor_key |> gsub("::", "_", x = _)))
  ggsave(out_png, plot = p, width = 10, height = max(6, 0.22 * top_n + 3), bg = "white")
  message(sprintf("[29_run_target_discovery_matrix] heatmap 저장: %s", out_png))
}

# --- provenance ---
prov_df <- data.frame(
  Item = c("anchor gene-level table", "8-combo gene-level tables", "ortholog mapping", "anchor feature annotation"),
  `Source File` = c(
    file.path(project_cfgs[[anchor_label]]$output_dir, "pairwise", anchor_pair, "final_da_results.csv"),
    paste(unlist(lapply(dataset_labels, function(lbl) file.path(project_cfgs[[lbl]]$output_dir, "pairwise", pairs, "final_da_results.csv"))), collapse = " | "),
    "babelgene::orthologs(species='Mus musculus', human=FALSE)",
    anchor_bg_path
  ),
  Processing = c(
    "peak_id -> gene_name(peak_info_path) join, 유전자별 최소 padj peak 대표값 -> signed -log10(padj)",
    "위와 동일 로직을 8개 (dataset,pair) 조합 전부에 반복, human_symbol로 통일해 매트릭스 병합",
    "mouse 유전자 심볼 -> human ortholog 심볼(min_support>=3, top=TRUE 최적 매핑)",
    "peak_annotation_background.csv(ChIPseeker)를 peak_id로 join해 FEATURE_ORDER 카테고리 부여"
  ),
  check.names = FALSE, stringsAsFactors = FALSE
)
write.csv(prov_df, file.path(output_dir, sprintf("target_matrix_provenance_%s.csv", anchor_key |> gsub("::", "_", x = _))), row.names = FALSE)

message("\n[29_run_target_discovery_matrix] Done.")
