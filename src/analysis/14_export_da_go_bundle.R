#!/usr/bin/env Rscript
# 14_export_da_go_bundle.R
# FigRism(fig-atlas) 그림 번들: pairwise DA/GO/KEGG/rrvgo 결과를 inputs/data.csv + metadata/metadata.yaml로 재포장한다.
# 번들 이름·열·metadata는 RNA-Seq_DE_GO_analysis/13_export_de_go_bundle.R과 같다. volcano의 행은 유전자가 아니라
# peak이고(peak_id 열 추가), symbol/gene_id는 가장 가까운 유전자다.
#
# 사용법: Rscript 14_export_da_go_bundle.R <config_path> <compare_group> <base_group> <pair_output_dir>

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
})
source("src/utils/gene_symbols.R")

`%||%` <- function(x, y) if (is.null(x)) y else x

# 결과가 없으면 03이 열 없는 빈 CSV를 쓴다 — 0행으로 취급한다
safe_read_csv <- function(path, ...) tryCatch(read.csv(path, ...), error = function(e) data.frame())

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
  stop("Usage: Rscript 14_export_da_go_bundle.R <config_path> <compare_group> <base_group> <pair_output_dir>")
}
config          <- yaml.load_file(args[1])
compare_group   <- args[2]
base_group      <- args[3]
pair_output_dir <- args[4]
organism_db     <- config$databases[[config$species]]$organism_db

bundle_root <- file.path(config$output_dir, "fig_bundles", paste0(compare_group, "_vs_", base_group))
dir.create(bundle_root, recursive = TRUE, showWarnings = FALSE)
cat(sprintf("[14_export_da_go_bundle] %s vs %s -> %s\n", compare_group, base_group, bundle_root))

parse_ratio <- function(x) {
  parts <- as.numeric(strsplit(x, "/")[[1]])
  parts[1] / parts[2]
}
compute_fold_enrichment <- function(df) {
  mapply(function(gr, br) parse_ratio(gr) / parse_ratio(br), df$GeneRatio, df$BgRatio)
}

write_bundle_csv <- function(df, bundle_name) {
  dir <- file.path(bundle_root, bundle_name, "inputs")
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(df, file.path(dir, "data.csv"), row.names = FALSE)
  cat(sprintf("  [%s] %d rows\n", bundle_name, nrow(df)))
}

write_bundle_yaml <- function(params_list, bundle_name) {
  dir <- file.path(bundle_root, bundle_name, "metadata")
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  write_yaml(params_list, file.path(dir, "metadata.yaml"))
}

# ─────────────────────────────────────────────────────────────
# 1) volcano_plot_bundle/
# ─────────────────────────────────────────────────────────────
peak_info <- read.csv(config$peak_info_path, stringsAsFactors = FALSE)
da <- read.csv(file.path(pair_output_dir, "final_da_results.csv"), stringsAsFactors = FALSE) %>%
  left_join(select(peak_info, peak_id, gene_id, symbol = gene_name, annotation, distance_to_tss), by = "peak_id") %>%
  select(any_of(c("peak_id", "gene_id", "symbol", "annotation", "distance_to_tss", base_mean = "baseMean",
                  log2FC = "log2FoldChange", lfcse = "lfcSE", "log2fc_mle", "lfcse_mle", "pvalue", "padj")))
write_bundle_csv(da, "volcano_plot_bundle")

volcano_cfg <- config$plot_aesthetics$volcano %||% list()
x_range <- range(da$log2FC, na.rm = TRUE)
y_vals  <- -log10(da$padj)
write_bundle_yaml(list(
  figure_id = "volcano_plot",
  plot_type = "volcano",
  plot_params = list(
    padj_threshold = config$da_analysis$padj_cutoff %||% 0.05,
    log2fc_threshold = config$da_analysis$log2fc_cutoff %||% 1.0,
    down_color = volcano_cfg$down_color %||% "#0000ff",
    up_color = volcano_cfg$up_color %||% "#ff0000",
    ns_color = "#808080",
    dot_size = 20,
    x_min = floor(x_range[1] * 10) / 10,
    x_max = ceiling(x_range[2] * 10) / 10,
    y_min = 0.0,
    y_max = round(max(y_vals[is.finite(y_vals)], 0) + 0.5, 1),
    annotation_mode = "top_n",
    annotation_top_n = 30,
    annotation_label_size = 8,
    labels_title = "Volcano Plot",
    labels_xlabel = "Log2 Fold Change",
    labels_ylabel = "-Log10(Padj)"
  )
), "volcano_plot_bundle")

# ─────────────────────────────────────────────────────────────
# 2) go_bp_{up,down}_cluster_dot_bundle/ — go_termcluster_{gs}_BP.csv
#    (03b_generate_clustered_go_table.R이 유의 term>=3일 때만 생성 -> 파일 존재 여부가 곧
#    "해당 방향에 유의 BP term이 있을 때만"이라는 계약서 규칙과 일치)
# ─────────────────────────────────────────────────────────────
for (gs in c("up", "down")) {
  tc_path <- file.path(pair_output_dir, sprintf("go_termcluster_%s_BP.csv", gs))
  if (!file.exists(tc_path)) next
  d <- safe_read_csv(tc_path, stringsAsFactors = FALSE)
  if (nrow(d) == 0) next

  cluster_size <- table(d$cluster)
  fe_median    <- tapply(d$FoldEnrichment, d$cluster, median, na.rm = TRUE)

  out <- data.frame(
    cluster_id      = sprintf("%03d", d$cluster),
    gene_set        = toupper(gs),
    ontology        = "BP",
    term_id         = d$ID,
    description     = d$Description,
    gene_ratio      = d$GeneRatio,
    bg_ratio        = d$BgRatio,
    pvalue          = d$pvalue,
    fdr             = d$p.adjust,
    qvalue          = d$qvalue,
    gene_count      = d$Count,
    gene_symbols    = d$geneID,
    fold_enrichment = d$FoldEnrichment,
    direction       = toupper(gs),
    check.names = FALSE, stringsAsFactors = FALSE
  )
  out[["_cluster_size"]] <- as.integer(cluster_size[as.character(d$cluster)])
  out[["_fe_median"]]    <- as.numeric(fe_median[as.character(d$cluster)])

  bundle_name <- sprintf("go_bp_%s_cluster_dot_bundle", gs)
  write_bundle_csv(out, bundle_name)
  write_bundle_yaml(list(
    plot_type = "go_cluster_dot",
    plot_params = list(
      x_axis = "-log10(FDR)", color_by = "Fold Enrichment", size_by = "Cluster size",
      sort_by = "FDR", top_n = 30, top_n_by = "FDR",
      dot_size_min = 40.0, dot_size_scale = 20.0, cmap = "YlOrRd_r",
      colorbar_loc = "right", colorbar_shrink = 0.6, show_size_legend = TRUE
    )
  ), bundle_name)
}

# ─────────────────────────────────────────────────────────────
# 3) go_kegg_{up,down}_bar_chart_bundle/ — kegg_enrichment_{gs}.csv (raw enrichResult,
#    FoldEnrichment 없음 -> compute_fold_enrichment()로 새로 계산)
# ─────────────────────────────────────────────────────────────
for (gs in c("up", "down")) {
  kegg_path <- file.path(pair_output_dir, sprintf("kegg_enrichment_%s.csv", gs))
  if (!file.exists(kegg_path)) next
  d <- safe_read_csv(kegg_path, stringsAsFactors = FALSE)
  if (nrow(d) == 0) next

  out <- data.frame(
    gene_set        = toupper(gs),
    ontology        = "KEGG",
    term_id         = d$ID,
    description     = d$Description,
    gene_ratio      = d$GeneRatio,
    bg_ratio        = d$BgRatio,
    pvalue          = d$pvalue,
    fdr             = d$p.adjust,
    qvalue          = d$qvalue,
    gene_count      = d$Count,
    gene_symbols    = entrez_to_symbols(d$geneID, organism_db),
    fold_enrichment = compute_fold_enrichment(d),
    direction       = toupper(gs),
    stringsAsFactors = FALSE
  )

  bundle_name <- sprintf("go_kegg_%s_bar_chart_bundle", gs)
  write_bundle_csv(out, bundle_name)
  write_bundle_yaml(list(
    plot_type = "go_bar",
    plot_params = list(
      top_n = 30, x_axis = "-log10(FDR)", sort_by = "FDR (ascending)",
      bar_color = "#4682b4", horizontal = TRUE, xlabel_text = "-log10(FDR)"
    )
  ), bundle_name)
}

# ─────────────────────────────────────────────────────────────
# 4) go_{bp,cc,mf}_{up,down}_rrvgo_treemap/ — go_rrvgo_{gs}_{ont}.csv
#    (rrvgo::reduceSimMatrix() 원본 컬럼이 계약서 스펙과 이미 정확히 일치 -> 변환 없음)
# ─────────────────────────────────────────────────────────────
for (ont in c("BP", "CC", "MF")) {
  for (gs in c("up", "down")) {
    rr_path <- file.path(pair_output_dir, sprintf("go_rrvgo_%s_%s.csv", gs, ont))
    if (!file.exists(rr_path)) next
    d <- safe_read_csv(rr_path, stringsAsFactors = FALSE)
    if (nrow(d) == 0) next
    write_bundle_csv(d, sprintf("go_%s_%s_rrvgo_treemap", tolower(ont), gs))
  }
}

cat("[14_export_da_go_bundle] Done.\n")
