#!/usr/bin/env Rscript
# 03b_generate_clustered_go_table.R
#
# Purpose: Aggregate the per-(geneset, ontology) go_termcluster_*.csv files
# (produced by 03_peak_annotation_go.R's term-clustering step) into a single
# CMG-SeqViewer "clustered GO" Excel file, following the column/format
# contract used by RNA-Seq_DE_GO_analysis's 05b_generate_clustered_go_table.R
# (docs/UPSTREAM_CLUSTERED_GO_FORMAT.md, cmg-seqviewer repo):
#   - one sheet per Gene Set x Ontology group
#   - cluster_id as a zero-padded digit string, globally unique across the
#     whole file (not just within one group)
#   - singleton terms (final cluster size 1) get cluster_id = "Singleton"
#   - adjusted-p column must be named "Adjusted P-value" (never "padj")
#
# ATAC-DA는 enrichGO(..., readable=TRUE)로 이미 geneID가 gene symbol이라
# (RNA-Seq 버전에 있던 Entrez -> Symbol 변환 단계는 여기서 생략됨).
#
# Usage: Rscript 03b_generate_clustered_go_table.R <config> <compare> <base> <output_dir>

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
  library(openxlsx)
})

`%||%` <- function(x, y) if (is.null(x)) y else x

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
  stop("Usage: Rscript 03b_generate_clustered_go_table.R <config> <compare> <base> <output_dir>")
}
config_path   <- args[1]
compare_group <- args[2]
base_group    <- args[3]
output_dir    <- args[4]

config <- yaml::read_yaml(config_path)

tc_cfg     <- config$enrichment$term_cluster
tc_enabled <- if (is.null(tc_cfg) || is.null(tc_cfg$enabled)) TRUE else isTRUE(tc_cfg$enabled)

if (!tc_enabled) {
  message("[03b_generate_clustered_go_table] term_cluster.enabled is not true — skipping.")
  quit(save = "no", status = 0)
}

message(sprintf("[03b_generate_clustered_go_table] %s vs %s", compare_group, base_group))

# --- 그룹별 go_termcluster_*.csv 수집 + cluster_id 전역 유일화 ---
gene_sets  <- c("up", "down")
ontologies <- config$enrichment$go_ontologies %||% c("BP", "CC", "MF")

# 그룹(Gene Set x Ontology) 내부의 로컬 cluster 번호를 전역 zero-padded 문자열로 재부여.
# 최종 클러스터 크기가 1인 term은 "Singleton"으로 표시.
relabel_clusters <- function(cluster_vec, start_counter) {
  sizes <- table(cluster_vec)
  multi_ids <- names(sizes)[sizes > 1]
  multi_ids <- multi_ids[order(suppressWarnings(as.numeric(multi_ids)))]
  mapping <- setNames(sprintf("%03d", start_counter + seq_along(multi_ids) - 1L), multi_ids)
  new_id <- ifelse(as.character(cluster_vec) %in% multi_ids,
                    mapping[as.character(cluster_vec)],
                    "Singleton")
  list(ids = unname(new_id), next_counter = start_counter + length(multi_ids))
}

wb <- createWorkbook()
header_style <- createStyle(fontSize = 11, fontName = "Arial", textDecoration = "bold",
                             halign = "center", valign = "center", fgFill = "#4472C4",
                             fontColour = "#FFFFFF", border = "TopBottomLeftRight", borderColour = "#000000")

global_counter <- 1L
sheet_summary <- list()

for (gs in gene_sets) {
  for (ont in ontologies) {
    in_csv <- file.path(output_dir, sprintf("go_termcluster_%s_%s.csv", gs, ont))
    if (!file.exists(in_csv)) next
    d <- read.csv(in_csv, stringsAsFactors = FALSE)
    if (nrow(d) == 0) next

    relabeled <- relabel_clusters(d$cluster, global_counter)
    global_counter <- relabeled$next_counter

    d_out <- data.frame(
      `Gene Set`          = toupper(gs),
      `Ontology`          = ont,
      `GO ID`             = d$ID,
      `GO Term`           = d$Description,
      `Gene Ratio`        = d$GeneRatio,
      `Background Ratio`  = d$BgRatio,
      `P-value`           = d$pvalue,
      `Adjusted P-value`  = d$p.adjust,
      `Gene Count`        = d$Count,
      `Gene Symbols`      = d$geneID,
      `cluster_id`        = relabeled$ids,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
    d_out <- d_out[order(d_out$cluster_id == "Singleton", d_out$cluster_id, d_out$`Adjusted P-value`), ]

    sheet_name <- substr(sprintf("%s_%s", toupper(gs), ont), 1, 31)
    addWorksheet(wb, sheet_name)
    writeData(wb, sheet_name, d_out, headerStyle = header_style)
    addStyle(wb, sheet_name, header_style, rows = 1, cols = 1:ncol(d_out), gridExpand = TRUE)
    setColWidths(wb, sheet_name, cols = 1:ncol(d_out), widths = "auto")
    sheet_summary[[sheet_name]] <- nrow(d_out)

    n_clusters_final <- length(unique(d_out$cluster_id[d_out$cluster_id != "Singleton"]))
    n_singletons <- sum(d_out$cluster_id == "Singleton")
    message(sprintf("  %s: %d terms, %d clusters, %d singletons", sheet_name, nrow(d_out), n_clusters_final, n_singletons))
  }
}

output_file <- file.path(output_dir, "final_go_clustered_results.xlsx")

if (length(sheet_summary) == 0) {
  # Snakemake는 이 rule이 output_file을 반드시 만들 것으로 기대하므로(선언된 output),
  # 유의 term이 하나도 없어 클러스터링할 게 없는 경우에도 빈 placeholder를 써야 한다.
  message("[03b_generate_clustered_go_table] No go_termcluster_*.csv files found — writing empty placeholder.")
  addWorksheet(wb, "No Results")
  writeData(wb, "No Results",
            data.frame(Message = "No significant GO terms available to cluster for this comparison."))
  saveWorkbook(wb, output_file, overwrite = TRUE)
  message(sprintf("[03b_generate_clustered_go_table] Saved empty placeholder: %s", output_file))
  quit(save = "no", status = 0)
}

saveWorkbook(wb, output_file, overwrite = TRUE)
message(sprintf("[03b_generate_clustered_go_table] Saved: %s (%d sheets, %d clusters total)",
                 output_file, length(sheet_summary), global_counter - 1L))
