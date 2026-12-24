#!/usr/bin/env Rscript
# 09b_generate_clustered_go_table.R
#
# Aggregate the per-overlap-group go_termcluster_group_{pattern}_{ont}.csv
# files (produced by 09_peak_overlap.R's term-clustering step, single
# ontology = config$peak_overlap$go_ontology) into a single CMG-SeqViewer
# "clustered GO" Excel file, following the same column contract as
# 03b_generate_clustered_go_table.R:
#   - one sheet per overlap group
#   - cluster_id as a zero-padded digit string, globally unique across the
#     whole file (not just within one sheet)
#   - singleton terms (final cluster size 1) get cluster_id = "Singleton"
#   - adjusted-p column must be named "Adjusted P-value" (never "padj")
#
# 09_peak_overlap.R의 overlap 패턴 개수/이름은 config에 미리 고정돼 있지 않으므로
# (membership matrix에서 동적으로 도출됨) config 대신 실제 생성된
# go_termcluster_group_*_{ont}.csv 파일을 glob으로 찾아 순회한다.
#
# Usage: Rscript 09b_generate_clustered_go_table.R <config> <output_dir>
#   output_dir는 multi_comparison/ 디렉토리(예: {out}/multi_comparison)

suppressPackageStartupMessages({
  library(yaml)
  library(openxlsx)
})

`%||%` <- function(x, y) if (is.null(x)) y else x

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript 09b_generate_clustered_go_table.R <config> <output_dir>")
}
config_path <- args[1]
output_dir  <- args[2]

config <- yaml::read_yaml(config_path)

tc_cfg     <- config$enrichment$term_cluster
tc_enabled <- if (is.null(tc_cfg) || is.null(tc_cfg$enabled)) TRUE else isTRUE(tc_cfg$enabled)

if (!tc_enabled) {
  message("[09b_generate_clustered_go_table] term_cluster.enabled is not true — skipping.")
  quit(save = "no", status = 0)
}

go_ontology <- config$peak_overlap$go_ontology %||% "BP"
go_dir <- file.path(output_dir, "go_enrichment")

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

source("src/utils/excel.R")   # group_sheet_name()
wb <- createWorkbook()
header_style <- createStyle(fontSize = 11, fontName = "Arial", textDecoration = "bold",
                             halign = "center", valign = "center", fgFill = "#4472C4",
                             fontColour = "#FFFFFF", border = "TopBottomLeftRight", borderColour = "#000000")

global_counter <- 1L
sheet_summary <- list()

prefix <- "go_termcluster_group_"
suffix <- sprintf("_%s.csv", go_ontology)
files <- Sys.glob(file.path(go_dir, sprintf("%s*%s", prefix, suffix)))
label_of <- function(f) {
  b <- basename(f)
  b <- sub(paste0("^", prefix), "", b)
  sub(paste0(suffix, "$"), "", b)
}

for (f in files) {
  label <- label_of(f)
  d <- read.csv(f, stringsAsFactors = FALSE)
  if (nrow(d) == 0) next

  relabeled <- relabel_clusters(d$cluster, global_counter)
  global_counter <- relabeled$next_counter

  d_out <- data.frame(
    `Gene Set`          = label,
    `Ontology`          = go_ontology,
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

  sheet_name <- group_sheet_name(label, go_ontology, config$da_analysis$pairwise_comparisons, names(sheet_summary))
  addWorksheet(wb, sheet_name)
  writeData(wb, sheet_name, d_out, headerStyle = header_style)
  addStyle(wb, sheet_name, header_style, rows = 1, cols = 1:ncol(d_out), gridExpand = TRUE)
  setColWidths(wb, sheet_name, cols = 1:ncol(d_out), widths = "auto")
  sheet_summary[[sheet_name]] <- nrow(d_out)

  n_clusters_final <- length(unique(d_out$cluster_id[d_out$cluster_id != "Singleton"]))
  n_singletons <- sum(d_out$cluster_id == "Singleton")
  message(sprintf("  %s: %d terms, %d clusters, %d singletons", sheet_name, nrow(d_out), n_clusters_final, n_singletons))
}

output_file <- file.path(output_dir, "final_go_clustered_results.xlsx")

if (length(sheet_summary) == 0) {
  message("[09b_generate_clustered_go_table] No go_termcluster_group_*.csv files found — writing empty placeholder.")
  addWorksheet(wb, "No Results")
  writeData(wb, "No Results",
            data.frame(Message = "No significant GO terms available to cluster for this project's overlap groups."))
  saveWorkbook(wb, output_file, overwrite = TRUE)
  message(sprintf("[09b_generate_clustered_go_table] Saved empty placeholder: %s", output_file))
  quit(save = "no", status = 0)
}

saveWorkbook(wb, output_file, overwrite = TRUE)
message(sprintf("[09b_generate_clustered_go_table] Saved: %s (%d sheets, %d clusters total)",
                 output_file, length(sheet_summary), global_counter - 1L))
