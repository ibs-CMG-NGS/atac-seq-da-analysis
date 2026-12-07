#!/usr/bin/env Rscript
# 10d_generate_rrvgo_clustered_go_table.R
#
# Aggregate the per-cluster go_rrvgo_cluster_{k}_{ont}.csv files (produced by
# 10_timecourse_analysis.R's rrvgo semantic-reduction step) into a single
# CMG-SeqViewer "clustered GO" Excel file, following the same column contract
# as 10b_generate_clustered_go_table.R plus two rrvgo-specific columns
# ("Representative Term", "Algorithm") — see 03d_generate_rrvgo_clustered_go_table.R.
#
# go_rrvgo_*.csv (rrvgo::reduceSimMatrix() output) does not carry
# GeneRatio/BgRatio/pvalue/Count/geneID, so this script joins it back to
# go_enrichment/cluster_{k}_{ont}.csv (the full enrichResult dump written for
# every cluster by 10_timecourse_analysis.R) on GO ID.
#
# Usage: Rscript 10d_generate_rrvgo_clustered_go_table.R <config> <output_dir>
#   output_dir는 timecourse/ 디렉토리(예: {out}/timecourse)

suppressPackageStartupMessages({
  library(yaml)
  library(openxlsx)
})

`%||%` <- function(x, y) if (is.null(x)) y else x

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript 10d_generate_rrvgo_clustered_go_table.R <config> <output_dir>")
}
config_path <- args[1]
output_dir  <- args[2]

config <- yaml::read_yaml(config_path)

rr_cfg     <- config$enrichment$rrvgo
rr_enabled <- if (is.null(rr_cfg) || is.null(rr_cfg$enabled)) TRUE else isTRUE(rr_cfg$enabled)

if (!rr_enabled) {
  message("[10d_generate_rrvgo_clustered_go_table] rrvgo.enabled is not true — skipping.")
  quit(save = "no", status = 0)
}

go_ontology <- config$timecourse$go_ontology %||% "BP"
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

wb <- createWorkbook()
header_style <- createStyle(fontSize = 11, fontName = "Arial", textDecoration = "bold",
                             halign = "center", valign = "center", fgFill = "#4472C4",
                             fontColour = "#FFFFFF", border = "TopBottomLeftRight", borderColour = "#000000")

global_counter <- 1L
sheet_summary <- list()

files <- Sys.glob(file.path(go_dir, sprintf("go_rrvgo_cluster_*_%s.csv", go_ontology)))
k_of <- function(f) as.integer(sub(sprintf("^go_rrvgo_cluster_(\\d+)_%s\\.csv$", go_ontology), "\\1", basename(f)))
files <- files[order(vapply(files, k_of, integer(1)))]

for (f in files) {
  k <- k_of(f)
  d <- read.csv(f, stringsAsFactors = FALSE)
  if (nrow(d) == 0) next

  enrich_csv <- file.path(go_dir, sprintf("cluster_%d_%s.csv", k, go_ontology))
  if (!file.exists(enrich_csv)) {
    message(sprintf("[10d_generate_rrvgo_clustered_go_table] %s missing — skipping cluster %d.",
                     basename(enrich_csv), k))
    next
  }
  e <- read.csv(enrich_csv, stringsAsFactors = FALSE)
  d <- merge(d, e[, c("ID", "GeneRatio", "BgRatio", "pvalue", "p.adjust", "Count", "geneID")],
             by.x = "go", by.y = "ID", all.x = TRUE)
  if (any(is.na(d$Count))) {
    d <- d[!is.na(d$Count), ]
  }
  if (nrow(d) == 0) next

  relabeled <- relabel_clusters(d$cluster, global_counter)
  global_counter <- relabeled$next_counter

  d_out <- data.frame(
    `Gene Set`            = sprintf("CLUSTER%d", k),
    `Ontology`            = go_ontology,
    `GO ID`               = d$go,
    `GO Term`             = d$term,
    `Gene Ratio`          = d$GeneRatio,
    `Background Ratio`    = d$BgRatio,
    `P-value`             = d$pvalue,
    `Adjusted P-value`    = d$p.adjust,
    `Gene Count`          = d$Count,
    `Gene Symbols`        = d$geneID,
    `cluster_id`          = relabeled$ids,
    `Representative Term` = d$parentTerm,
    `Algorithm`           = "Semantic (rrvgo)",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  d_out <- d_out[order(d_out$cluster_id == "Singleton", d_out$cluster_id, d_out$`Adjusted P-value`), ]

  sheet_name <- substr(sprintf("Cluster%d_%s", k, go_ontology), 1, 31)
  addWorksheet(wb, sheet_name)
  writeData(wb, sheet_name, d_out, headerStyle = header_style)
  addStyle(wb, sheet_name, header_style, rows = 1, cols = 1:ncol(d_out), gridExpand = TRUE)
  setColWidths(wb, sheet_name, cols = 1:ncol(d_out), widths = "auto")
  sheet_summary[[sheet_name]] <- nrow(d_out)

  n_clusters_final <- length(unique(d_out$cluster_id[d_out$cluster_id != "Singleton"]))
  n_singletons <- sum(d_out$cluster_id == "Singleton")
  message(sprintf("  %s: %d terms, %d clusters, %d singletons", sheet_name, nrow(d_out), n_clusters_final, n_singletons))
}

output_file <- file.path(output_dir, "final_go_rrvgo_clustered_results.xlsx")

if (length(sheet_summary) == 0) {
  message("[10d_generate_rrvgo_clustered_go_table] No go_rrvgo_cluster_*.csv files found — writing empty placeholder.")
  addWorksheet(wb, "No Results")
  writeData(wb, "No Results",
            data.frame(Message = "No significant GO terms available to cluster for this project's time-course clusters."))
  saveWorkbook(wb, output_file, overwrite = TRUE)
  message(sprintf("[10d_generate_rrvgo_clustered_go_table] Saved empty placeholder: %s", output_file))
  quit(save = "no", status = 0)
}

saveWorkbook(wb, output_file, overwrite = TRUE)
message(sprintf("[10d_generate_rrvgo_clustered_go_table] Saved: %s (%d sheets, %d clusters total)",
                 output_file, length(sheet_summary), global_counter - 1L))
