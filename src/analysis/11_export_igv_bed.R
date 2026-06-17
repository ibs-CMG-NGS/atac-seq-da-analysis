#!/usr/bin/env Rscript
# 11_export_igv_bed.R
# Significant DA peak만 BED9(itemRgb)로 변환 — IGV에서 UP(빨강)/DOWN(파랑) 색상 구분 표시
#
# Usage:
#   Rscript src/analysis/11_export_igv_bed.R <config> <output_dir>

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
})

source("src/utils/load_data.R")

`%||%` <- function(a, b) if (!is.null(a)) a else b

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: Rscript 11_export_igv_bed.R <config> <output_dir>")
config_file <- args[1]
output_dir  <- args[2]

config <- yaml::read_yaml(config_file)

padj_cutoff <- config$da_analysis$padj_cutoff   %||% 0.05
lfc_cutoff  <- config$da_analysis$log2fc_cutoff %||% 1.0

da_file <- file.path(output_dir, "final_da_results.csv")
if (!file.exists(da_file)) stop("final_da_results.csv 없음: ", da_file)
da <- load_da_results(da_file)

peak_info_df <- load_peak_info(config$peak_info_path %||% NULL)
out_bed <- file.path(output_dir, "sig_peaks_igv.bed")
if (is.null(peak_info_df)) {
  message("peak_info_path 없음 — IGV BED 생성에는 peak 좌표가 필요합니다. 건너뜀")
  file.create(out_bed)
  quit(status = 0)
}

sig <- classify_da_peaks(da, padj_cutoff = padj_cutoff, lfc_cutoff = lfc_cutoff)

bed <- da %>%
  filter(peak_id %in% c(sig$up, sig$down)) %>%
  mutate(direction = ifelse(peak_id %in% sig$up, "up", "down")) %>%
  inner_join(peak_info_df %>% select(peak_id, chr, start, end), by = "peak_id") %>%
  transmute(
    chrom      = chr,
    start      = start,
    end        = end,
    name       = peak_id,
    score      = 500,
    strand     = ".",
    thickStart = start,
    thickEnd   = end,
    itemRgb    = ifelse(direction == "up", "255,0,0", "0,0,255")
  ) %>%
  arrange(chrom, start)

con <- file(out_bed, "w")
writeLines('track name="Significant DA Peaks" description="UP=red DOWN=blue" itemRgb="On"', con)
write.table(bed, con, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
close(con)

message(sprintf("Saved: %s (%d peaks: %d up, %d down)",
                out_bed, nrow(bed), length(sig$up), length(sig$down)))
