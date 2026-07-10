#!/usr/bin/env Rscript
# 12_bundle_igv.R
# IGV에서 한 번에 열어볼 수 있도록 BigWig(2차 분석) + consensus peaks +
# 비교별 significant DA peaks BED를 igv_bundle/ 폴더로 모으고 IGV session XML 생성
#
# Usage:
#   Rscript src/analysis/12_bundle_igv.R <config> <output_dir>

suppressPackageStartupMessages({
  library(yaml)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: Rscript 12_bundle_igv.R <config> <output_dir>")
config_file <- args[1]
output_dir  <- args[2]   # top-level output_dir (config$output_dir)

config <- yaml::read_yaml(config_file)

bundle_dir <- file.path(output_dir, "igv_bundle")
bw_dir     <- file.path(bundle_dir, "bigwig")
peaks_dir  <- file.path(bundle_dir, "peaks")
dir.create(bw_dir,    recursive = TRUE, showWarnings = FALSE)
dir.create(peaks_dir, recursive = TRUE, showWarnings = FALSE)

link_bigwig <- function(src_dir, label) {
  if (is.null(src_dir) || src_dir == "" || !dir.exists(src_dir)) {
    message(sprintf("  %s: 경로 없음 — 건너뜀", label))
    return(character(0))
  }
  files <- list.files(src_dir, pattern = "\\.bigWig$", full.names = TRUE)
  dst   <- file.path(bw_dir, basename(files))
  ok    <- file.copy(normalizePath(files), dst, overwrite = TRUE)
  message(sprintf("  %s: %d개 bigWig 복사", label, sum(ok)))
  basename(files)[ok]
}

message("BigWig 링크 중...")
bw_names <- c(
  link_bigwig(config$bigwig$merged_library_dir   %||% "", "merged_library"),
  link_bigwig(config$bigwig$merged_replicate_dir %||% "", "merged_replicate")
)

# ── consensus peaks ─────────────────────────────────────────────
consensus_path   <- config$consensus_peaks_path %||% NULL
consensus_linked <- !is.null(consensus_path) && file.exists(consensus_path)
if (consensus_linked) {
  file.copy(normalizePath(consensus_path), file.path(bundle_dir, "consensus_peaks.bed"), overwrite = TRUE)
  message("consensus_peaks.bed 복사 완료")
} else {
  message("consensus_peaks_path 없음 — 건너뜀")
}

# ── per-pair significant DA peaks BED ───────────────────────────
pairs <- sapply(config$da_analysis$pairwise_comparisons,
                function(p) sprintf("%s_vs_%s", p[[1]], p[[2]]))
pair_beds <- character(0)
for (pair in pairs) {
  src <- file.path(output_dir, "pairwise", pair, "sig_peaks_igv.bed")
  if (file.exists(src) && file.size(src) > 0) {
    dst_name <- sprintf("%s_sig_peaks.bed", pair)
    file.copy(normalizePath(src), file.path(peaks_dir, dst_name), overwrite = TRUE)
    pair_beds <- c(pair_beds, dst_name)
  } else {
    message(sprintf("  경고: %s 없음 — 건너뜀", src))
  }
}
message(sprintf("DA significant peaks BED: %d개 복사", length(pair_beds)))

# ── IGV session XML ──────────────────────────────────────────────
genome_map <- c(human = "hg38", mouse = "mm10")
genome_id  <- config$igv_bundle$genome %||% genome_map[[config$species %||% "mouse"]] %||% "mm10"

resources <- c(
  file.path("bigwig", bw_names),
  if (consensus_linked) "consensus_peaks.bed" else NULL,
  file.path("peaks", pair_beds)
)

xml_lines <- c(
  '<?xml version="1.0" encoding="UTF-8" standalone="no"?>',
  sprintf('<Session genome="%s" hasGeneTrack="true" hasSequenceTrack="true" version="8">', genome_id),
  '    <Resources>',
  sprintf('        <Resource path="%s"/>', resources),
  '    </Resources>',
  '</Session>'
)
writeLines(xml_lines, file.path(bundle_dir, "igv_session.xml"))

message(sprintf("\nIGV bundle 완료: %s (%d bigWig, %s consensus, %d DA BED)",
                bundle_dir, length(bw_names), ifelse(consensus_linked, "1", "0"), length(pair_beds)))
