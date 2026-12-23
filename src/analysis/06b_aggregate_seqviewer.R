#!/usr/bin/env Rscript
# 파일 경로: src/analysis/06b_aggregate_seqviewer.R
# 목적: 모든 pairwise staging JSON을 하나의 CMG-SeqViewer import 패키지로 집계
# RNA-Seq_DE_GO_analysis/06b_aggregate_seqviewer.R 과 구조/출력 포맷 통일
#
# Usage:
#   Rscript 06b_aggregate_seqviewer.R <config_path> <output_dir>
#
# Output:
#   {output_dir}/seqviewer/seqviewer_manifest.json   ← SeqViewer import용
#   {output_dir}/seqviewer/seqviewer_import.zip       ← parquet + manifest 묶음

suppressPackageStartupMessages({
  library(yaml)
  library(jsonlite)
})

`%||%` <- function(x, y) if (is.null(x)) y else x

# ─────────────────────────────────────────────────────────────
# 인자 파싱
# ─────────────────────────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript 06b_aggregate_seqviewer.R <config_path> <output_dir>")
}
config_path <- args[1]
output_dir  <- args[2]

config <- yaml.load_file(config_path)

seqviewer_dir <- file.path(output_dir, "seqviewer")
staging_dir   <- file.path(seqviewer_dir, "staging")
datasets_dir  <- file.path(seqviewer_dir, "datasets")
manifest_path <- file.path(seqviewer_dir, "seqviewer_manifest.json")
zip_path      <- file.path(normalizePath(seqviewer_dir), "seqviewer_import.zip")

cat("\n=== SeqViewer Aggregate Export ===\n")
cat(sprintf("Output dir: %s\n\n", output_dir))

# ─────────────────────────────────────────────────────────────
# staging JSON 수집
# ─────────────────────────────────────────────────────────────
staging_files <- list.files(staging_dir, pattern = "_entries\\.json$",
                            full.names = TRUE)

if (length(staging_files) == 0) {
  cat("[WARN] No staging JSON files found. Run 06_export_seqviewer.R first.\n")
  quit(status = 0)
}

cat(sprintf("Found %d staging file(s):\n", length(staging_files)))
for (f in staging_files) cat(sprintf("  %s\n", basename(f)))

all_entries <- lapply(staging_files, function(f) {
  tryCatch(
    fromJSON(f, simplifyVector = FALSE),
    error = function(e) { cat(sprintf("[WARN] Failed to read %s: %s\n", f, e$message)); list() }
  )
})
all_entries <- unlist(all_entries, recursive = FALSE)
cat(sprintf("\nTotal entries: %d\n", length(all_entries)))

# ─────────────────────────────────────────────────────────────
# 프로젝트 레벨 매니페스트 생성 (RNA-seq 버전과 동일 스키마)
# ─────────────────────────────────────────────────────────────
project_id <- basename(config$output_dir %||% output_dir)
pairs_raw  <- config$da_analysis$pairwise_comparisons %||% list()
pairs      <- vapply(pairs_raw, function(p) paste0(p[[1]], "_vs_", p[[2]]), character(1))

# 타입별 집계
da_entries      <- Filter(function(e) e$dataset_type == "differential_accessibility", all_entries)
go_entries      <- Filter(function(e) e$dataset_type == "go_analysis", all_entries)
motif_entries   <- Filter(function(e) e$dataset_type == "motif_enrichment", all_entries)
chromvar_entries <- Filter(function(e) e$dataset_type == "chromvar_diff_tf", all_entries)
tobias_entries  <- Filter(function(e) e$dataset_type == "tf_footprint", all_entries)

total_peaks <- sum(vapply(da_entries, function(e) e$peak_count %||% 0L, integer(1)))
total_sig   <- sum(vapply(da_entries, function(e) e$significant_peaks %||% 0L, integer(1)))

manifest <- list(
  # ── 프로젝트 메타 (RNA-seq 버전과 동일 필드) ──
  project_id        = project_id,
  pipeline_type     = "atac-seq",          # RNA-seq: "rna-seq"
  assay_type        = "atac-seq",
  pipeline_version  = "1.0.0",
  generated_date    = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"),
  species           = config$species %||% "unknown",
  comparisons       = as.list(pairs),
  # ── 연구자·프로젝트 메타데이터 ──
  researcher        = config$researcher %||% list(),
  project_name      = config$project_name %||% NA_character_,
  analysis_date     = config$analysis_date %||% NA_character_,
  # ── 집계 통계 ──
  summary = list(
    total_datasets       = length(all_entries),
    da_datasets          = length(da_entries),   # RNA-seq: de_datasets
    go_datasets          = length(go_entries),
    motif_datasets       = length(motif_entries),
    chromvar_datasets    = length(chromvar_entries),
    tobias_datasets      = length(tobias_entries),
    total_peaks_analyzed = total_peaks,           # RNA-seq: total_genes_analyzed
    total_significant    = total_sig,             # RNA-seq: total_significant_genes
    padj_cutoff          = config$da_analysis$padj_cutoff   %||% 0.05,
    log2fc_cutoff        = config$da_analysis$log2fc_cutoff %||% 1.0
  ),
  # ── 데이터셋 목록 ──
  datasets = all_entries,
  # ── 파일 경로 ──
  directory_structure = list(
    seqviewer_dir = seqviewer_dir,
    datasets_dir  = datasets_dir,
    staging_dir   = staging_dir
  )
)

write_json(manifest, manifest_path, pretty = TRUE, auto_unbox = TRUE)
cat(sprintf("\nManifest saved: %s\n", manifest_path))

# ─────────────────────────────────────────────────────────────
# 카탈로그 stamp: 프로젝트 메타정보(project_name, experiment_id, contrast, organism, 연구자,
# 게놈, dataset_id 등)를 랩 데이터 카탈로그(cmg-data-catalog) 값으로 채운다.
# RNA-Seq_DE_GO_analysis와 같은 코드·같은 규칙. ZIP에 들어가기 전에 실행해야 한다.
# ─────────────────────────────────────────────────────────────
catalog_repo <- config$collection$catalog_repo %||% "/home/ngs/ngs-pipeline/cmg-data-catalog"
stamp_status <- system2("python", c(file.path(catalog_repo, "bin", "catalog"), "stamp",
                                    "--manifest", manifest_path, "--pipeline-config", config_path))
if (stamp_status != 0) stop("catalog stamp failed (cmg-data-catalog 확인)")

# ─────────────────────────────────────────────────────────────
# tf_variability.csv 를 datasets/ 폴더에 평평하게 복사
# (ATAC_PIPELINE_SEQVIEWER_PACKAGING.md 문제 1)
# CMG-SeqViewer chromVAR 로더는 parquet 폴더 기준 상위 3단계까지만 탐색하므로,
# datasets/ 폴더만 분리 배포해도 TF 이름이 보이도록 같은 폴더에 동봉해야 한다.
# ─────────────────────────────────────────────────────────────
tf_variability_dest <- NULL
if (length(chromvar_entries) > 0) {
  tf_variability_src <- file.path(output_dir, "chromvar", "tf_variability.csv")
  if (file.exists(tf_variability_src)) {
    tf_variability_dest <- file.path(datasets_dir, "tf_variability.csv")
    file.copy(tf_variability_src, tf_variability_dest, overwrite = TRUE)
    cat(sprintf("tf_variability.csv copied into datasets/: %s\n", tf_variability_dest))
  } else {
    cat(sprintf("[WARN] tf_variability.csv not found at %s — chromVAR TF names will show as JASPAR IDs only.\n",
                tf_variability_src))
  }
}

# ─────────────────────────────────────────────────────────────
# 납품 전 점검: 앱의 기준 점검 스크립트(cmg-seqviewer scripts/check_manifest.py, 카탈로그에 사본)로
# 확인한다. RNA-Seq_DE_GO_analysis의 06c와 같은 점검. 통과하지 못하면 ZIP을 만들지 않는다.
# ─────────────────────────────────────────────────────────────
check_status <- system2("python", c(file.path(catalog_repo, "bin", "catalog"), "check", seqviewer_dir))
if (check_status != 0) stop("SeqViewer manifest check failed (위 오류 확인, 기준: cmg-seqviewer check_manifest.py)")

# ─────────────────────────────────────────────────────────────
# ZIP 패키지 생성 (manifest + 모든 parquet + tf_variability.csv)
# ─────────────────────────────────────────────────────────────
parquet_files <- list.files(datasets_dir, pattern = "\\.parquet$", full.names = TRUE)

if (length(parquet_files) > 0) {
  files_to_zip <- c(manifest_path, parquet_files)
  # zip은 현재 디렉터리 기준 상대경로로 저장
  old_wd <- getwd()
  setwd(seqviewer_dir)

  zip_files_rel <- c(
    "seqviewer_manifest.json",
    file.path("datasets", basename(parquet_files))
  )
  if (!is.null(tf_variability_dest)) {
    zip_files_rel <- c(zip_files_rel, file.path("datasets", "tf_variability.csv"))
  }

  tryCatch({
    zip(zipfile = zip_path, files = zip_files_rel, zip = Sys.which("zip"))
    cat(sprintf("ZIP package saved: %s\n", zip_path))
    cat(sprintf("  Contents: 1 manifest + %d parquet file(s)\n", length(parquet_files)))
  }, error = function(e) {
    cat(sprintf("[WARN] ZIP creation failed: %s\n", e$message))
    cat("  Parquet files and manifest are available individually.\n")
  })

  setwd(old_wd)
} else {
  cat("[WARN] No parquet files found for zipping.\n")
}

# ─────────────────────────────────────────────────────────────
# 요약 출력
# ─────────────────────────────────────────────────────────────
cat(sprintf("\n=== Export Summary ===\n"))
cat(sprintf("Project:              %s\n",   project_id))
cat(sprintf("Pipeline type:        atac-seq\n"))
cat(sprintf("Comparisons:          %s\n",   paste(pairs, collapse = ", ")))
cat(sprintf("Total datasets:       %d\n",   length(all_entries)))
cat(sprintf("  DA datasets:        %d\n",   length(da_entries)))
cat(sprintf("  GO+KEGG datasets:   %d\n",   length(go_entries)))
cat(sprintf("  Motif datasets:     %d\n",   length(motif_entries)))
cat(sprintf("  chromVAR datasets:  %d\n",   length(chromvar_entries)))
cat(sprintf("  TOBIAS datasets:    %d\n",   length(tobias_entries)))
cat(sprintf("Total peaks analyzed: %s\n",   format(total_peaks, big.mark = ",")))
cat(sprintf("Total significant:    %s\n",   format(total_sig,   big.mark = ",")))
cat(sprintf("\nImport files:\n"))
cat(sprintf("  Manifest: %s\n",  manifest_path))
if (file.exists(zip_path))
  cat(sprintf("  ZIP:      %s\n",  zip_path))
cat("\nDone.\n")
