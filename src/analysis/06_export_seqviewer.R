#!/usr/bin/env Rscript
# 파일 경로: src/analysis/06_export_seqviewer.R
# cmg-seqviewer용 parquet + staging metadata JSON 생성 (per pair)
# RNA-Seq_DE_GO_analysis/06_export_seqviewer.R 과 스키마 통일
#
# Usage:
#   Rscript 06_export_seqviewer.R <config_path> <compare_group> <base_group> <pair_output_dir>
#
# Output (per pair):
#   {output_dir}/seqviewer/datasets/{project_id}_{pair}_DA.parquet
#   {output_dir}/seqviewer/datasets/{project_id}_{pair}_GO_KEGG.parquet   (if enrichment exists)
#   {output_dir}/seqviewer/staging/{pair}_entries.json

suppressPackageStartupMessages({
  library(yaml)
  library(arrow)
  library(jsonlite)
  library(dplyr)
  library(openxlsx)
})

`%||%` <- function(x, y) if (is.null(x)) y else x

source("src/utils/motif_export.R")   # collect_motif_results()
source("src/utils/tobias_export.R")  # read_bindetect()

# ─────────────────────────────────────────────────────────────
# 1. 인자 파싱
# ─────────────────────────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
  stop("Usage: Rscript 06_export_seqviewer.R <config_path> <compare_group> <base_group> <pair_output_dir>")
}
config_path     <- args[1]
compare_group   <- args[2]
base_group      <- args[3]
pair_output_dir <- args[4]   # e.g. output/2026-04-pym-mouse-atac/pairwise/GABA_vs_Veh

config <- yaml.load_file(config_path)

pair_label    <- paste0(compare_group, "_vs_", base_group)
output_dir    <- config$output_dir
# 프로젝트 ID = 카탈로그 ID = SeqViewer project_name. parquet 파일명 접두사로 쓴다: 다른 프로젝트와
# 파일명이 겹치지 않게 (cmg-data-catalog bootstrap.project_id_for, RNA sv_project_name과 같은 규칙)
project_id    <- config$collection$project_id %||% config$project_name %||% basename(sub("/+$", "", output_dir))
seqviewer_dir <- file.path(output_dir, "seqviewer")
datasets_dir  <- file.path(seqviewer_dir, "datasets")
staging_dir   <- file.path(seqviewer_dir, "staging")

dir.create(datasets_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(staging_dir,  recursive = TRUE, showWarnings = FALSE)

cat(sprintf("\n=== SeqViewer Export: %s ===\n", pair_label))

# ─────────────────────────────────────────────────────────────
# 헬퍼 함수 (RNA-seq 06_export_seqviewer.R 동일)
# ─────────────────────────────────────────────────────────────
make_alias_slug <- function(alias, max_len = 80) {
  slug <- gsub("[^\\w\uac00-\ud7a3]+", "_", alias, perl = TRUE)
  slug <- gsub("^_|_$", "", slug)
  substr(slug, 1, max_len)
}

new_uuid <- function() {
  hex <- paste0(sample(c(0:9, letters[1:6]), 32, replace = TRUE), collapse = "")
  paste(
    substr(hex,  1,  8),
    substr(hex,  9, 12),
    paste0("4", substr(hex, 14, 16)),
    paste0(sample(c("8", "9", "a", "b"), 1), substr(hex, 18, 20)),
    substr(hex, 21, 32),
    sep = "-"
  )
}

write_parquet_dataset <- function(df, alias, datasets_dir) {
  uid      <- new_uuid()
  slug     <- make_alias_slug(alias)
  filename <- paste0(project_id, "_", slug, ".parquet")
  # 재실행 시 중복 제거. 예전 이름(접두사 없는 <slug>.parquet, 40자로 자른 slug)도 지운다.
  old_files <- file.path(datasets_dir, unique(c(filename, paste0(slug, ".parquet"),
                                                paste0(substr(slug, 1, 40), ".parquet"))))
  old_files <- old_files[file.exists(old_files)]
  if (length(old_files) > 0) invisible(file.remove(old_files))
  write_parquet(df, file.path(datasets_dir, filename))
  list(uid = uid, filename = filename)
}

# ─────────────────────────────────────────────────────────────
# 2. DA 결과 → parquet
# ─────────────────────────────────────────────────────────────
# 입력: final_da_result.xlsx (DA_Results 시트, annotation 포함) 또는 final_da_results.csv (fallback)
# ※ final_da_result.xlsx 는 03_peak_annotation_go.R 이 생성하는 annotation join 결과:
#   peak_id | chr | start | end | gene_name | gene_id | annotation |
#   distance_to_tss | baseMean | log2FoldChange | lfcSE | pvalue | padj | direction
# ※ CSV fallback 시 annotation 컬럼 없음 → nearest_gene 등이 parquet에 누락됨 (경고 출력)

da_xlsx <- file.path(pair_output_dir, "final_da_result.xlsx")
da_csv  <- file.path(pair_output_dir, "final_da_results.csv")

if (file.exists(da_xlsx)) {
  da_raw <- tryCatch(
    read.xlsx(da_xlsx, sheet = "DA_Results", check.names = FALSE),
    error = function(e) { cat("[WARN] Failed to read xlsx:", e$message, "\n"); NULL }
  )
} else {
  da_raw <- NULL
}

# xlsx가 없거나 비어있으면 CSV fallback
if (is.null(da_raw) || nrow(da_raw) == 0) {
  if (!file.exists(da_csv)) stop(paste("DA results not found:", da_csv))
  cat("[WARN] final_da_result.xlsx not found or empty — falling back to CSV.\n")
  cat("[WARN] Annotation columns (nearest_gene, chromosome, annotation, distance_to_tss)\n")
  cat("[WARN] will be MISSING from parquet. Run 03_peak_annotation_go.R first.\n")
  da_raw <- read.csv(da_csv, check.names = FALSE)
}

# ── 컬럼 표준화 ─────────────────────────────────────────────
# SeqViewer ATACSeqLoader 스키마 기준:
#   nearest_gene   ← gene_name    (RNA-seq과의 JOIN key — 핵심)
#   chromosome     ← chr
#   peak_start     ← start
#   peak_end       ← end
#   gene_id, annotation, distance_to_tss 는 원본 이름 유지
#   DESeq2 통계: baseMean→base_mean, log2FoldChange→log2fc, lfcSE→lfcse, padj→adj_pvalue

da_std <- da_raw %>%
  rename(any_of(c(
    base_mean      = "baseMean",
    log2fc         = "log2FoldChange",
    lfcse          = "lfcSE",
    adj_pvalue     = "padj",
    # annotation 컬럼 표준화 (SeqViewer 스키마)
    nearest_gene   = "gene_name",       # RNA-seq JOIN key
    chromosome     = "chr",
    peak_start     = "start",
    peak_end       = "end"
    # gene_id, annotation, distance_to_tss 는 원본 이름 유지
  )))

# peak_id 컬럼 보장
if (!"peak_id" %in% colnames(da_std) && "Geneid" %in% colnames(da_std)) {
  da_std <- da_std %>% rename(peak_id = Geneid)
}

# annotation 컬럼 포함 여부 확인 및 경고
annotation_cols <- c("nearest_gene", "chromosome", "annotation", "distance_to_tss", "gene_id")
missing_ann     <- annotation_cols[!annotation_cols %in% colnames(da_std)]
if (length(missing_ann) > 0) {
  cat(sprintf("[WARN] Annotation columns missing from parquet: %s\n",
              paste(missing_ann, collapse = ", ")))
  cat("[WARN] MultiOmicsIntegrator RNA+ATAC matching will not work correctly.\n")
} else {
  # nearest_gene이 peak_id와 동일한지 체크 (이전 버그 탐지)
  if ("nearest_gene" %in% colnames(da_std) && "peak_id" %in% colnames(da_std)) {
    n_bad <- sum(da_std$nearest_gene == da_std$peak_id, na.rm = TRUE)
    if (n_bad == nrow(da_std)) {
      stop("[ERROR] nearest_gene equals peak_id for all rows — gene_name mapping failed.")
    }
  }
  cat(sprintf("Annotation columns present: %s\n", paste(annotation_cols, collapse = ", ")))
  if ("nearest_gene" %in% colnames(da_std)) {
    cat(sprintf("nearest_gene sample: %s\n",
                paste(head(da_std$nearest_gene[!is.na(da_std$nearest_gene)], 5), collapse = ", ")))
  }
}

# baseMean = 0 또는 NA 제거 (통계값 전부 NA)
if ("base_mean" %in% colnames(da_std)) {
  n_before <- nrow(da_std)
  da_std   <- da_std %>% filter(!is.na(base_mean) & base_mean > 0)
  cat(sprintf("Filtered %d zero-accessibility peaks; %d peaks retained\n",
              n_before - nrow(da_std), nrow(da_std)))
}

organism  <- config$species %||% ""
condition <- paste(compare_group, "vs", base_group)
da_alias  <- paste(condition, "DA")

# ── 메타데이터 표준화 (ATAC_PIPELINE_SEQVIEWER_PACKAGING.md 요구사항) ─
# genome_build: igv_bundle$genome 명시값 우선, 없으면 species 기본 게놈
# peak_caller : nf-core/atacseq 파이프라인은 항상 MACS2로 peak calling
genome_map   <- c(human = "hg38", mouse = "mm10")
genome_build <- config$igv_bundle$genome %||% genome_map[[organism]] %||% NA_character_
peak_caller  <- "MACS2"

da_info   <- write_parquet_dataset(da_std, da_alias, datasets_dir)

padj_cut <- config$da_analysis$padj_cutoff   %||% 0.05
lfc_cut  <- config$da_analysis$log2fc_cutoff %||% 1.0

sig_count <- sum(
  !is.na(da_std$adj_pvalue) & !is.na(da_std$log2fc) &
  da_std$adj_pvalue < padj_cut & abs(da_std$log2fc) >= lfc_cut,
  na.rm = TRUE
)

# ── staging entry (RNA-seq 스키마 + ATAC 전용 필드) ──────────
da_entry <- list(
  dataset_id           = da_info$uid,
  alias                = da_alias,
  original_filename    = da_info$filename,
  dataset_type         = "differential_accessibility",   # RNA-seq: "differential_expression"
  assay_type           = "atac-seq",                     # ATAC 전용
  experiment_condition = condition,
  organism             = organism,
  genome_build         = genome_build,
  peak_caller          = peak_caller,
  cell_type            = "",
  tissue               = "",
  timepoint            = "",
  row_count            = nrow(da_std),
  peak_count           = nrow(da_std),                   # RNA-seq: gene_count
  significant_peaks    = sig_count,                      # RNA-seq: significant_genes
  padj_cutoff          = padj_cut,
  log2fc_cutoff        = lfc_cut,
  import_date          = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"),
  file_path            = da_info$filename,
  notes                = paste0(config$da_analysis$method %||% "DESeq2"),
  # ── 연구자·프로젝트 메타데이터 ──
  researcher           = config$researcher %||% list(),
  project_name         = config$project_name %||% NA_character_,
  analysis_date        = config$analysis_date %||% NA_character_,
  # ── tags에 researcher 자동 추가 ──
  tags                 = as.list(c("DA", "ATAC", compare_group, base_group, config$researcher %||% NULL))
)
cat(sprintf("DA parquet saved: %s (%d peaks, %d significant)\n",
            da_info$filename, nrow(da_std), sig_count))

# ─────────────────────────────────────────────────────────────
# 3. GO/KEGG 결과 → parquet (RNA-seq 스키마와 완전 동일)
# ─────────────────────────────────────────────────────────────
go_entries <- list()

go_xlsx <- file.path(pair_output_dir, "final_go_result.xlsx")
if (file.exists(go_xlsx)) {
  sheets <- tryCatch(getSheetNames(go_xlsx), error = function(e) character(0))
  # 결과 시트만 읽는다: GO "{UP|DOWN|TOTAL}_{BP|CC|MF}", KEGG "KEGG_{UP|DOWN|TOTAL}".
  # No_Results(유의 term 없음 placeholder)와 Analysis_Info(분석 설정 요약표)는 결과가 아니다.
  # 예전에는 Analysis_Info가 GO 표에 섞여 들어가, term이 0개인 비교도 17행짜리 GO 데이터셋이 됐다.
  data_sheets <- sheets[grepl("^(UP|DOWN|TOTAL)_(BP|CC|MF)$|^KEGG_(UP|DOWN|TOTAL)$", sheets)]

  all_go <- lapply(data_sheets, function(sh) {
    df <- tryCatch(
      read.xlsx(go_xlsx, sheet = sh, check.names = FALSE),
      error = function(e) NULL
    )
    if (is.null(df) || nrow(df) == 0) return(NULL)

    # 시트명에서 gene_set / ontology 추출
    # GO 시트명: "{UP|DOWN|TOTAL}_{BP|CC|MF}", KEGG 시트명: "KEGG_{UP|DOWN|TOTAL}"
    # (06_generate_da_table.R의 sheet_name 규칙과 동일)
    if (grepl("^KEGG_", sh)) {
      gene_set <- tolower(sub("^KEGG_", "", sh))
      ontology <- "KEGG"
    } else {
      parts    <- strsplit(sh, "_")[[1]]
      gene_set <- tolower(parts[1])
      ontology <- parts[2]
    }

    # clusterProfiler 원본 컬럼(ID, Description, GeneRatio, BgRatio, pvalue,
    # p.adjust, qvalue, geneID, Count) → SeqViewer 표준 컬럼명
    df <- df %>%
      rename(any_of(c(
        term_id      = "ID",
        description  = "Description",
        gene_ratio   = "GeneRatio",
        bg_ratio     = "BgRatio",
        fdr          = "p.adjust",
        gene_count   = "Count",
        gene_symbols = "geneID"
      )))
    df$gene_set <- gene_set
    df$ontology <- ontology
    df
  })

  all_go <- Filter(Negate(is.null), all_go)

  if (length(all_go) > 0) {
    go_combined <- bind_rows(all_go)
    go_alias    <- paste(condition, "GO+KEGG")
    go_info     <- write_parquet_dataset(go_combined, go_alias, datasets_dir)

    go_entries[[1]] <- list(
      dataset_id           = go_info$uid,
      alias                = go_alias,
      original_filename    = go_info$filename,
      dataset_type         = "go_analysis",
      assay_type           = "atac-seq",
      experiment_condition = condition,
      organism             = organism,
      genome_build         = genome_build,
      peak_caller          = peak_caller,
      cell_type            = "",
      tissue               = "",
      timepoint            = "",
      row_count            = nrow(go_combined),
      peak_count           = 0L,
      significant_peaks    = 0L,
      import_date          = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"),
      file_path            = go_info$filename,
      notes                = "clusterProfiler enrichGO + enrichKEGG (peak-associated genes)",
      researcher           = config$researcher %||% list(),
      project_name         = config$project_name %||% NA_character_,
      analysis_date        = config$analysis_date %||% NA_character_,
      tags                 = as.list(c("GO", "KEGG", "ATAC", compare_group, base_group, config$researcher %||% NULL))
    )
    cat(sprintf("GO+KEGG parquet saved: %s (%d terms)\n",
                go_info$filename, nrow(go_combined)))
  } else {
    cat("No significant GO/KEGG terms: GO+KEGG dataset not exported.\n")
  }
}

# ─────────────────────────────────────────────────────────────
# 4. Motif Enrichment → parquet (HOMER / AME, 존재 시)
# ─────────────────────────────────────────────────────────────
motif_entries <- list()

run_motif  <- config$motif$run_motif     %||% FALSE
run_ame    <- config$motif_ame$run_ame   %||% FALSE

if (run_motif || run_ame) {
  gene_lists_motif <- unique(c(
    if (run_motif) config$motif$gene_lists    %||% c("up", "down") else character(0),
    if (run_ame)   config$motif_ame$gene_lists %||% c("up", "down") else character(0)
  ))

  motif_combined <- collect_motif_results(
    homer_dir  = if (run_motif) file.path(pair_output_dir, "motif")     else NULL,
    ame_dir    = if (run_ame)   file.path(pair_output_dir, "motif_ame") else NULL,
    gene_lists = gene_lists_motif
  )

  if (!is.null(motif_combined) && nrow(motif_combined) > 0) {
    motif_alias <- paste(condition, "Motif")
    motif_info  <- write_parquet_dataset(motif_combined, motif_alias, datasets_dir)
    tools_used  <- paste(sort(unique(motif_combined$tool)), collapse = "+")

    motif_entries[[1]] <- list(
      dataset_id           = motif_info$uid,
      alias                = motif_alias,
      original_filename    = motif_info$filename,
      dataset_type         = "motif_enrichment",
      assay_type           = "atac-seq",
      experiment_condition = condition,
      organism             = organism,
      genome_build         = genome_build,
      peak_caller          = peak_caller,
      cell_type            = "",
      tissue               = "",
      timepoint            = "",
      row_count            = nrow(motif_combined),
      peak_count           = 0L,
      significant_peaks    = 0L,
      import_date          = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"),
      file_path            = motif_info$filename,
      notes                = sprintf("Tools: %s; Directions: %s",
                                     tools_used,
                                     paste(sort(unique(motif_combined$direction)), collapse = "+")),
      researcher           = config$researcher %||% list(),
      project_name         = config$project_name %||% NA_character_,
      analysis_date        = config$analysis_date %||% NA_character_,
      tags                 = as.list(c("Motif", "ATAC", compare_group, base_group,
                                       sort(unique(motif_combined$tool)), config$researcher %||% NULL))
    )
    cat(sprintf("Motif parquet saved: %s (%d entries, tools: %s)\n",
                motif_info$filename, nrow(motif_combined), tools_used))
  }
}

# ─────────────────────────────────────────────────────────────
# 5. chromVAR Differential TF → parquet (존재 시)
# ─────────────────────────────────────────────────────────────
chromvar_entries <- list()

if (config$chromvar$run_chromvar %||% FALSE) {
  diff_tf_csv <- file.path(output_dir, "chromvar", "differential_tf",
                           paste0(pair_label, "_diff_tf.csv"))

  if (file.exists(diff_tf_csv)) {
    cv_raw <- tryCatch(
      read.csv(diff_tf_csv, check.names = FALSE),
      error = function(e) { cat("[WARN] chromVAR diff TF CSV 읽기 실패:", e$message, "\n"); NULL }
    )

    if (!is.null(cv_raw) && nrow(cv_raw) > 0) {
      # SeqViewer chromvar_diff_tf 표준 컬럼으로 변환
      cv_std <- cv_raw %>%
        rename(any_of(c(
          tf_name             = "motif",
          delta_zscore        = "delta",
          mean_zscore_compare = "mean_compare",
          mean_zscore_base    = "mean_base"
        )))

      chromvar_alias <- paste(condition, "chromVAR DiffTF")
      chromvar_info  <- write_parquet_dataset(cv_std, chromvar_alias, datasets_dir)
      n_sig_cv <- sum(!is.na(cv_std$padj) & cv_std$padj < padj_cut, na.rm = TRUE)

      chromvar_entries[[1]] <- list(
        dataset_id           = chromvar_info$uid,
        alias                = chromvar_alias,
        original_filename    = chromvar_info$filename,
        dataset_type         = "chromvar_diff_tf",
        assay_type           = "atac-seq",
        experiment_condition = condition,
        organism             = organism,
        genome_build         = genome_build,
        peak_caller          = peak_caller,
        cell_type            = "",
        tissue               = "",
        timepoint            = "",
        row_count            = nrow(cv_std),
        peak_count           = 0L,
        significant_peaks    = n_sig_cv,
        padj_cutoff          = padj_cut,
        log2fc_cutoff        = 0,
        import_date          = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"),
        file_path            = chromvar_info$filename,
        notes                = "chromVAR Wilcoxon differential TF activity (JASPAR2020)",
        researcher           = config$researcher %||% list(),
        project_name         = config$project_name %||% NA_character_,
        analysis_date        = config$analysis_date %||% NA_character_,
        tags                 = as.list(c("chromVAR", "TF", "ATAC", compare_group, base_group, config$researcher %||% NULL))
      )
      cat(sprintf("chromVAR DiffTF parquet saved: %s (%d TFs, %d sig)\n",
                  chromvar_info$filename, nrow(cv_std), n_sig_cv))
    }
  } else {
    cat(sprintf("[INFO] chromVAR diff TF CSV 없음 — 건너뜀: %s\n", basename(diff_tf_csv)))
  }
}

# ─────────────────────────────────────────────────────────────
# 6. TOBIAS tf_footprint → parquet (존재 시)
# ─────────────────────────────────────────────────────────────
tobias_entries <- list()

if (config$tobias$run_tobias %||% FALSE) {
  bindetect_txt <- file.path(output_dir, "tobias", pair_label, "bindetect_results.txt")

  if (file.exists(bindetect_txt)) {
    tobias_std <- read_bindetect(bindetect_txt, compare_group, base_group)

    if (!is.null(tobias_std) && nrow(tobias_std) > 0) {
      tobias_alias <- paste(condition, "TOBIAS Footprint")
      tobias_info  <- write_parquet_dataset(tobias_std, tobias_alias, datasets_dir)
      tb_pval_cut  <- config$tobias$pvalue_cutoff %||% 0.05
      n_sig_tb     <- sum(!is.na(tobias_std$footprint_pvalue) &
                          tobias_std$footprint_pvalue < tb_pval_cut, na.rm = TRUE)

      tobias_entries[[1]] <- list(
        dataset_id           = tobias_info$uid,
        alias                = tobias_alias,
        original_filename    = tobias_info$filename,
        dataset_type         = "tf_footprint",
        assay_type           = "atac-seq",
        experiment_condition = condition,
        organism             = organism,
        genome_build         = genome_build,
        peak_caller          = peak_caller,
        cell_type            = "",
        tissue               = "",
        timepoint            = "",
        row_count            = nrow(tobias_std),
        peak_count           = 0L,
        significant_peaks    = n_sig_tb,
        padj_cutoff          = tb_pval_cut,
        log2fc_cutoff        = 0,
        import_date          = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"),
        file_path            = tobias_info$filename,
        notes                = "TOBIAS BINDetect TF footprinting (Tn5-bias corrected)",
        researcher           = config$researcher %||% list(),
        project_name         = config$project_name %||% NA_character_,
        analysis_date        = config$analysis_date %||% NA_character_,
        tags                 = as.list(c("TOBIAS", "Footprint", "TF", "ATAC",
                                         compare_group, base_group, config$researcher %||% NULL))
      )
      cat(sprintf("TOBIAS footprint parquet saved: %s (%d TFs, %d sig)\n",
                  tobias_info$filename, nrow(tobias_std), n_sig_tb))
    }
  } else {
    cat(sprintf("[INFO] TOBIAS bindetect_results.txt 없음 — 건너뜀: %s\n",
                file.path("tobias", pair_label)))
  }
}

# ─────────────────────────────────────────────────────────────
# 7. staging JSON 저장 (RNA-seq와 동일 구조)
# ─────────────────────────────────────────────────────────────
all_entries  <- c(list(da_entry), go_entries,
                  motif_entries, chromvar_entries, tobias_entries)
staging_path <- file.path(staging_dir, paste0(pair_label, "_entries.json"))
write_json(all_entries, staging_path, pretty = TRUE, auto_unbox = TRUE)
cat(sprintf("Staging JSON saved: %s (%d entries)\n",
            staging_path, length(all_entries)))

# 완료 플래그
flag_path <- file.path(pair_output_dir, ".seqviewer_export_done.flag")
file.create(flag_path)
cat("seqviewer export done.\n")
