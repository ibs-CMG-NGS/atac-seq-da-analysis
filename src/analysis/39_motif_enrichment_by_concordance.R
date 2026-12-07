#!/usr/bin/env Rscript
# 39_motif_enrichment_by_concordance.R
#
# 32번(패턴 클래스별 motif)과 같은 질문을, GO에서 이미 확장한 것과 동일하게 concordance
# 축과 gene-level 교차 축으로 확장한다 — "실제 전사로 이어지는 유전자와 안 이어지는
# 유전자가 다른 TF에 의해 열리는가?"
#
# Task C: concordance 3분류(concordant/discordant_atac_only/discordant_opposite)를
#   "RNA-tested anchor peak 전체(5,184개)"라는 동일 배경으로 실행(32번 Task A와 동일 설계).
# Task D: 38번(gene-level GO 교차)과 동일한 6개 조합(3개 큰 패턴 클래스 x
#   concordant/discordant_atac_only)을, 같은 RNA-tested 배경으로 실행.
#
# 32번의 peak_id -> BED 좌표 역조회 + findMotifsGenome.pl 실행 로직을 그대로 재사용한다.
#
# 사용법: Rscript 39_motif_enrichment_by_concordance.R <cross_dataset_config.yaml> <human_project_config.yaml>

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript 39_motif_enrichment_by_concordance.R <cross_dataset_config.yaml> <human_project_config.yaml>")
}
cross_cfg <- yaml::read_yaml(args[1])
human_cfg <- yaml::read_yaml(args[2])

output_dir <- cross_cfg$output_dir %||% stop("[FATAL] output_dir not set.")
motif_dir  <- file.path(output_dir, "motif_by_pattern")
dir.create(motif_dir, recursive = TRUE, showWarnings = FALSE)

motif_cfg    <- human_cfg$motif %||% list()
homer_genome <- motif_cfg$homer_genome %||% "hg38"
homer_opts   <- motif_cfg$homer_options %||% "-size 200 -mask"
bg_bed_path  <- human_cfg$consensus_peaks_path %||% stop("[FATAL] human config에 consensus_peaks_path 없음.")

homer_path <- Sys.which("findMotifsGenome.pl")
if (nchar(homer_path) == 0) stop("[FATAL] HOMER(findMotifsGenome.pl)를 찾을 수 없습니다.")
message("HOMER 경로: ", homer_path)

conc_csv <- file.path(output_dir, "temporal_pattern_genes_human_Acute_1D_vs_Control_Promoter_up_rna_concordance.csv")
if (!file.exists(conc_csv)) stop(sprintf("[FATAL] %s 없음.", conc_csv))
conc <- read.csv(conc_csv, check.names = FALSE, stringsAsFactors = FALSE)
anchor_conc_col   <- "concordance_Acute_1D_vs_Control"
anchor_tested_col <- "rna_tested_Acute_1D_vs_Control"
conc_pool <- conc[conc[[anchor_tested_col]] == TRUE, ]
message(sprintf("[39_motif_enrichment_by_concordance] RNA-tested anchor 유전자: %d개", nrow(conc_pool)))

if (!file.exists(bg_bed_path)) stop(sprintf("[FATAL] consensus BED 없음: %s", bg_bed_path))
message("Consensus BED 로딩: ", bg_bed_path)
bed_ref <- read.table(bg_bed_path, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
if (ncol(bed_ref) < 4) stop("[FATAL] BED 파일에 4번째 컬럼(peak_id)이 없습니다.")

peaks_to_bed <- function(peak_ids, out_file) {
  idx <- match(peak_ids, bed_ref[[4]])
  n_miss <- sum(is.na(idx))
  if (n_miss > 0) message(sprintf("    peak_id 매칭 실패: %d / %d", n_miss, length(peak_ids)))
  idx <- idx[!is.na(idx)]
  if (length(idx) == 0) return(FALSE)
  bed_df <- data.frame(chr = bed_ref[[1]][idx], start = bed_ref[[2]][idx], end = bed_ref[[3]][idx],
                        name = bed_ref[[4]][idx], score = 0, strand = ".")
  write.table(bed_df, out_file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  message(sprintf("    BED 저장: %s (%d peaks)", out_file, nrow(bed_df)))
  TRUE
}

run_homer <- function(target_bed, out_dir, bg_bed, genome = homer_genome, opts = homer_opts) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  cmd <- sprintf("findMotifsGenome.pl %s %s %s %s -bg %s -p 4",
                 target_bed, genome, out_dir, opts, bg_bed)
  message("  실행: ", cmd)
  ret <- system(cmd)
  if (ret != 0) warning(sprintf("HOMER 종료 코드: %d (%s)", ret, out_dir))
  ret
}

read_homer_known <- function(out_dir) {
  path <- file.path(out_dir, "knownResults.txt")
  if (!file.exists(path)) return(NULL)
  tryCatch(read.table(path, header = TRUE, sep = "\t", fill = TRUE,
                       check.names = FALSE, quote = "", comment.char = ""),
           error = function(e) NULL)
}

# ── RNA-tested anchor peak 전체 = Task C/D 공통 shared background ──
rna_tested_bed <- file.path(motif_dir, "all_rna_tested_anchor_peaks.bed")
peaks_to_bed(conc_pool$anchor_peak_id, rna_tested_bed)

conc_levels <- c("concordant", "discordant_atac_only", "discordant_opposite")
conc_counts <- table(conc_pool[[anchor_conc_col]])
message("[39_motif_enrichment_by_concordance] concordance 카테고리 크기:")
print(conc_counts)

# ── Task C: concordance 3분류 vs shared background ──────────────
taskC_summary <- list()
for (cl in conc_levels) {
  n_cl <- sum(conc_pool[[anchor_conc_col]] == cl)
  message(sprintf("\n[Task C: %s] n=%d", cl, n_cl))
  cl_peaks <- conc_pool$anchor_peak_id[conc_pool[[anchor_conc_col]] == cl]
  cl_bed   <- file.path(motif_dir, sprintf("taskC_%s_peaks.bed", cl))
  ok <- peaks_to_bed(cl_peaks, cl_bed)
  if (!ok) next
  out_dir <- file.path(motif_dir, "taskC", cl)
  run_homer(cl_bed, out_dir, rna_tested_bed)
  known <- read_homer_known(out_dir)
  if (!is.null(known) && nrow(known) > 0) {
    known$concordance_class <- cl
    known$n_target <- n_cl
    write.csv(head(known, 20), file.path(motif_dir, sprintf("taskC_top_known_motifs_%s.csv", cl)), row.names = FALSE)
    taskC_summary[[cl]] <- head(known, 10)
  }
}
if (length(taskC_summary) > 0) {
  taskC_combined <- dplyr::bind_rows(taskC_summary)
  write.csv(taskC_combined, file.path(motif_dir, "taskC_top10_motifs_by_concordance_combined.csv"), row.names = FALSE)
  message(sprintf("\n[Task C] 통합 요약: %s", file.path(motif_dir, "taskC_top10_motifs_by_concordance_combined.csv")))
}

# ── Task D: gene-level 교차(38번과 동일 6개 조합) vs shared background ──
cross_classes <- c("acute1d_only", "intermittent_chronic_reopening", "delayed_chronic_onset")
cross_conc    <- c("concordant", "discordant_atac_only")

taskD_summary <- list()
for (pc in cross_classes) {
  for (cl in cross_conc) {
    label <- sprintf("%s_x_%s", pc, cl)
    combo_peaks <- conc_pool$anchor_peak_id[conc_pool$pattern_class == pc & conc_pool[[anchor_conc_col]] == cl]
    message(sprintf("\n[Task D: %s] n=%d", label, length(combo_peaks)))
    if (length(combo_peaks) < 20) { message("  n<20, 건너뜀"); next }
    combo_bed <- file.path(motif_dir, sprintf("taskD_%s_peaks.bed", label))
    ok <- peaks_to_bed(combo_peaks, combo_bed)
    if (!ok) next
    out_dir <- file.path(motif_dir, "taskD", label)
    run_homer(combo_bed, out_dir, rna_tested_bed)
    known <- read_homer_known(out_dir)
    if (!is.null(known) && nrow(known) > 0) {
      known$combo <- label
      known$n_target <- length(combo_peaks)
      write.csv(head(known, 20), file.path(motif_dir, sprintf("taskD_top_known_motifs_%s.csv", label)), row.names = FALSE)
      taskD_summary[[label]] <- head(known, 10)
    }
  }
}
if (length(taskD_summary) > 0) {
  taskD_combined <- dplyr::bind_rows(taskD_summary)
  write.csv(taskD_combined, file.path(motif_dir, "taskD_top10_motifs_by_cross_combined.csv"), row.names = FALSE)
  message(sprintf("\n[Task D] 통합 요약: %s", file.path(motif_dir, "taskD_top10_motifs_by_cross_combined.csv")))
}

# ── provenance ────────────────────────────────────────────────
prov_df <- data.frame(
  Item = c("입력 concordance 목록", "peak 좌표", "Task C/D 공통 background",
           "Task C target(concordance별)", "Task D target(교차 조합별)"),
  `Source File` = c(conc_csv, bg_bed_path, rna_tested_bed,
                     paste(sprintf("taskC_%s_peaks.bed", conc_levels), collapse = " | "),
                     paste(sprintf("taskD_%s_x_%s_peaks.bed", rep(cross_classes, each = length(cross_conc)), cross_conc), collapse = " | ")),
  Processing = c(
    "31_match_atac_rna_concordance.R 출력 그대로 사용, rna_tested==TRUE만",
    "peak_id를 consensus_peaks_path BED의 4번째 컬럼으로 매칭해 좌표 역조회",
    "conc_pool 전체(anchor_peak_id, n=5184)를 BED로 변환해 Task C/D 공통 background로 사용",
    "concordance_Acute_1D_vs_Control별 peak들만 BED로 추출, findMotifsGenome.pl -bg all_rna_tested_anchor_peaks.bed",
    "pattern_class x concordance 교집합(38번과 동일 6개 조합, n>=20만) peak들만 BED로 추출, 동일 background로 실행"
  ),
  check.names = FALSE, stringsAsFactors = FALSE
)
write.csv(prov_df, file.path(motif_dir, "motif_by_concordance_provenance.csv"), row.names = FALSE)

message("\n[39_motif_enrichment_by_concordance] Done.")
