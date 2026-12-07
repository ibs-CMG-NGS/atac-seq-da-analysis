#!/usr/bin/env Rscript
# 32_motif_enrichment_by_pattern.R
#
# 30_cluster_anchor_temporal_pattern.R이 만든 human 패턴 클래스(persistent_up,
# acute1d_only, ...)별로 HOMER known-motif enrichment를 돌려, "왜 이 유전자들만 이런
# 시간 패턴을 보이는가"에 대한 TF 후보를 찾는다. 기존 05_motif_analysis.R의
# peak_id -> BED 좌표 역조회 + findMotifsGenome.pl 실행 로직을 재사용한다.
#
# Task A: 5개 패턴 클래스(reversed_within_human은 n=3이라 제외) 각각을 "anchor 조건에서
#   테스트된 Promoter&UP 전체(8,302개, 30번 CSV 전체)"라는 동일 배경(shared background)
#   대비로 실행 -> 클래스 간 비교가 성립하는 그래디언트 패널.
# Task B: persistent_up(48개, 가장 오래 열려있음) vs acute1d_only(3,082개, 가장 빨리
#   닫힘) 를 서로의 배경으로 삼아 직접 대조(두 극단 그룹의 TF 시그널 차이).
#
# 사용법: Rscript 32_motif_enrichment_by_pattern.R <cross_dataset_config.yaml>
#           <atac_pattern_csv(30번 출력)> <human_project_config.yaml>
#   예) Rscript 32_motif_enrichment_by_pattern.R \
#         configs/cross_dataset_hiy-mouse-vs-human.yaml \
#         output/cross_species_hiy-mouse-vs-human/temporal_pattern_genes_human_Acute_1D_vs_Control_Promoter_up.csv \
#         configs/config_2026-ljh-hiy-human-atac.yaml

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) {
  stop("Usage: Rscript 32_motif_enrichment_by_pattern.R <cross_dataset_config.yaml> <atac_pattern_csv> <human_project_config.yaml>")
}
cross_cfg   <- yaml::read_yaml(args[1])
pattern_csv <- args[2]
human_cfg   <- yaml::read_yaml(args[3])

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

if (!file.exists(pattern_csv)) stop(sprintf("[FATAL] %s 없음.", pattern_csv))
pop <- read.csv(pattern_csv, check.names = FALSE, stringsAsFactors = FALSE)
message(sprintf("[32_motif_enrichment_by_pattern] 입력 유전자: %d개", nrow(pop)))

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

# ── 전체(anchor) peak BED = Task A의 shared background ─────────
all_bed <- file.path(motif_dir, "all_anchor_promoter_up_peaks.bed")
peaks_to_bed(pop$anchor_peak_id, all_bed)

pattern_counts <- table(pop$pattern_class)
message("[32_motif_enrichment_by_pattern] 패턴 클래스 크기:")
print(pattern_counts)

MIN_N <- 20
classes_to_run <- names(pattern_counts)[pattern_counts >= MIN_N]
message(sprintf("[32_motif_enrichment_by_pattern] Task A 대상 클래스(n>=%d): %s",
                 MIN_N, paste(classes_to_run, collapse = ", ")))

# ── Task A: 클래스별 vs shared background ───────────────────────
taskA_summary <- list()
for (pc in classes_to_run) {
  message(sprintf("\n[Task A: %s] n=%d", pc, pattern_counts[[pc]]))
  pc_peaks <- pop$anchor_peak_id[pop$pattern_class == pc]
  pc_bed   <- file.path(motif_dir, sprintf("taskA_%s_peaks.bed", pc))
  ok <- peaks_to_bed(pc_peaks, pc_bed)
  if (!ok) next
  out_dir <- file.path(motif_dir, "taskA", pc)
  run_homer(pc_bed, out_dir, all_bed)
  known <- read_homer_known(out_dir)
  if (!is.null(known) && nrow(known) > 0) {
    known$pattern_class <- pc
    known$n_target <- pattern_counts[[pc]]
    write.csv(head(known, 20), file.path(motif_dir, sprintf("taskA_top_known_motifs_%s.csv", pc)), row.names = FALSE)
    taskA_summary[[pc]] <- head(known, 10)
  }
}
if (length(taskA_summary) > 0) {
  taskA_combined <- dplyr::bind_rows(taskA_summary)
  write.csv(taskA_combined, file.path(motif_dir, "taskA_top10_motifs_by_pattern_combined.csv"), row.names = FALSE)
  message(sprintf("\n[Task A] 통합 요약: %s", file.path(motif_dir, "taskA_top10_motifs_by_pattern_combined.csv")))
}

# ── Task B: persistent_up vs acute1d_only 직접 대조 ─────────────
message("\n[Task B] persistent_up vs acute1d_only 직접 대조")
pu_peaks <- pop$anchor_peak_id[pop$pattern_class == "persistent_up"]
a1_peaks <- pop$anchor_peak_id[pop$pattern_class == "acute1d_only"]
message(sprintf("  persistent_up n=%d, acute1d_only n=%d", length(pu_peaks), length(a1_peaks)))

pu_bed <- file.path(motif_dir, "taskB_persistent_up_peaks.bed")
a1_bed <- file.path(motif_dir, "taskB_acute1d_only_peaks.bed")
peaks_to_bed(pu_peaks, pu_bed)
peaks_to_bed(a1_peaks, a1_bed)

taskB_out <- file.path(motif_dir, "taskB", "persistent_up_vs_acute1d_only")
run_homer(pu_bed, taskB_out, a1_bed)
taskB_known <- read_homer_known(taskB_out)
if (!is.null(taskB_known) && nrow(taskB_known) > 0) {
  write.csv(head(taskB_known, 20), file.path(motif_dir, "taskB_top_known_motifs_persistent_vs_acute1d.csv"), row.names = FALSE)
  message(sprintf("[Task B] top motifs: %s", file.path(motif_dir, "taskB_top_known_motifs_persistent_vs_acute1d.csv")))
}

# ── provenance ────────────────────────────────────────────────
prov_df <- data.frame(
  Item = c("입력 유전자/패턴 목록", "peak 좌표", "Task A background", "Task A target(클래스별)", "Task B target/background"),
  `Source File` = c(pattern_csv, bg_bed_path, all_bed,
                     paste(sprintf("taskA_%s_peaks.bed", classes_to_run), collapse = " | "),
                     paste(c(pu_bed, a1_bed), collapse = " | ")),
  Processing = c(
    "30_cluster_anchor_temporal_pattern.R 출력 그대로 사용",
    "peak_id를 consensus_peaks_path BED의 4번째 컬럼으로 매칭해 좌표 역조회",
    "pop 전체(anchor_peak_id, n=8302)를 BED로 변환해 Task A 공통 background로 사용",
    sprintf("pattern_class=='%s' peak들만 BED로 추출, findMotifsGenome.pl -bg all_anchor_promoter_up_peaks.bed", "{class}"),
    "persistent_up peak = target, acute1d_only peak = -bg 로 findMotifsGenome.pl 직접 대조"
  ),
  check.names = FALSE, stringsAsFactors = FALSE
)
write.csv(prov_df, file.path(motif_dir, "motif_by_pattern_provenance.csv"), row.names = FALSE)

message("\n[32_motif_enrichment_by_pattern] Done.")
