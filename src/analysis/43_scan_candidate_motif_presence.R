#!/usr/bin/env Rscript
# 43_scan_candidate_motif_presence.R
#
# 42번 최종 후보 테이블(322개 유전자)의 "4번째 증거층" — population 수준 enrichment가
# 아니라, 이 특정 유전자의 이 특정 peak 서열에 실제로 그 motif가 있는지 개별 확인한다.
# HOMER annotatePeaks.pl -m (개별 서열 motif 스캔, enrichment 아님)을 사용.
#
# 32/39번 분석에서 나온 "headline" TF(이 조사 전체를 관통하는 이야기)를 고정 패널로
# 스캔한다 — 유전자마다 다른 motif를 찾는 게 아니라 모든 후보에 동일 패널을 적용해서
# 결과가 비교 가능하게 한다:
#   bZIP/AP-1(산화스트레스, persistent_up/concordant 시그널): Bach2, Jun-AP1, Atf7,
#     Fosl2, NF-E2
#   NFkB(delayed_chronic_onset x concordant 시그널): NFkB-p65
#   concordant 상위(Task C): PAX5, ISRE, Brn2
#   discordant_atac_only 상위(Task C, 대조군): p53, ZEB1
#   discordant_opposite 상위(Task C, 대조군): FOXK1, Foxa3, Oct4, Brn1
# 개별 knownResults/known*.motif 파일이 이번 HOMER 실행에는 저장되지 않아(빈 폴더),
# HOMER 설치 자체의 knownTFs 라이브러리에서 이름으로 찾아 재사용한다(같은 PWM 소스).
#
# 사용법: Rscript 43_scan_candidate_motif_presence.R <cross_dataset_config.yaml> <human_project_config.yaml>

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: Rscript 43_scan_candidate_motif_presence.R <cross_dataset_config.yaml> <human_project_config.yaml>")
cross_cfg <- yaml::read_yaml(args[1])
human_cfg <- yaml::read_yaml(args[2])

output_dir <- cross_cfg$output_dir %||% stop("[FATAL] output_dir not set.")
motif_dir  <- file.path(output_dir, "motif_by_pattern")
scan_dir   <- file.path(motif_dir, "candidate_motif_scan")
dir.create(scan_dir, recursive = TRUE, showWarnings = FALSE)

homer_genome <- (human_cfg$motif %||% list())$homer_genome %||% "hg38"
bg_bed_path  <- human_cfg$consensus_peaks_path %||% stop("[FATAL] human config에 consensus_peaks_path 없음.")

homer_path <- Sys.which("findMotifsGenome.pl")
if (nchar(homer_path) == 0) stop("[FATAL] HOMER를 찾을 수 없습니다.")
annotate_path <- Sys.which("annotatePeaks.pl")
if (nchar(annotate_path) == 0) stop("[FATAL] annotatePeaks.pl을 찾을 수 없습니다.")
homer_motif_dir <- file.path(dirname(dirname(annotate_path)), "share", "homer", "data", "knownTFs", "motifs")
if (!dir.exists(homer_motif_dir)) stop(sprintf("[FATAL] HOMER motif 라이브러리를 못 찾음: %s", homer_motif_dir))
message("HOMER known motif 라이브러리: ", homer_motif_dir)

# ── headline motif 패널: 표시용 이름 -> HOMER 라이브러리 파일명(소문자) ──
headline_motifs <- c(
  Bach2 = "bach2", `Jun-AP1` = "jun-ap1", Atf7 = "atf7", Fosl2 = "fosl2", `NF-E2` = "nfe2",
  `NFkB-p65` = "nfkb",
  PAX5 = "pax5", ISRE = "isre", Brn2 = "brn2",
  p53 = "p53", ZEB1 = "zeb1",
  FOXK1 = "foxk1", Foxa3 = "foxa3", Oct4 = "oct4", Brn1 = "brn1"
)
missing_files <- headline_motifs[!file.exists(file.path(homer_motif_dir, sprintf("%s.motif", headline_motifs)))]
if (length(missing_files) > 0) message("  경고: 못 찾은 motif 파일: ", paste(missing_files, collapse = ", "))
headline_motifs <- headline_motifs[file.exists(file.path(homer_motif_dir, sprintf("%s.motif", headline_motifs)))]
message(sprintf("[43] headline motif 패널: %d개 (%s)", length(headline_motifs), paste(names(headline_motifs), collapse = ", ")))

combined_motif_file <- file.path(scan_dir, "headline_motifs_combined.motif")
file.remove(combined_motif_file[file.exists(combined_motif_file)])
for (fname in headline_motifs) {
  file.append(combined_motif_file, file.path(homer_motif_dir, sprintf("%s.motif", fname)))
}
message(sprintf("[43] 통합 motif 파일: %s", combined_motif_file))

# ── 42번 최종 후보 + anchor_peak_id 재조회 ──
final_csv <- file.path(output_dir, "final_target_gene_table.csv")
final_tbl <- read.csv(final_csv, check.names = FALSE, stringsAsFactors = FALSE)
conc_csv <- file.path(output_dir, "temporal_pattern_genes_human_Acute_1D_vs_Control_Promoter_up_rna_concordance.csv")
conc <- read.csv(conc_csv, check.names = FALSE, stringsAsFactors = FALSE)
final_tbl <- dplyr::left_join(final_tbl, conc[, c("human_symbol", "anchor_peak_id")], by = "human_symbol")
message(sprintf("[43] 스캔 대상 후보 유전자: %d개", nrow(final_tbl)))

# ── peak_id -> BED 좌표 ──
bed_ref <- read.table(bg_bed_path, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
idx <- match(final_tbl$anchor_peak_id, bed_ref[[4]])
n_miss <- sum(is.na(idx))
if (n_miss > 0) message(sprintf("  peak_id 매칭 실패: %d / %d", n_miss, nrow(final_tbl)))
keep <- !is.na(idx)
bed_df <- data.frame(chr = bed_ref[[1]][idx[keep]], start = bed_ref[[2]][idx[keep]], end = bed_ref[[3]][idx[keep]],
                      name = bed_ref[[4]][idx[keep]], score = 0, strand = ".")
candidate_bed <- file.path(scan_dir, "candidate_peaks.bed")
write.table(bed_df, candidate_bed, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
message(sprintf("[43] BED 저장: %s (%d peaks)", candidate_bed, nrow(bed_df)))

# ── annotatePeaks.pl -m: 개별 서열 motif 존재 스캔(enrichment 아님) ──
scan_out <- file.path(scan_dir, "annotatePeaks_motif_scan.txt")
cmd <- sprintf("annotatePeaks.pl %s %s -m %s > %s 2> %s",
               candidate_bed, homer_genome, combined_motif_file, scan_out,
               file.path(scan_dir, "annotatePeaks.log"))
message("  실행: ", cmd)
ret <- system(cmd)
if (ret != 0) stop(sprintf("[FATAL] annotatePeaks.pl 종료 코드: %d", ret))

scan_res <- read.table(scan_out, header = TRUE, sep = "\t", quote = "", comment.char = "",
                        check.names = FALSE, stringsAsFactors = FALSE)
colnames(scan_res)[1] <- "peak_id"
message(sprintf("[43] annotatePeaks 결과: %d peaks x %d 컬럼", nrow(scan_res), ncol(scan_res)))

motif_cols <- grep("Distance From Peak", colnames(scan_res), value = TRUE)
message(sprintf("[43] motif 컬럼: %d개", length(motif_cols)))

presence <- data.frame(peak_id = scan_res$peak_id, stringsAsFactors = FALSE)
for (mc in motif_cols) {
  tf_name <- trimws(sub("\\(.*", "", mc))
  presence[[sprintf("has_%s", make.names(tf_name))]] <- !is.na(scan_res[[mc]]) & scan_res[[mc]] != ""
}

final_with_motif <- dplyr::left_join(final_tbl, presence, by = c("anchor_peak_id" = "peak_id"))
has_cols <- grep("^has_", colnames(final_with_motif), value = TRUE)
final_with_motif$n_headline_motifs_present <- rowSums(final_with_motif[, has_cols, drop = FALSE], na.rm = TRUE)

out_csv <- file.path(output_dir, "final_target_gene_table_with_motif.csv")
write.csv(final_with_motif, out_csv, row.names = FALSE)
message(sprintf("\n[43] motif 확인 포함 최종 테이블 저장: %s", out_csv))

message("\n[43] Top-tier 유전자의 motif 존재 여부:")
print(final_with_motif[final_with_motif$is_top_tier, c("human_symbol", "pattern_class", has_cols)])

message("\n[43] headline motif별 보유 비율 (전체 후보 중):")
for (hc in has_cols) {
  message(sprintf("  %-20s %d / %d (%.1f%%)", hc, sum(final_with_motif[[hc]], na.rm = TRUE), nrow(final_with_motif),
                   100 * mean(final_with_motif[[hc]], na.rm = TRUE)))
}

# ── provenance ──
prov_df <- data.frame(
  Item = c("headline motif 패널", "후보 peak BED", "annotatePeaks 스캔"),
  `Source File` = c(paste(file.path(homer_motif_dir, sprintf("%s.motif", headline_motifs)), collapse = " | "),
                     candidate_bed, scan_out),
  Processing = c(
    "HOMER 설치 knownTFs 라이브러리에서 TF 이름으로 직접 찾은 .motif 파일들을 하나로 결합(32/39번 enrichment 결과와 동일 PWM 소스, TF 이름으로 매칭)",
    "42번 최종 후보(322개)의 anchor_peak_id를 consensus_peaks_path BED로 좌표 역조회",
    "annotatePeaks.pl -m (enrichment 아닌 개별 서열 존재 스캔), 컬럼 값 비어있지 않으면 해당 motif 존재로 판정"
  ),
  check.names = FALSE, stringsAsFactors = FALSE
)
write.csv(prov_df, file.path(output_dir, "final_target_gene_table_with_motif_provenance.csv"), row.names = FALSE)

message("\n[43_scan_candidate_motif_presence] Done.")
