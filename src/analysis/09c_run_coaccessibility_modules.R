#!/usr/bin/env Rscript
# 09c_run_coaccessibility_modules.R
# Co-accessibility module 분석 — omnibus test(01a_run_omnibus_da_test.R)로 걸러진
# 유의 peak 서브셋에 한해 DEGreport::degPatterns로 접근성 패턴 기반 클러스터링.
# RNA-Seq_DE_GO_analysis/src/analysis/10_run_coexpression_modules.R 패턴 계승
# (docs/plan_masigpro_degpatterns_upgrade.md §3C)
#
# 기존 09_peak_overlap.R(Venn/UpSet, "어떤 peak가 비교 A/B에 동시에 유의했는가"라는
# 구조적 질문)은 삭제하지 않고 그대로 유지 — 이 스크립트는 나란히 실행되는 추가
# 분석 단계다("여러 조건에 걸쳐 비슷하게 움직이는 peak 그룹은 무엇인가"라는
# 패턴 기반 질문에 답함, §0-(2) 참고).
#
# variants: 유의 peak 집합(omnibus 전체 그룹 기준, variant와 무관하게 동일)은 그대로
# 두고, degPatterns 클러스터링에 쓰는 샘플만 include_groups로 서브셋해서 여러 버전을
# 독립 실행(10c_run_masigpro_timeseries.R의 variants와 동일 패턴, docs/
# plan_cross_dataset_atac_comparison.md §1). variants 미설정 시 기존 include_groups
# 단일값 방식과 완전히 동일하게 동작(하위 호환).
#
# CMG-SeqViewer parquet export는 이번 이식 범위에 포함하지 않음(plan_go_term_clustering.md의
# cross_condition 이식 때와 동일한 판단).
#
# Usage:
#   Rscript src/analysis/09c_run_coaccessibility_modules.R <config> <omnibus_csv> <output_dir>

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
  library(DESeq2)
  library(DEGreport)
  library(dendextend)
  library(openxlsx)
  library(RColorBrewer)
  library(pheatmap)
  library(ggplot2)
  library(clusterProfiler)
  library(enrichplot)
})

source("src/utils/load_data.R")

`%||%` <- function(a, b) if (!is.null(a)) a else b

# ── 인자 파싱 ──────────────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) {
  stop("Usage: Rscript 09c_run_coaccessibility_modules.R <config> <omnibus_csv> <output_dir>")
}
config_file      <- args[1]
omnibus_csv_path <- args[2]
output_dir_base  <- args[3]

dir.create(output_dir_base, recursive = TRUE, showWarnings = FALSE)

config <- yaml::read_yaml(config_file)
cm_cfg <- config$peak_overlap$coaccessibility_modules

if (is.null(cm_cfg) || !isTRUE(cm_cfg$enabled)) {
  message("[09c_run_coaccessibility_modules] peak_overlap.coaccessibility_modules.enabled is not true — skipping.")
  quit(save = "no", status = 0)
}

padj_cutoff      <- cm_cfg$padj_cutoff %||% 1.0e-6
min_peaks        <- cm_cfg$min_peaks %||% 10
min_cluster_size <- cm_cfg$min_cluster_size %||% 5
max_peaks        <- cm_cfg$max_peaks %||% 5000
group_var        <- config$da_analysis$group_variable
variants_cfg     <- cm_cfg$variants  # 선택: list(list(label=..., include_groups=[...]))

message("\n=== Co-accessibility Module Analysis (degPatterns) ===")
message(sprintf("  padj_cutoff      : %s", padj_cutoff))
message(sprintf("  min_peaks        : %d", min_peaks))
message(sprintf("  max_peaks        : %d", max_peaks))
message(sprintf("  min_cluster_size : %d", min_cluster_size))
if (!is.null(variants_cfg)) {
  message(sprintf("  variants         : %s", paste(vapply(variants_cfg, function(v) v$label %||% "(전체 샘플)", character(1)), collapse = ", ")))
}

# ── Omnibus 결과에서 유의 peak 필터 (전체 그룹 기준, variant와 무관하게 공유) ──
# 01a_run_omnibus_da_test.R은 peak_id를 rownames가 아니라 컬럼으로 저장한다.
omnibus_df <- read.csv(omnibus_csv_path, check.names = FALSE)
sig_df <- omnibus_df[!is.na(omnibus_df$padj) & omnibus_df$padj <= padj_cutoff, ]
message(sprintf("[09c_run_coaccessibility_modules] 유의 peak(padj <= %s): %d개", padj_cutoff, nrow(sig_df)))

# degPatterns/pheatmap의 거리행렬·클러스터링 비용은 peak 수의 제곱에 가깝게 커진다.
# ATAC은 유전자 수보다 peak 수가 훨씬 많고 p-value가 극단적으로 작아지기 쉬워서(실측:
# ben-mouse는 padj<=1e-6도 55,707개) padj_cutoff 하나만으로 안전한 크기를 보장하기
# 어렵다 — max_peaks로 상한을 강제한다(RNA-seq에는 없는 ATAC 전용 안전장치, 실측으로
# 필요성 확인됨).
#
# 랭킹 기준: padj 단독이 아니라 "통계적으로 유의하면서 효과크기도 큰" peak을
# 우선한다. omnibus LRT의 padj는 stat(카이제곱 통계량)에서 단조적으로 유도되므로
# stat으로 정렬해도 padj 정렬과 순서가 동일하다 — 즉 LRT 결과 자체에는 별도의
# "효과크기" 축이 없다(여러 조건 중 어디가 어떻게 다른지는 말해주지 않는 omnibus
# 검정의 본질적 한계). 대신 이 peak이 관여하는 pairwise 비교들(01_run_pairwise_da.R이
# 이미 저장한 final_da_results.csv)에서 실측된 max(|log2FC|)를 join해 결합점수
# (-log10(padj) x max|log2FC|)로 랭킹한다 — DA 재실행 없이 이미 있는 값만 재사용.
# docs/plan_cross_dataset_atac_comparison.md §1 부록(랭킹 편향 논의) 참고.
pairwise_pairs <- config$da_analysis$pairwise_comparisons %||% list()
if (nrow(sig_df) > max_peaks && length(pairwise_pairs) > 0) {
  project_dir <- config$output_dir
  fc_tables <- list()
  for (p in pairwise_pairs) {
    pair_name <- paste0(p[[1]], "_vs_", p[[2]])
    da_path <- file.path(project_dir, "pairwise", pair_name, "final_da_results.csv")
    if (!file.exists(da_path)) next
    da_df <- read.csv(da_path, check.names = FALSE)
    da_df <- da_df[!is.na(da_df$log2FoldChange), c("peak_id", "log2FoldChange")]
    fc_tables[[pair_name]] <- da_df
  }
  if (length(fc_tables) > 0) {
    fc_all <- do.call(rbind, fc_tables)
    max_abs_fc <- fc_all %>%
      dplyr::group_by(peak_id) %>%
      dplyr::summarise(max_abs_lfc = max(abs(log2FoldChange)), .groups = "drop")
    sig_df <- dplyr::left_join(sig_df, max_abs_fc, by = "peak_id")
  } else {
    sig_df$max_abs_lfc <- NA_real_
  }
  # 어느 pairwise 비교의 저장된 결과에도 없는(=독립 필터링으로 빠진) peak은
  # max_abs_lfc가 NA — 결합점수에서 0으로 취급해 우선순위를 주지 않는다(안전한 쪽).
  sig_df$max_abs_lfc[is.na(sig_df$max_abs_lfc)] <- 0
  sig_df$combined_score <- -log10(pmax(sig_df$padj, .Machine$double.xmin)) * sig_df$max_abs_lfc
  message(sprintf("[09c_run_coaccessibility_modules] 유의 peak(%d)이 max_peaks(%d)를 초과 — 결합점수(-log10(padj) x max|log2FC|, pairwise 비교 기준)가 가장 높은 %d개만 사용",
                   nrow(sig_df), max_peaks, max_peaks))
  sig_df <- sig_df[order(-sig_df$combined_score), ][seq_len(max_peaks), ]
} else if (nrow(sig_df) > max_peaks) {
  message(sprintf("[09c_run_coaccessibility_modules] 유의 peak(%d)이 max_peaks(%d)를 초과 — pairwise_comparisons 미설정으로 padj 랭킹 사용",
                   nrow(sig_df), max_peaks))
  sig_df <- sig_df[order(sig_df$padj), ][seq_len(max_peaks), ]
}
sig_peak_ids_all <- sig_df$peak_id

if (length(sig_peak_ids_all) < min_peaks) {
  message(sprintf("[09c_run_coaccessibility_modules] 유의 peak %d개(< min_peaks=%d) — 클러스터링 건너뜀.",
                   length(sig_peak_ids_all), min_peaks))
  empty_df <- data.frame(peak_id = character(0), module_id = character(0))
  write.csv(empty_df, file.path(output_dir_base, "coaccessibility_module_assignments.csv"), row.names = FALSE)
  file.copy(config_file, file.path(output_dir_base, "config_used.yml"), overwrite = TRUE)
  message("[09c_run_coaccessibility_modules] Done (skipped — too few significant peaks).")
  quit(save = "no", status = 0)
}

# ── 데이터 로드 (전체 샘플, variant별로 아래에서 include_groups 서브셋) ──────
metadata_full  <- load_metadata(config$metadata_path)
data_list_full <- load_featurecounts(config$count_matrix_path, metadata_full)
counts_full    <- data_list_full$count_matrix[, rownames(metadata_full), drop = FALSE]

# peak_info (좌표/유전자 — 모듈 결과 주석용, variant 무관)
peak_info_df <- load_peak_info(config$peak_info_path %||% NULL)

design_formula <- as.formula(config$da_analysis$design_formula %||% paste("~", group_var))

# GO term clustering(Jaccard)/rrvgo에서 쓰는 공용 헬퍼 + config (variant 무관, 한 번만 정의)
# (03_peak_annotation_go.R/09_peak_overlap.R/10_timecourse_analysis.R과 동일 로직,
# enrichment.term_cluster/enrichment.rrvgo 설정 공유 — plan_go_term_clustering.md §3D)
parse_ratio <- function(x) {
  parts <- as.numeric(strsplit(x, "/")[[1]])
  parts[1] / parts[2]
}
compute_fold_enrichment <- function(go_df) {
  mapply(function(gr, br) parse_ratio(gr) / parse_ratio(br), go_df$GeneRatio, go_df$BgRatio)
}
tc_cfg        <- config$enrichment$term_cluster
tc_enabled    <- if (is.null(tc_cfg) || is.null(tc_cfg$enabled)) TRUE else isTRUE(tc_cfg$enabled)
rrvgo_cfg     <- config$enrichment$rrvgo
rrvgo_enabled <- if (is.null(rrvgo_cfg) || is.null(rrvgo_cfg$enabled)) TRUE else isTRUE(rrvgo_cfg$enabled)

apply_term_cluster_rrvgo <- function(go_res, group_label, ont, out_dir, org_db_name) {
  res_df <- as.data.frame(go_res)
  if (nrow(res_df) == 0) return(invisible(NULL))

  if (tc_enabled) {
    fdr_cutoff        <- tc_cfg$fdr_cutoff %||% 0.05
    fe_cutoff         <- tc_cfg$fold_enrichment_cutoff %||% 2.0
    similarity_cutoff <- if (!is.null(tc_cfg) && "similarity_cutoff" %in% names(tc_cfg)) tc_cfg$similarity_cutoff else 0.7
    n_clusters_tc      <- tc_cfg$n_clusters %||% 5
    hclust_method     <- tc_cfg$hclust_method %||% "average"
    show_top_n        <- tc_cfg$show_top_n %||% 30

    go_df_tc <- res_df
    go_df_tc$FoldEnrichment <- compute_fold_enrichment(go_df_tc)
    sig_ids <- go_df_tc$ID[!is.na(go_df_tc$p.adjust) & go_df_tc$p.adjust < fdr_cutoff &
                            !is.na(go_df_tc$FoldEnrichment) & go_df_tc$FoldEnrichment > fe_cutoff]

    out_termcluster     <- file.path(out_dir, sprintf("go_termcluster_%s_%s.png", group_label, ont))
    out_termcluster_csv <- file.path(out_dir, sprintf("go_termcluster_%s_%s.csv", group_label, ont))
    min_terms_needed <- 3

    if (length(sig_ids) >= min_terms_needed) {
      go_sig <- go_res
      go_sig@result <- go_df_tc[go_df_tc$ID %in% sig_ids, ]

      clus_result <- tryCatch({
        go_sig_termsim <- pairwise_termsim(go_sig, method = "JC", showCategory = length(sig_ids))
        keep <- seq_len(length(sig_ids))
        termsim2 <- go_sig_termsim@termsim[keep, keep]
        termsim2[is.na(termsim2)] <- 0
        termsim2 <- termsim2 + t(termsim2)
        diag(termsim2) <- 1
        hc_manual <- stats::hclust(stats::as.dist(1 - termsim2), method = hclust_method)
        if (!is.null(similarity_cutoff)) {
          clus <- stats::cutree(hc_manual, h = 1 - similarity_cutoff)
        } else {
          clus <- stats::cutree(hc_manual, k = min(n_clusters_tc, length(sig_ids)))
        }
        list(termsim = go_sig_termsim, clus = clus)
      }, error = function(e) {
        message("    [term_cluster] 오류: ", conditionMessage(e))
        NULL
      })

      if (!is.null(clus_result)) {
        clus         <- clus_result$clus
        effective_n  <- length(unique(clus))
        n_singletons <- sum(table(clus) == 1)
        message(sprintf("    [term_cluster:%s] %d terms -> %d clusters, %d singletons",
                         group_label, length(sig_ids), effective_n, n_singletons))

        cluster_df <- go_df_tc[match(names(clus), go_df_tc$Description),
                                c("ID", "Description", "GeneRatio", "BgRatio", "FoldEnrichment",
                                  "pvalue", "p.adjust", "qvalue", "Count", "geneID")]
        cluster_df$cluster <- clus[cluster_df$Description]
        cluster_df <- cluster_df[order(cluster_df$cluster, cluster_df$p.adjust), ]
        write.csv(cluster_df, out_termcluster_csv, row.names = FALSE)

        show_n <- min(as.integer(show_top_n), length(sig_ids))
        tp <- tryCatch({
          treeplot(clus_result$termsim, showCategory = show_n,
                   cluster.params = list(method = hclust_method, n = min(effective_n, show_n)))
        }, error = function(e) {
          message("    [term_cluster] treeplot 실패: ", conditionMessage(e))
          NULL
        })
        if (!is.null(tp)) {
          plot_height <- max(8, show_n * 0.22, min(effective_n, show_n) * 0.4)
          ggsave(out_termcluster, plot = tp, width = 12, height = plot_height, bg = "white", limitsize = FALSE)
        }
      }
    } else {
      message(sprintf("    [term_cluster:%s] 유의 term %d개(FDR<%.3f & FE>%.1f, 최소 %d개 필요) — 건너뜀",
                       group_label, length(sig_ids), fdr_cutoff, fe_cutoff, min_terms_needed))
    }
  }

  if (rrvgo_enabled) {
    suppressPackageStartupMessages(library(rrvgo))
    rrvgo_fdr       <- rrvgo_cfg$fdr_cutoff %||% 0.05
    rrvgo_fe        <- rrvgo_cfg$fold_enrichment_cutoff %||% 2.0
    rrvgo_method    <- rrvgo_cfg$method %||% "Rel"
    rrvgo_threshold <- rrvgo_cfg$threshold %||% 0.7
    rrvgo_score_by  <- rrvgo_cfg$score_by %||% "fdr"

    go_df_rr <- res_df
    go_df_rr$FoldEnrichment <- compute_fold_enrichment(go_df_rr)
    rr_sig_ids <- go_df_rr$ID[!is.na(go_df_rr$p.adjust) & go_df_rr$p.adjust < rrvgo_fdr &
                               !is.na(go_df_rr$FoldEnrichment) & go_df_rr$FoldEnrichment > rrvgo_fe]

    out_rrvgo_csv     <- file.path(out_dir, sprintf("go_rrvgo_%s_%s.csv", group_label, ont))
    out_rrvgo_treemap <- file.path(out_dir, sprintf("go_rrvgo_treemap_%s_%s.png", group_label, ont))
    out_rrvgo_scatter <- file.path(out_dir, sprintf("go_rrvgo_scatter_%s_%s.png", group_label, ont))

    if (length(rr_sig_ids) >= 2) {
      go_df_rr_sig <- go_df_rr[go_df_rr$ID %in% rr_sig_ids, ]
      rr_scores <- if (rrvgo_score_by == "count") {
        setNames(go_df_rr_sig$Count, go_df_rr_sig$ID)
      } else {
        setNames(-log10(go_df_rr_sig$p.adjust), go_df_rr_sig$ID)
      }
      rr_result <- tryCatch({
        simMatrix    <- calculateSimMatrix(rr_sig_ids, orgdb = org_db_name, ont = ont, method = rrvgo_method)
        reducedTerms <- reduceSimMatrix(simMatrix, scores = rr_scores, threshold = rrvgo_threshold, orgdb = org_db_name)
        list(simMatrix = simMatrix, reducedTerms = reducedTerms)
      }, error = function(e) {
        message("    [rrvgo] 오류: ", conditionMessage(e))
        NULL
      })
      if (!is.null(rr_result)) {
        reducedTerms <- rr_result$reducedTerms
        write.csv(reducedTerms, out_rrvgo_csv, row.names = FALSE)
        message(sprintf("    [rrvgo:%s] %d terms -> %d parent groups (threshold=%.2f) 저장",
                         group_label, length(rr_sig_ids), length(unique(reducedTerms$parent)), rrvgo_threshold))

        sp <- tryCatch(scatterPlot(rr_result$simMatrix, reducedTerms), error = function(e) NULL)
        if (!is.null(sp)) ggsave(out_rrvgo_scatter, plot = sp, width = 10, height = 8, bg = "white")

        tryCatch({
          png(out_rrvgo_treemap, width = 12, height = 8, units = "in", res = 300, bg = "white")
          treemapPlot(reducedTerms)
          dev.off()
        }, error = function(e) { if (dev.cur() > 1) dev.off() })
      }
    } else {
      message(sprintf("    [rrvgo:%s] 유의 term %d개(최소 2개 필요) — 건너뜀", group_label, length(rr_sig_ids)))
    }
  }
}

# GO enrichment용 organism DB (variant 무관, 한 번만 로드)
species     <- config$species
db_cfg      <- config$databases[[species]]
org_db_name <- db_cfg$organism_db
library(org_db_name, character.only = TRUE)
org_db       <- get(org_db_name)
go_ontology  <- config$peak_overlap$go_ontology %||% "BP"
min_peaks_go <- config$peak_overlap$min_peaks_for_go %||% 20
kegg_code    <- db_cfg$kegg_code

# variants 미설정이면 기존 include_groups 단일값(또는 NULL=전체)으로 단일 실행
variants <- if (is.null(variants_cfg)) {
  list(list(label = NULL, include_groups = cm_cfg$include_groups))
} else {
  variants_cfg
}

for (variant in variants) {
  label          <- variant$label
  include_groups <- variant$include_groups
  tag <- if (!is.null(label)) sprintf("[%s] ", label) else ""

  message(sprintf("\n--- %s맥락: variant=%s ---", tag, label %||% "(전체 샘플)"))

  metadata     <- metadata_full
  count_matrix <- counts_full
  metadata[[group_var]] <- as.factor(metadata[[group_var]])

  if (!is.null(include_groups)) {
    include_groups <- as.character(include_groups)
    all_groups <- unique(as.character(metadata[[group_var]]))
    unknown_groups <- setdiff(include_groups, all_groups)
    if (length(unknown_groups) > 0) {
      stop(sprintf("[09c_run_coaccessibility_modules] include_groups에 '%s' 컬럼에 없는 값이 있습니다: %s",
                   group_var, paste(unknown_groups, collapse = ", ")))
    }
    keep_samples <- rownames(metadata)[as.character(metadata[[group_var]]) %in% include_groups]
    if (length(keep_samples) < 2) {
      stop("[09c_run_coaccessibility_modules] include_groups 필터 적용 후 샘플이 2개 미만입니다.")
    }
    metadata <- metadata[keep_samples, , drop = FALSE]
    metadata[[group_var]] <- droplevels(metadata[[group_var]])
    count_matrix <- count_matrix[, keep_samples, drop = FALSE]
    message(sprintf("  %sinclude_groups: %s -> %d samples", tag, paste(include_groups, collapse = ", "), length(keep_samples)))
  }

  output_dir <- if (!is.null(label)) file.path(output_dir_base, label) else output_dir_base
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(output_dir, "go_enrichment"), recursive = TRUE, showWarnings = FALSE)

  sig_peak_ids <- intersect(sig_peak_ids_all, rownames(count_matrix))

  # ── 데이터 로드 & VST 변환 (유의 peak만) ──────────────────────
  dds <- DESeqDataSetFromMatrix(countData = count_matrix, colData = metadata, design = design_formula)
  dds <- estimateSizeFactors(dds)
  vsd <- vst(dds, blind = TRUE)
  vst_mat <- assay(vsd)[sig_peak_ids, , drop = FALSE]

  # ── 그룹평균 기준 분산이 0인 peak 제거 ────────────────────────
  # degPatterns 내부 Kendall correlation 거리행렬에서 그룹평균이 상수(sd=0)인 peak가
  # 있으면 correlation이 NA가 되어 diana()가 "NA values in the dissimilarity matrix
  # not allowed"로 죽는다(RNA-seq에서 실제 확인된 실패 사례). 그룹 간 패턴 자체가
  # 없는 peak이므로 클러스터링 입력에서 제외한다.
  group_labels <- as.character(metadata[[group_var]])
  group_means <- sapply(split(seq_len(ncol(vst_mat)), group_labels), function(idx) {
    if (length(idx) == 1) vst_mat[, idx] else rowMeans(vst_mat[, idx, drop = FALSE])
  })
  zero_var_peaks <- rownames(vst_mat)[apply(group_means, 1, function(x) stats::sd(x) == 0)]
  if (length(zero_var_peaks) > 0) {
    message(sprintf("  %s그룹평균 분산=0인 peak %d개 제외(degPatterns 클러스터링 방해)", tag, length(zero_var_peaks)))
    vst_mat <- vst_mat[!(rownames(vst_mat) %in% zero_var_peaks), , drop = FALSE]
  }

  # ── degPatterns로 접근성 패턴 클러스터링 ──────────────────────
  # minc를 명시적으로 낮추지 않으면(기본 15) 유의 peak가 적을 때 클러스터가 조용히 병합/폐기됨.
  # 그룹 수가 적을 때(실측: include_groups로 3그룹만 남긴 경우) degPatterns의 자동 높이-cut
  # 경로가 DEGreport 내부에서 "length of 'dimnames' [2] not equal to array extent"로 죽는
  # 버그가 실제로 발생함(그룹 평균이 몇 안 되는 점이라 상관계수 거리행렬에 tie가 많아지는 게
  # 원인으로 추정) — 그룹 수를 nClusters로 명시하는 경로는 이 버그를 우회한다는 것을 실측으로
  # 확인. 기본 실행이 실패하면 이 경로로 재시도하고, 그래도 실패하면 이 variant만 건너뛴다
  # (한 variant의 실패가 나머지 variant를 막지 않도록).
  patterns <- tryCatch(
    degPatterns(vst_mat, metadata = metadata, time = group_var,
                minc = min_cluster_size, plot = FALSE),
    error = function(e) {
      n_groups <- length(unique(metadata[[group_var]]))
      message(sprintf("  %sdegPatterns 기본 실행 실패(%s) — nClusters=%d로 재시도",
                       tag, conditionMessage(e), n_groups))
      tryCatch(
        degPatterns(vst_mat, metadata = metadata, time = group_var,
                    minc = min_cluster_size, plot = FALSE, nClusters = n_groups),
        error = function(e2) {
          message(sprintf("  %sdegPatterns 재시도도 실패(%s) — 이 variant 건너뜀", tag, conditionMessage(e2)))
          NULL
        }
      )
    }
  )
  if (is.null(patterns)) next

  module_df <- patterns$df
  colnames(module_df)[colnames(module_df) == "genes"]   <- "peak_id"
  colnames(module_df)[colnames(module_df) == "cluster"] <- "module_id"
  module_df <- module_df[, c("peak_id", "module_id")]
  n_modules <- length(unique(module_df$module_id))
  message(sprintf("  %s%d개 peak -> %d개 module", tag, nrow(module_df), n_modules))

  # ── Module 패턴 플롯 (그룹별 평균 z-score +/- SE, 모듈별 facet) ──
  z_mat_all <- t(scale(t(vst_mat[module_df$peak_id, , drop = FALSE])))
  sample_group <- as.character(metadata[colnames(z_mat_all), group_var])

  long_rows <- do.call(rbind, lapply(seq_len(nrow(z_mat_all)), function(i) {
    data.frame(peak_id   = rownames(z_mat_all)[i],
               module_id = module_df$module_id[match(rownames(z_mat_all)[i], module_df$peak_id)],
               group     = sample_group,
               z         = z_mat_all[i, ],
               stringsAsFactors = FALSE)
  }))
  # 그룹 순서: 대조군(pairwise_comparisons의 base 그룹)을 맨 앞에, 이후는
  # pairwise_comparisons에 나열된 순서를 따른다.
  comparisons     <- config$da_analysis$pairwise_comparisons
  base_groups     <- unique(vapply(comparisons, function(x) x[[2]], character(1)))
  compare_groups  <- unique(vapply(comparisons, function(x) x[[1]], character(1)))
  preferred_order <- unique(c(base_groups, compare_groups))
  present_groups  <- unique(sample_group)
  group_levels    <- c(intersect(preferred_order, present_groups),
                        sort(setdiff(present_groups, preferred_order)))
  long_rows$group <- factor(long_rows$group, levels = group_levels)

  pattern_summary <- long_rows %>%
    group_by(module_id, group) %>%
    summarise(mean_z = mean(z), se_z = sd(z) / sqrt(n()), .groups = "drop")

  pattern_plot <- ggplot(pattern_summary, aes(x = group, y = mean_z, group = module_id)) +
    geom_line(color = "steelblue") +
    geom_point(color = "steelblue") +
    geom_errorbar(aes(ymin = mean_z - se_z, ymax = mean_z + se_z), width = 0.15) +
    facet_wrap(~ module_id, scales = "free_y", labeller = label_both) +
    theme_bw(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(x = group_var, y = "Mean z-score (+/- SE)", title = "Co-accessibility module patterns")

  pattern_plot_path <- file.path(output_dir, "coaccessibility_pattern_plot.png")
  ggsave(pattern_plot_path, plot = pattern_plot, width = 10, height = 8, dpi = 300, bg = "white")
  message(sprintf("  %sPattern plot 저장: %s", tag, pattern_plot_path))

  # ── Module heatmap ─────────────────────────────────────────────
  annotation_row <- data.frame(module = factor(module_df$module_id), row.names = module_df$peak_id)
  heatmap_colors <- colorRampPalette(rev(RColorBrewer::brewer.pal(11, "RdBu")))(100)

  heatmap_path <- file.path(output_dir, "coaccessibility_module_heatmap.png")
  png(heatmap_path, width = 12, height = 10, units = "in", res = 300, bg = "white")
  pheatmap(z_mat_all, color = heatmap_colors, annotation_row = annotation_row,
           cluster_rows = TRUE, cluster_cols = TRUE, show_rownames = FALSE)
  dev.off()
  message(sprintf("  %sModule heatmap 저장: %s", tag, heatmap_path))

  # ── 결과 저장 (peak_info 주석 + padj + VST 값) ────────────────
  final_df <- module_df
  final_df$padj <- omnibus_df$padj[match(final_df$peak_id, omnibus_df$peak_id)]
  final_df <- annotate_with_peak_info(final_df, peak_info_df)

  sample_order <- unlist(lapply(sort(unique(as.character(metadata[[group_var]]))), function(grp)
    sort(rownames(metadata)[metadata[[group_var]] == grp])))
  vst_ordered <- as.data.frame(vst_mat[final_df$peak_id, sample_order, drop = FALSE])
  final_df <- cbind(final_df, vst_ordered)

  output_csv_path <- file.path(output_dir, "coaccessibility_module_assignments.csv")
  write.csv(final_df, output_csv_path, row.names = FALSE)
  message(sprintf("  %sCSV 저장: %s", tag, output_csv_path))

  if (isTRUE(config$export$export_to_excel %||% TRUE)) {
    wb <- createWorkbook()
    addWorksheet(wb, "Module_Assignments")
    writeData(wb, "Module_Assignments", final_df, rowNames = FALSE)
    saveWorkbook(wb, file.path(output_dir, "coaccessibility_module_assignments.xlsx"), overwrite = TRUE)
    message(sprintf("  %sExcel 파일 저장 완료.", tag))
  }

  file.copy(config_file, file.path(output_dir, "config_used.yml"), overwrite = TRUE)

  # ── 모듈별 GO enrichment ───────────────────────────────────────
  # 09_peak_overlap.R/10_timecourse_analysis.R의 그룹별 GO 블록과 동일 로직(단일
  # ontology, ENSEMBL -> ENTREZID 변환).
  if (!is.null(peak_info_df)) {
    message(sprintf("\n%s=== GO Enrichment per Co-accessibility Module ===", tag))
    for (mod in sort(unique(module_df$module_id))) {
      mod_peaks <- module_df$peak_id[module_df$module_id == mod]
      message(sprintf("\n  %s[Module %s, n=%d]", tag, mod, length(mod_peaks)))
      if (length(mod_peaks) < min_peaks_go) {
        message(sprintf("    peak 수 부족 (%d < %d), GO 건너뜀", length(mod_peaks), min_peaks_go))
        next
      }
      genes <- peak_info_df %>%
        filter(peak_id %in% mod_peaks, !is.na(gene_id), gene_id != "") %>%
        pull(gene_id) %>% unique()
      entrez <- tryCatch(
        bitr(genes, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org_db)$ENTREZID,
        error = function(e) character(0)
      )
      if (length(entrez) < 5) {
        message(sprintf("    Entrez gene 수 부족 (%d), 건너뜀", length(entrez)))
        next
      }

      # KEGG는 GO와 독립적으로 시도한다(같은 entrez 목록 재사용) — GO가 유의 term
      # 없이 끝나도 KEGG는 별개 검정이라 결과가 있을 수 있다(10c_run_masigpro_timeseries.R
      # 에 먼저 추가한 것과 동일 패턴, docs/plan_cross_dataset_atac_comparison.md 참고).
      kegg_res <- tryCatch(
        enrichKEGG(gene = entrez, organism = kegg_code,
                   pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.25),
        error = function(e) NULL
      )
      if (is.null(kegg_res) || nrow(as.data.frame(kegg_res)) == 0) {
        message("    → KEGG: 유의한 pathway 없음")
      } else {
        kegg_df <- tryCatch(setReadable(kegg_res, OrgDb = org_db, keyType = "ENTREZID"),
                             error = function(e) kegg_res)
        kegg_df <- as.data.frame(kegg_df)
        message(sprintf("    → KEGG: %d pathways", nrow(kegg_df)))
        out_kegg_csv <- file.path(output_dir, "go_enrichment",
                                   sprintf("module_%s_KEGG.csv", mod))
        write.csv(kegg_df, out_kegg_csv, row.names = FALSE)
      }

      res <- tryCatch(
        enrichGO(gene          = entrez,
                 OrgDb         = org_db,
                 ont           = go_ontology,
                 pAdjustMethod = "BH",
                 pvalueCutoff  = 0.05,
                 qvalueCutoff  = 0.25,
                 readable      = TRUE),
        error = function(e) NULL
      )
      if (is.null(res) || nrow(as.data.frame(res)) == 0) {
        message("    → 유의한 GO term 없음")
        next
      }
      message(sprintf("    → %d GO terms", nrow(as.data.frame(res))))
      out_csv <- file.path(output_dir, "go_enrichment",
                           sprintf("module_%s_%s.csv", mod, go_ontology))
      write.csv(as.data.frame(res), out_csv, row.names = FALSE)

      apply_term_cluster_rrvgo(res, sprintf("module_%s", mod), go_ontology,
                                file.path(output_dir, "go_enrichment"), org_db_name)
    }
  }

  message(sprintf("\n%sDone.", tag))
}

message("\n[09c_run_coaccessibility_modules] Done (all variants).")
