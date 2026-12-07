#!/usr/bin/env Rscript
# 10c_run_masigpro_timeseries.R
# Time-series DA 분석 (maSigPro, peak count 기반 negative binomial 회귀)
# + 유의 피크 접근성 패턴 클러스터링 (see.genes) + 클러스터별 GO enrichment
# RNA-Seq_DE_GO_analysis/src/analysis/01c_run_masigpro_timeseries.R 패턴 계승
# (docs/plan_masigpro_degpatterns_upgrade.md §3B)
#
# 기존 10_timecourse_analysis.R(K-means, pairwise 유의 peak의 union에 비지도
# 클러스터링, 궤적 자체의 유의성 검정 없음)과 병행 실행 가능한 대안 경로 —
# maSigPro는 각 peak마다 "접근성이 시간에 따라 유의하게 변하는가"를 count 기반
# NB 회귀로 직접 검정한 뒤에만 클러스터링한다(§0 참고).
#
# variants: 한 프로젝트 안에 시간축이 다른 여러 처치 레짐(예: Acute 1D/3D vs
# Chronic 24H/48H)이 공존할 때, 하나의 series로 억지로 합치지 않고 각 레짐을
# 공통 대조군(Control, time=0)을 포함한 독립된 단일 series로 나눠서 각각 돌린다
# (Control을 여러 series에 동시에 공유시키는 maSigPro의 branching series 기능은
# 샘플-count 컬럼 중복이 필요해 이번 이식 범위에서는 지원하지 않음 — 대신 변형마다
# 별도 실행이 훨씬 단순하고 동등한 결과를 준다). variants 미설정 시 기존과 동일하게
# 전체 샘플 단일 실행.
#
# CMG-SeqViewer parquet export는 이번 이식 범위에 포함하지 않음(plan_go_term_clustering.md의
# cross_condition 이식 때와 동일한 판단 — 필요해지면 별도 요청으로 추가).
#
# Usage:
#   Rscript src/analysis/10c_run_masigpro_timeseries.R <config> <output_dir>

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
  library(DESeq2)
  library(edgeR)
  library(MASS)
  library(maSigPro)
  library(openxlsx)
  library(clusterProfiler)
  library(enrichplot)
  library(ggplot2)
})

source("src/utils/load_data.R")

`%||%` <- function(a, b) if (!is.null(a)) a else b

# ── 인자 파싱 ──────────────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript 10c_run_masigpro_timeseries.R <config> <output_dir>")
}
config_file      <- args[1]
output_dir_base  <- args[2]

config <- yaml::read_yaml(config_file)
dir.create(output_dir_base, recursive = TRUE, showWarnings = FALSE)

ms_cfg <- config$timecourse$masigpro
if (is.null(ms_cfg) || !isTRUE(ms_cfg$enabled)) {
  message("[10c_run_masigpro_timeseries] timecourse.masigpro.enabled is not true — skipping.")
  quit(save = "no", status = 0)
}

time_var    <- ms_cfg$time_variable %||% "time"
series_var  <- ms_cfg$series_variable   # NULL이면 단일 시리즈
degree_cfg  <- ms_cfg$degree %||% "auto"
q_value     <- ms_cfg$q_value %||% 0.05
rsq_cutoff  <- ms_cfg$rsq_cutoff %||% 0.6
pattern_k   <- ms_cfg$pattern_k %||% 6
max_peaks   <- ms_cfg$max_peaks %||% 5000
group_var   <- config$da_analysis$group_variable
variants_cfg <- ms_cfg$variants  # 선택: list(list(label=..., include_groups=[...]))

message("\n=== maSigPro Time-Series DA Analysis ===")
message(sprintf("  time_variable  : %s", time_var))
message(sprintf("  series_variable: %s", series_var %||% "(single series)"))
message(sprintf("  degree         : %s", degree_cfg))
message(sprintf("  q_value        : %s", q_value))
message(sprintf("  rsq_cutoff     : %s", rsq_cutoff))
message(sprintf("  max_peaks      : %d", max_peaks))
if (!is.null(variants_cfg)) {
  message(sprintf("  variants       : %s", paste(vapply(variants_cfg, function(v) v$label %||% "(전체 샘플)", character(1)), collapse = ", ")))
}

# ── 데이터 로드 (전체 샘플, variant별로 아래에서 서브셋) ──────────
metadata_full  <- load_metadata(config$metadata_path)
data_list_full <- load_featurecounts(config$count_matrix_path, metadata_full)
# load_featurecounts()는 metadata와 겹치는 컬럼만 남기지만 순서를 보장하지 않으므로
# metadata 기준으로 명시적으로 재정렬한다(01a_run_omnibus_da_test.R과 동일 이슈).
counts_full <- data_list_full$count_matrix[, rownames(metadata_full), drop = FALSE]

peak_info_path <- config$peak_info_path %||% NULL
peak_info_df   <- load_peak_info(peak_info_path)
if (!is.null(peak_info_df)) {
  message(sprintf("peak_info 로드: %d peaks", nrow(peak_info_df)))
}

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
go_ontology  <- config$timecourse$go_ontology %||% "BP"
min_peaks_go <- config$timecourse$min_peaks_for_go %||% 50
kegg_code    <- db_cfg$kegg_code

# variants 미설정이면 전체 샘플로 단일 실행(label=NULL -> output_dir_base 그대로 사용)
variants <- if (is.null(variants_cfg)) list(list(label = NULL, include_groups = NULL)) else variants_cfg

for (variant in variants) {
  label          <- variant$label
  include_groups <- variant$include_groups
  tag <- if (!is.null(label)) sprintf("[%s] ", label) else ""

  message(sprintf("\n--- %s맥락: variant=%s ---", tag, label %||% "(전체 샘플)"))

  metadata <- metadata_full
  counts   <- counts_full
  if (!is.null(include_groups)) {
    if (is.null(group_var) || !group_var %in% colnames(metadata)) {
      stop(sprintf("[10c_run_masigpro_timeseries] include_groups를 쓰려면 da_analysis.group_variable('%s')이 metadata에 있어야 합니다.", group_var))
    }
    include_groups <- as.character(include_groups)
    unknown <- setdiff(include_groups, unique(as.character(metadata[[group_var]])))
    if (length(unknown) > 0) {
      stop(sprintf("[10c_run_masigpro_timeseries] include_groups에 '%s' 컬럼에 없는 값이 있습니다: %s",
                   group_var, paste(unknown, collapse = ", ")))
    }
    keep_samples <- rownames(metadata)[as.character(metadata[[group_var]]) %in% include_groups]
    metadata <- metadata[keep_samples, , drop = FALSE]
    counts   <- counts[, keep_samples, drop = FALSE]
    message(sprintf("  %sinclude_groups: %s -> %d samples", tag, paste(include_groups, collapse = ", "), length(keep_samples)))
  }

  output_dir <- if (!is.null(label)) file.path(output_dir_base, label) else output_dir_base
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(output_dir, "go_enrichment"), recursive = TRUE, showWarnings = FALSE)

  # ── time / series 컬럼 검증 ────────────────────────────────────
  if (!time_var %in% colnames(metadata)) {
    stop(sprintf("[10c_run_masigpro_timeseries] time_variable '%s'가 metadata에 없습니다.", time_var))
  }
  metadata[[time_var]] <- suppressWarnings(as.numeric(metadata[[time_var]]))
  if (any(is.na(metadata[[time_var]]))) {
    stop(sprintf("[10c_run_masigpro_timeseries] time_variable '%s'에 숫자로 변환할 수 없는 값이 있습니다.", time_var))
  }

  if (!is.null(series_var) && !series_var %in% colnames(metadata)) {
    stop(sprintf("[10c_run_masigpro_timeseries] series_variable '%s'가 metadata에 없습니다.", series_var))
  }
  series_groups <- if (!is.null(series_var)) as.character(metadata[[series_var]]) else rep("all", nrow(metadata))

  # 시리즈별 최소 3개의 서로 다른 time point 요구 (maSigPro 하드 제약)
  n_time_per_series <- sapply(split(metadata[[time_var]], series_groups), function(x) length(unique(x)))
  bad_series <- names(n_time_per_series)[n_time_per_series < 3]
  if (length(bad_series) > 0) {
    stop(sprintf("[10c_run_masigpro_timeseries] 시점이 3개 미만인 series가 있습니다(maSigPro는 >=3 필요): %s",
                 paste(bad_series, collapse = ", ")))
  }

  min_n_time <- min(n_time_per_series)
  if (identical(degree_cfg, "auto")) {
    degree <- min(min_n_time - 1, 2)
  } else {
    degree <- as.integer(degree_cfg)
    if (degree > min_n_time - 1) {
      stop(sprintf("[10c_run_masigpro_timeseries] degree=%d가 허용 최대값(n_timepoints-1=%d)을 초과합니다.",
                   degree, min_n_time - 1))
    }
  }
  message(sprintf("  %sdegree = %d (series 중 최소 distinct time point = %d)", tag, degree, min_n_time))

  # ── edesign 행렬 구성 ──────────────────────────────────────────
  interaction_key <- paste(metadata[[time_var]], series_groups, sep = "___")
  replicates_id   <- as.integer(factor(interaction_key, levels = unique(interaction_key)))

  if (is.null(series_var)) {
    edesign <- data.frame(Time = metadata[[time_var]], Replicates = replicates_id, Group = 1L)
  } else {
    series_levels <- sort(unique(series_groups))
    dummy_cols <- as.data.frame(sapply(series_levels, function(lv) as.integer(series_groups == lv)))
    colnames(dummy_cols) <- make.names(series_levels)
    edesign <- cbind(data.frame(Time = metadata[[time_var]], Replicates = replicates_id), dummy_cols)
  }
  rownames(edesign) <- rownames(metadata)
  edesign <- edesign[colnames(counts), , drop = FALSE]

  design_mat_masigpro <- make.design.matrix(edesign, degree = degree)

  # ── Pre-filtering (edgeR::filterByExpr, Time x Series 셀 기준) ───
  dge_all <- DGEList(counts = as.matrix(counts))
  keep_peaks <- filterByExpr(dge_all, group = factor(edesign$Replicates))
  counts_filtered <- as.matrix(counts[keep_peaks, , drop = FALSE])
  message(sprintf("  %sPre-filtering: %d / %d peaks 유지", tag, sum(keep_peaks), length(keep_peaks)))

  # ── Dispersion(theta) 외부 추정 (edgeR, Time x Series factor 모델) ──
  dge <- DGEList(counts = counts_filtered)
  dge <- calcNormFactors(dge)
  cell_design_mat <- model.matrix(~ factor(edesign$Replicates))
  dge <- estimateGLMCommonDisp(dge, cell_design_mat)
  theta <- 1 / dge$common.dispersion
  message(sprintf("  %stheta (1/common.dispersion) = %.3f", tag, theta))

  # ── maSigPro 회귀 (p.vector -> T.fit -> get.siggenes) ─────────────
  min_obs <- min(6, nrow(edesign))
  fit <- p.vector(counts_filtered, design_mat_masigpro, counts = TRUE,
                   family = negative.binomial(theta), theta = theta,
                   Q = q_value, MT.adjust = "BH", min.obs = min_obs)
  message(sprintf("  %sp.vector: %d peaks 검정, %d개 모델 적합 유의(Q=%s)", tag, fit$g, nrow(fit$SELEC), q_value))

  tstep <- T.fit(fit, step.method = "backward", alfa = q_value)
  sigs  <- get.siggenes(tstep, rsq = rsq_cutoff, vars = "all")

  sig_peak_ids <- unique(as.character(rownames(sigs$sig.genes$sig.profiles)))
  message(sprintf("  %s유의 peak %d개 (R-squared >= %s)", tag, length(sig_peak_ids), rsq_cutoff))

  # see.genes()의 계층적 클러스터링 비용은 peak 수의 제곱에 가깝게 커진다. ATAC은
  # 유전자 수보다 peak 수가 훨씬 많아 rsq_cutoff 하나만으로 안전한 크기를 보장하기
  # 어렵다(실측: 09c_run_coaccessibility_modules.R에서 동일한 문제 확인, max_peaks
  # 도입 배경 참고) — max_peaks로 상한을 강제하고, 초과분은 R-squared가 가장 높은
  # (모델 적합이 가장 좋은) 것만 남긴다.
  if (length(sig_peak_ids) > max_peaks) {
    pval_df_tmp <- sigs$sig.genes$sig.pvalues
    rsq_col_tmp <- grep("R-squared|r.squared", colnames(pval_df_tmp), value = TRUE, ignore.case = TRUE)[1]
    ranked <- sig_peak_ids[order(-pval_df_tmp[sig_peak_ids, rsq_col_tmp])]
    message(sprintf("  %s유의 peak(%d)이 max_peaks(%d)를 초과 — R-squared가 가장 높은 %d개만 사용",
                     tag, length(sig_peak_ids), max_peaks, max_peaks))
    sig_peak_ids <- ranked[seq_len(max_peaks)]
  }

  if (length(sig_peak_ids) == 0) {
    message(sprintf("  %s유의 peak 없음 — 빈 결과 저장.", tag))
    empty_df <- data.frame(peak_id = character(0), p_value = numeric(0),
                            r_squared = numeric(0), cluster_id = integer(0))
    write.csv(empty_df, file.path(output_dir, "time_series_significant_peaks.csv"), row.names = FALSE)
    file.copy(config_file, file.path(output_dir, "config_used.yml"), overwrite = TRUE)
    message(sprintf("  %sDone (no significant peaks).", tag))
    next
  }

  # ── VST 값 (패턴 클러스터링/시각화용) ────────────────────────────
  dds_vst <- DESeqDataSetFromMatrix(countData = counts_filtered, colData = metadata, design = ~1)
  dds_vst <- estimateSizeFactors(dds_vst)
  vsd     <- vst(dds_vst, blind = TRUE)
  vst_mat <- assay(vsd)

  sample_order <- rownames(edesign)[order(series_groups[match(rownames(edesign), rownames(metadata))],
                                           edesign$Time)]

  # ── 패턴 클러스터링 (see.genes) ──────────────────────────────────
  # 유의 peak가 1개면 see.genes/PlotGroups가 행렬 축소로 죽으므로(실측된 실패 유형) 건너뜀.
  if (length(sig_peak_ids) < 2) {
    message(sprintf("  %s유의 peak 1개 — see.genes 클러스터링 건너뜀.", tag))
    cluster_assignment <- setNames(rep(1L, length(sig_peak_ids)), sig_peak_ids)
  } else {
    pattern_plot_path <- file.path(output_dir, "time_series_pattern_plot.png")
    png(pattern_plot_path, width = 12, height = 10, units = "in", res = 300, bg = "white")
    sg_result <- see.genes(vst_mat[sig_peak_ids, sample_order, drop = FALSE],
                            edesign = edesign[sample_order, , drop = FALSE],
                            k = min(pattern_k, length(sig_peak_ids)),
                            cluster.method = "hclust", newX11 = FALSE)
    dev.off()
    message(sprintf("  %sPattern plot 저장: %s", tag, pattern_plot_path))
    cluster_assignment <- sg_result$cut[sig_peak_ids]
  }

  # ── 통계값(p-value, R-squared) 추출 + 결과 저장 ───────────────────
  pval_df  <- sigs$sig.genes$sig.pvalues
  pval_col <- grep("^p.value$|p-value", colnames(pval_df), value = TRUE, ignore.case = TRUE)[1]
  rsq_col  <- grep("R-squared|r.squared", colnames(pval_df), value = TRUE, ignore.case = TRUE)[1]

  final_df <- data.frame(
    peak_id    = sig_peak_ids,
    p_value    = pval_df[sig_peak_ids, pval_col],
    r_squared  = pval_df[sig_peak_ids, rsq_col],
    cluster_id = as.integer(cluster_assignment[sig_peak_ids]),
    stringsAsFactors = FALSE
  )
  final_df <- annotate_with_peak_info(final_df, peak_info_df)

  vst_ordered <- as.data.frame(vst_mat[sig_peak_ids, sample_order, drop = FALSE])
  final_df <- cbind(final_df, vst_ordered[final_df$peak_id, , drop = FALSE])

  output_csv_path <- file.path(output_dir, "time_series_significant_peaks.csv")
  write.csv(final_df, output_csv_path, row.names = FALSE)
  message(sprintf("  %sCSV 저장: %s", tag, output_csv_path))

  if (isTRUE(config$export$export_to_excel %||% TRUE)) {
    wb <- createWorkbook()
    addWorksheet(wb, "Significant_Peaks")
    writeData(wb, "Significant_Peaks", final_df, rowNames = FALSE)
    saveWorkbook(wb, file.path(output_dir, "time_series_significant_peaks.xlsx"), overwrite = TRUE)
    message(sprintf("  %sExcel 파일 저장 완료.", tag))
  }

  file.copy(config_file, file.path(output_dir, "config_used.yml"), overwrite = TRUE)

  # ── 클러스터별 GO enrichment ──────────────────────────────────
  # 10_timecourse_analysis.R의 K-means 클러스터별 GO 블록과 동일 로직(단일 ontology,
  # ENSEMBL -> ENTREZID 변환). 파일명은 K-means 결과(cluster_{k}_{ont}.csv)와 겹치지
  # 않도록 masigpro_cluster_ 접두사를 쓴다.
  if (!is.null(peak_info_df)) {
    message(sprintf("\n%s=== GO Enrichment per maSigPro Cluster ===", tag))
    n_clusters_ms <- max(final_df$cluster_id)
    for (k in seq_len(n_clusters_ms)) {
      k_peaks <- final_df$peak_id[final_df$cluster_id == k]
      message(sprintf("\n  %s[maSigPro Cluster %d, n=%d]", tag, k, length(k_peaks)))
      if (length(k_peaks) < min_peaks_go) {
        message(sprintf("    peak 수 부족 (%d < %d), GO 건너뜀", length(k_peaks), min_peaks_go))
        next
      }
      genes <- peak_info_df %>%
        filter(peak_id %in% k_peaks, !is.na(gene_id), gene_id != "") %>%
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
      # 없이 끝나도 KEGG는 별개 검정이라 결과가 있을 수 있다(docs/
      # plan_cross_dataset_atac_comparison.md, TS 클러스터 figure 제작 중 발견:
      # 기존엔 KEGG 자체가 계산되지 않았음).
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
                                   sprintf("masigpro_cluster_%d_KEGG.csv", k))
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
                           sprintf("masigpro_cluster_%d_%s.csv", k, go_ontology))
      write.csv(as.data.frame(res), out_csv, row.names = FALSE)

      apply_term_cluster_rrvgo(res, sprintf("masigpro_cluster_%d", k), go_ontology,
                                file.path(output_dir, "go_enrichment"), org_db_name)
    }
  }

  message(sprintf("\n%sDone.", tag))
}

message("\n[10c_run_masigpro_timeseries] Done (all variants).")
