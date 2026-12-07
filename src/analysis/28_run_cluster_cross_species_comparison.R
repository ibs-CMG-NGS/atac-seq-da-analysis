#!/usr/bin/env Rscript
# 28_run_cluster_cross_species_comparison.R
#
# 20_run_cross_species_go_comparison.R은 "pairwise DA 비교"(조건 vs Control) 단위로
# mouse-human GO term을 비교했다. 이 스크립트는 그 축을 한 단계 더 확장해서
# masigpro time-series 클러스터(10c) / degPatterns coexpression module(09c) 각각을
# "같은 반응 패턴을 보이는 유전자 묶음"으로 보고, mouse의 모든 클러스터/모듈과 human의
# 모든 클러스터/모듈 사이의 GO BP term-set Jaccard 유사도를 전부 계산한다 — 어떤
# mouse 클러스터가 어떤 human 클러스터와 기능적으로 가장 비슷한지 찾는 다대다 매칭
# 문제. 재계산 없이 10c/09c가 이미 저장한 masigpro_cluster_{k}_BP.csv / module_{id}_BP.csv
# (raw enrichGO 결과, term_cluster 이전의 전체 유의 term 목록)만 재사용한다.
#
# 유의 term이 0개인 클러스터/모듈은 비교에서 자동 제외된다(실측: 대부분의 클러스터가
# 여기 해당 — ATAC 클러스터 크기가 RNA-seq보다 작아 GO enrichment가 잘 안 걸리는
# 경향, docs/plan_cross_dataset_atac_comparison.md 세션에서 반복 확인됨).
#
# 사용법: Rscript 28_run_cluster_cross_species_comparison.R <cross_dataset_config.yaml>

suppressPackageStartupMessages({
  library(yaml)
  library(ggplot2)
  library(dplyr)
})

`%||%` <- function(x, y) if (is.null(x)) y else x

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) {
  stop("Usage: Rscript 28_run_cluster_cross_species_comparison.R <cross_dataset_config.yaml>")
}
cross_cfg <- yaml::read_yaml(args[1])
output_dir <- cross_cfg$output_dir %||% stop("[FATAL] output_dir not set in config.")
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

datasets_cfg <- cross_cfg$datasets
dataset_labels <- vapply(datasets_cfg, function(d) d$label, character(1))
project_cfgs <- lapply(datasets_cfg, function(d) yaml::read_yaml(d$config))
names(project_cfgs) <- dataset_labels
species_of <- setNames(vapply(dataset_labels, function(lbl) project_cfgs[[lbl]]$species, character(1)), dataset_labels)
mouse_label <- names(species_of)[species_of == "mouse"]
human_label <- names(species_of)[species_of == "human"]
if (length(mouse_label) != 1 || length(human_label) != 1) {
  stop("[FATAL] 이 스크립트는 정확히 mouse 1개 + human 1개 데이터셋 조합만 지원합니다.")
}
mouse_dir <- project_cfgs[[mouse_label]]$output_dir
human_dir <- project_cfgs[[human_label]]$output_dir

read_csv_safe <- function(path) {
  if (!file.exists(path)) return(NULL)
  d <- tryCatch(read.csv(path, check.names = FALSE, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(d) || nrow(d) == 0) return(NULL)
  d
}

# --- variant/go_enrichment 디렉토리 구조를 스캔해 "라벨 -> 유의 GO term ID 집합" 수집 ---
collect_cluster_term_sets <- function(root_dir, mode) {
  if (mode == "ts") {
    ts_root <- file.path(root_dir, "time_series")
    variant_dirs <- list.dirs(ts_root, recursive = FALSE)
    variant_labels <- basename(variant_dirs)
    file_pattern <- "^masigpro_cluster_(\\w+)_BP\\.csv$"
  } else {
    ce_root <- file.path(root_dir, "coexpression_modules")
    sub_dirs <- list.dirs(ce_root, recursive = FALSE)
    sub_dirs <- sub_dirs[basename(sub_dirs) != "go_enrichment"]
    variant_dirs <- c(ce_root, sub_dirs)
    variant_labels <- c("base", basename(sub_dirs))
    file_pattern <- "^module_(\\w+)_BP\\.csv$"
  }

  result <- list()
  for (i in seq_along(variant_dirs)) {
    go_dir <- file.path(variant_dirs[i], "go_enrichment")
    if (!dir.exists(go_dir)) next
    files <- list.files(go_dir, pattern = file_pattern, full.names = TRUE)
    for (f in files) {
      cid <- sub(file_pattern, "\\1", basename(f))
      d <- read_csv_safe(f)
      if (is.null(d) || !("ID" %in% colnames(d))) next
      ids <- unique(d$ID[!is.na(d$p.adjust) & d$p.adjust < 0.05])
      if (length(ids) == 0) next
      key <- sprintf("%s_%s", variant_labels[i], cid)
      result[[key]] <- ids
    }
  }
  result
}

jaccard_matrix <- function(set_a, set_b) {
  mat <- matrix(0, nrow = length(set_a), ncol = length(set_b),
                 dimnames = list(names(set_a), names(set_b)))
  for (i in names(set_a)) for (j in names(set_b)) {
    u <- union(set_a[[i]], set_b[[j]])
    mat[i, j] <- if (length(u) == 0) 0 else length(intersect(set_a[[i]], set_b[[j]])) / length(u)
  }
  mat
}

run_comparison <- function(mode, title_prefix, file_prefix) {
  message(sprintf("\n=== %s ===", title_prefix))
  mouse_sets <- collect_cluster_term_sets(mouse_dir, mode)
  human_sets <- collect_cluster_term_sets(human_dir, mode)
  message(sprintf("  %s: %d개 유의 클러스터/모듈 (%s)", mouse_label, length(mouse_sets), paste(names(mouse_sets), collapse = ", ")))
  message(sprintf("  %s: %d개 유의 클러스터/모듈 (%s)", human_label, length(human_sets), paste(names(human_sets), collapse = ", ")))
  if (length(mouse_sets) == 0 || length(human_sets) == 0) {
    message("  비교 불가(한쪽에 유의 클러스터/모듈 없음) — 건너뜀")
    return(invisible(NULL))
  }

  mat <- jaccard_matrix(mouse_sets, human_sets)
  mat_df <- as.data.frame(mat)
  mat_df <- data.frame(mouse_cluster = rownames(mat), mat_df, check.names = FALSE, stringsAsFactors = FALSE)
  write.csv(mat_df, file.path(output_dir, sprintf("%s_jaccard_matrix.csv", file_prefix)), row.names = FALSE)

  best_rows <- lapply(rownames(mat), function(i) {
    j_best <- colnames(mat)[which.max(mat[i, ])]
    score <- max(mat[i, ])
    n_shared <- length(intersect(mouse_sets[[i]], human_sets[[j_best]]))
    data.frame(mouse_cluster = i, best_human_match = j_best, jaccard = round(score, 3),
               n_shared_terms = n_shared, n_mouse_terms = length(mouse_sets[[i]]),
               n_human_terms = length(human_sets[[j_best]]), stringsAsFactors = FALSE)
  })
  best_df <- do.call(rbind, best_rows)
  write.csv(best_df, file.path(output_dir, sprintf("%s_best_match.csv", file_prefix)), row.names = FALSE)
  message("  best match:")
  for (i in seq_len(nrow(best_df))) {
    message(sprintf("    %s <-> %s : Jaccard=%.3f (공유 %d / mouse %d / human %d term)",
                     best_df$mouse_cluster[i], best_df$best_human_match[i], best_df$jaccard[i],
                     best_df$n_shared_terms[i], best_df$n_mouse_terms[i], best_df$n_human_terms[i]))
  }

  long_df <- as.data.frame(as.table(mat))
  colnames(long_df) <- c("mouse_cluster", "human_cluster", "Jaccard")
  p <- ggplot(long_df, aes(x = human_cluster, y = mouse_cluster, fill = Jaccard)) +
    geom_tile(color = "white") +
    geom_text(aes(label = sprintf("%.2f", Jaccard)), size = 3.5,
              color = ifelse(long_df$Jaccard > 0.3, "white", "black")) +
    scale_fill_gradient(low = "white", high = "#B2182B", limits = c(0, max(1e-6, max(long_df$Jaccard)))) +
    labs(x = sprintf("%s cluster/module", human_label), y = sprintf("%s cluster/module", mouse_label),
         title = sprintf("%s: GO BP Term-Set Jaccard Similarity", title_prefix),
         subtitle = "값 = |공통 유의 GO term| / |합집합 유의 GO term|") +
    theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
  ggsave(file.path(output_dir, sprintf("%s_jaccard_heatmap.png", file_prefix)),
         plot = p, width = max(6, 1.1 * length(human_sets) + 2), height = max(5, 0.9 * length(mouse_sets) + 2),
         bg = "white")
  message(sprintf("  heatmap 저장: %s_jaccard_heatmap.png", file_prefix))
}

run_comparison("ts", "Time-Series Cluster Comparison", "ts_cluster")
run_comparison("coexpr", "Co-accessibility Module Comparison", "coexpr_module")

prov_df <- data.frame(
  Comparison = c("ts_cluster", "coexpr_module"),
  `Source Pattern` = c(
    "{project}/time_series/{variant}/go_enrichment/masigpro_cluster_{k}_BP.csv",
    "{project}/coexpression_modules/[variant]/go_enrichment/module_{id}_BP.csv"
  ),
  Processing = "각 파일의 유의 GO ID(p.adjust<0.05) 집합 추출 -> mouse x human 전체 조합 Jaccard 유사도 행렬 -> 클러스터별 최고 매칭 human 클러스터 도출(재계산 없음, 10c/09c raw enrichGO 결과 재사용)",
  check.names = FALSE, stringsAsFactors = FALSE
)
write.csv(prov_df, file.path(output_dir, "cluster_cross_species_provenance.csv"), row.names = FALSE)

message("\n[28_run_cluster_cross_species_comparison] Done.")
