#!/usr/bin/env Rscript
# 22_compare_peak_annotation.R
#
# Cross-dataset peak annotation(genomic feature) 비율 비교 + 카이제곱 검정
# (docs/plan_cross_dataset_atac_comparison.md §3, scope D).
#
# 각 데이터셋의 매칭 pair에서 peak_annotation_{total|up|down}.csv의 annotation
# 컬럼을 03_peak_annotation_go.R의 FEATURE_ORDER 카테고리 분류 로직(Promoter/5' UTR/
# 3' UTR/Exon/Intron/Downstream/Distal Intergenic)으로 그대로 재분류한 뒤
# [데이터셋 x 카테고리] contingency table을 만들어 chisq.test()로 비율 차이를
# 검정한다(기대빈도 5 미만 셀이 많으면 시뮬레이션 p-value로 자동 대체). 결과는
# 누적 막대그래프(파이차트 아님 — 2개 이상 비교엔 파이차트가 부적절)로 그린다.
# pair별로 반복하며, gene_list(total/up/down)도 옵션으로 반복 가능하다.
#
# 20/21과 동일한 cross_dataset config(datasets/pairs)을 그대로 사용한다.
#
# 사용법: Rscript 22_compare_peak_annotation.R <cross_dataset_config.yaml>
#   예) Rscript 22_compare_peak_annotation.R configs/cross_dataset_hiy-mouse-vs-human.yaml

suppressPackageStartupMessages({
  library(yaml)
  library(ggplot2)
  library(dplyr)
})

`%||%` <- function(x, y) if (is.null(x)) y else x

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) {
  stop("Usage: Rscript 22_compare_peak_annotation.R <cross_dataset_config.yaml>")
}
cross_cfg <- yaml::read_yaml(args[1])

output_dir <- cross_cfg$output_dir %||% stop("[FATAL] output_dir not set in config.")
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

datasets_cfg <- cross_cfg$datasets
if (is.null(datasets_cfg) || length(datasets_cfg) < 2) {
  stop("[FATAL] at least 2 datasets are required in config$datasets.")
}
pairs <- cross_cfg$pairs
if (is.null(pairs) || length(pairs) == 0) stop("[FATAL] config$pairs is empty.")

pa_cfg <- cross_cfg$peak_annotation_comparison %||% list()
gene_lists <- pa_cfg$gene_lists %||% c("total")

dataset_labels <- vapply(datasets_cfg, function(d) d$label, character(1))
project_cfgs <- lapply(datasets_cfg, function(d) yaml::read_yaml(d$config))
names(project_cfgs) <- dataset_labels
project_dirs <- setNames(vapply(dataset_labels, function(lbl) project_cfgs[[lbl]]$output_dir, character(1)), dataset_labels)

message(sprintf("[22_compare_peak_annotation] Datasets (%d): %s",
                 length(dataset_labels), paste(dataset_labels, collapse = ", ")))
message(sprintf("[22_compare_peak_annotation] Pairs (%d): %s",
                 length(pairs), paste(pairs, collapse = ", ")))
message(sprintf("[22_compare_peak_annotation] Gene lists: %s", paste(gene_lists, collapse = ", ")))

# 03_peak_annotation_go.R과 동일한 카테고리/순서/색상 (재사용)
FEATURE_ORDER  <- c("Promoter", "5' UTR", "3' UTR", "Exon",
                    "Intron", "Downstream", "Distal Intergenic")
FEATURE_COLORS <- c(
  "Promoter"          = "#E57373",
  "5' UTR"            = "#FFB74D",
  "3' UTR"            = "#FFF176",
  "Exon"              = "#81C784",
  "Intron"            = "#64B5F6",
  "Downstream"        = "#CE93D8",
  "Distal Intergenic" = "#B0BEC5"
)

categorize_annotation <- function(annotation_vec) {
  dplyr::case_when(
    grepl("Promoter",   annotation_vec) ~ "Promoter",
    grepl("5' UTR",     annotation_vec) ~ "5' UTR",
    grepl("3' UTR",     annotation_vec) ~ "3' UTR",
    grepl("Exon",       annotation_vec) ~ "Exon",
    grepl("Intron",     annotation_vec) ~ "Intron",
    grepl("Downstream", annotation_vec) ~ "Downstream",
    TRUE                                ~ "Distal Intergenic"
  )
}

chisq_summary_rows <- list()

for (gl in gene_lists) {
  for (pr in pairs) {
    message(sprintf("\n--- pair=%s, gene_list=%s ---", pr, gl))

    cat_rows <- list()
    for (lbl in dataset_labels) {
      path <- file.path(project_dirs[[lbl]], "pairwise", pr, sprintf("peak_annotation_%s.csv", gl))
      if (!file.exists(path)) {
        message(sprintf("  [%s] %s 없음 — 건너뜀 (%s)", lbl, sprintf("peak_annotation_%s.csv", gl), path))
        next
      }
      d <- tryCatch(read.csv(path, stringsAsFactors = FALSE), error = function(e) NULL)
      if (is.null(d) || nrow(d) == 0 || !("annotation" %in% colnames(d))) {
        message(sprintf("  [%s] 비어있거나 annotation 컬럼 없음 — 건너뜀", lbl))
        next
      }
      feat <- factor(categorize_annotation(d$annotation), levels = FEATURE_ORDER)
      cat_rows[[lbl]] <- data.frame(Dataset = lbl, Feature = feat, stringsAsFactors = FALSE)
    }

    if (length(cat_rows) < 2) {
      message(sprintf("  [%s / %s] 비교 가능한 데이터셋이 2개 미만 — 건너뜀", pr, gl))
      next
    }
    long_df <- do.call(rbind, cat_rows)

    # contingency table: 행=Dataset, 열=Feature(FEATURE_ORDER 순서 고정, 미관측 카테고리도 0으로 포함)
    ct <- table(factor(long_df$Dataset, levels = dataset_labels), long_df$Feature)

    ct_df <- as.data.frame.matrix(ct)
    ct_df <- data.frame(Dataset = rownames(ct_df), ct_df, check.names = FALSE, stringsAsFactors = FALSE)
    ct_csv <- file.path(output_dir, sprintf("peak_annotation_contingency_%s_%s.csv", pr, gl))
    write.csv(ct_df, ct_csv, row.names = FALSE)

    # 전 데이터셋에서 관측 0인 카테고리(열)는 카이제곱 계산에서 제외(0-합 열은
    # expected frequency 계산에서 0으로 나누기 문제를 일으킴)
    nonzero_cols <- colSums(ct) > 0
    ct_test <- ct[, nonzero_cols, drop = FALSE]

    chisq_res <- NULL
    used_simulation <- FALSE
    if (nrow(ct_test) >= 2 && ncol(ct_test) >= 2) {
      chisq_res <- tryCatch({
        r <- withCallingHandlers(
          chisq.test(ct_test),
          warning = function(w) {
            if (grepl("Chi-squared approximation may be incorrect", conditionMessage(w))) {
              invokeRestart("muffleWarning")
            }
          }
        )
        if (any(r$expected < 5)) {
          used_simulation <<- TRUE
          chisq.test(ct_test, simulate.p.value = TRUE, B = 10000)
        } else {
          r
        }
      }, error = function(e) {
        message(sprintf("  [chisq.test] failed: %s", conditionMessage(e)))
        NULL
      })
    }

    if (!is.null(chisq_res)) {
      message(sprintf("  [chisq.test] X-squared=%.3f, df=%s, p=%.4g%s",
                       chisq_res$statistic,
                       if (used_simulation) "NA(simulated)" else as.character(chisq_res$parameter),
                       chisq_res$p.value,
                       if (used_simulation) " (simulate.p.value=TRUE, B=10000)" else ""))
      chisq_summary_rows[[length(chisq_summary_rows) + 1]] <- data.frame(
        Pair = pr, GeneList = gl,
        X_squared = unname(chisq_res$statistic),
        df = if (used_simulation) NA_integer_ else unname(chisq_res$parameter),
        p_value = chisq_res$p.value,
        Simulated = used_simulation,
        N_datasets = nrow(ct_test), N_categories = ncol(ct_test),
        stringsAsFactors = FALSE
      )
    } else {
      message("  [chisq.test] skipped (insufficient categories/datasets after filtering).")
    }

    # --- 누적 막대그래프(비율 %, 카이제곱 결과는 subtitle에 표기) ---
    pct_df <- long_df %>%
      count(Dataset, Feature, .drop = FALSE) %>%
      group_by(Dataset) %>%
      mutate(Pct = n / sum(n) * 100) %>%
      ungroup()
    pct_df$Dataset <- factor(pct_df$Dataset, levels = dataset_labels)
    pct_df$Feature <- factor(pct_df$Feature, levels = rev(FEATURE_ORDER))

    subtitle <- if (!is.null(chisq_res)) {
      sprintf("Chi-squared test: X2=%.2f, p=%.4g%s",
              chisq_res$statistic, chisq_res$p.value,
              if (used_simulation) " (simulated)" else "")
    } else {
      "Chi-squared test: not computed (insufficient data)"
    }

    p <- ggplot(pct_df, aes(x = Dataset, y = Pct, fill = Feature)) +
      geom_col(width = 0.6) +
      geom_text(aes(label = ifelse(Pct >= 3, sprintf("%.0f%%", Pct), "")),
                position = position_stack(vjust = 0.5), size = 3) +
      scale_fill_manual(values = FEATURE_COLORS, breaks = FEATURE_ORDER) +
      coord_flip() +
      labs(x = NULL, y = "Peaks (%)", fill = "Genomic Feature",
           title = sprintf("Peak Annotation Comparison: %s (%s peaks)", pr, gl),
           subtitle = subtitle) +
      theme_bw(base_size = 12)

    png_path <- file.path(output_dir, sprintf("peak_annotation_comparison_%s_%s.png", pr, gl))
    ggsave(png_path, plot = p, width = 9, height = max(3, 1.1 * length(dataset_labels) + 1.5),
           bg = "white", limitsize = FALSE)
    message(sprintf("  [plot] saved: %s", png_path))
  }
}

if (length(chisq_summary_rows) > 0) {
  chisq_summary <- do.call(rbind, chisq_summary_rows)
  chisq_csv <- file.path(output_dir, "peak_annotation_chisq_summary.csv")
  write.csv(chisq_summary, chisq_csv, row.names = FALSE)
  message(sprintf("\n[22_compare_peak_annotation] Chi-squared summary saved: %s (%d tests)",
                   chisq_csv, nrow(chisq_summary)))
} else {
  message("\n[22_compare_peak_annotation] No chi-squared tests were computed.")
}

message("\n[22_compare_peak_annotation] Done.")
