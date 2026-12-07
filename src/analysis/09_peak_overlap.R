#!/usr/bin/env Rscript
# 09_peak_overlap.R
# Multi-comparison DA peak overlap analysis
# UpSet plot (all comparisons) + Venn diagrams (subsets) + GO enrichment per overlap group
#
# Usage:
#   Rscript src/analysis/09_peak_overlap.R <config> <output_dir>

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(ComplexUpset)
  library(VennDiagram)
  library(grid)
  library(clusterProfiler)
  library(enrichplot)
  library(org.Mm.eg.db)
})

source("src/utils/load_data.R")

`%||%` <- function(a, b) if (!is.null(a)) a else b

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: Rscript 09_peak_overlap.R <config> <output_dir>")
config_file <- args[1]
output_dir  <- args[2]

config <- yaml::read_yaml(config_file)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output_dir, "go_enrichment"), recursive = TRUE, showWarnings = FALSE)

message("\n=== Multi-Comparison Peak Overlap Analysis ===\n")

# ── Config ─────────────────────────────────────────────────────
overlap_cfg    <- config$peak_overlap %||% list()
padj_cutoff    <- config$da_analysis$padj_cutoff   %||% 0.05
lfc_cutoff     <- config$da_analysis$log2fc_cutoff %||% 1.0
min_peaks_go   <- overlap_cfg$min_peaks_for_go     %||% 20
go_ontology    <- overlap_cfg$go_ontology          %||% "BP"
venn_subsets   <- overlap_cfg$venn_subsets         %||% list()
pairs          <- config$da_analysis$pairwise_comparisons
output_base    <- config$output_dir

species        <- config$species
db_cfg         <- config$databases[[species]]
org_db_name    <- db_cfg$organism_db
kegg_code      <- db_cfg$kegg_code
library(org_db_name, character.only = TRUE)
org_db         <- get(org_db_name)

# GO term clustering(Jaccard)/rrvgo에서 쓰는 공용 헬퍼 + config
# (03_peak_annotation_go.R과 동일 로직, enrichment.term_cluster/enrichment.rrvgo 설정 공유)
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

# GO term clustering(Jaccard)+rrvgo를 group_label(여기서는 "group_{safe_pat}") 단위로 적용.
# 03_peak_annotation_go.R과 달리 up/down/total 구분이 없는 단일 gene set 루프라
# (11_run_group_enrichment.R 스타일) up/down 게이트 없이 매 그룹에 적용한다.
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

# ── Load peak_info (좌표/유전자 — membership matrix 주석 + GO 매핑용) ──
peak_info_path <- config$peak_info_path %||% NULL
peak_info_df   <- load_peak_info(peak_info_path)
if (is.null(peak_info_df)) {
  # count_matrix 옆에서 자동 탐색
  candidates <- Sys.glob("/home/ngs/data/ygkim/2026/count_matrix/*_peak_info.csv")
  for (p in candidates) {
    if (grepl(basename(config$output_dir), p) ||
        grepl("ben|pym", p)) {
      peak_info_df <- load_peak_info(p)
      message(sprintf("  peak_info 자동 탐색: %s", p))
      break
    }
  }
}
if (!is.null(peak_info_df)) {
  message(sprintf("peak_info 로드: %d peaks", nrow(peak_info_df)))
}

# ── Load DA results ────────────────────────────────────────────
message("DA results 로딩...")
pair_names <- sapply(pairs, function(p) sprintf("%s_vs_%s", p[[1]], p[[2]]))
da_list <- lapply(pair_names, function(pair) {
  path <- file.path(output_base, "pairwise", pair, "final_da_results.csv")
  if (!file.exists(path)) stop(sprintf("파일 없음: %s", path))
  df <- load_da_results(path)
  df$pair <- pair
  df
})
names(da_list) <- pair_names
message(sprintf("  %d개 비교 로드됨", length(da_list)))

# ── Peak membership matrix ─────────────────────────────────────
message("Peak membership matrix 생성 중...")
all_peaks <- unique(unlist(lapply(da_list, function(df) df$peak_id)))

sig_sets <- lapply(da_list, function(df) {
  df %>%
    filter(!is.na(padj), padj < padj_cutoff, abs(log2FoldChange) >= lfc_cutoff) %>%
    pull(peak_id)
})

membership <- data.frame(peak_id = all_peaks, stringsAsFactors = FALSE)
for (pair in pair_names) {
  membership[[pair]] <- membership$peak_id %in% sig_sets[[pair]]
}

membership_out <- annotate_with_peak_info(membership, peak_info_df)
write.csv(membership_out, file.path(output_dir, "peak_membership_matrix.csv"),
          row.names = FALSE)
message(sprintf("  총 peaks: %d (DA인 것: %d)",
                nrow(membership),
                sum(rowSums(membership[, pair_names, drop = FALSE]) > 0)))

# ── Overlap summary ────────────────────────────────────────────
overlap_df <- membership %>%
  mutate(pattern = apply(.[, pair_names, drop = FALSE], 1,
                         function(r) paste(pair_names[r], collapse = "|"))) %>%
  filter(pattern != "") %>%
  group_by(pattern) %>%
  summarise(n_peaks = n(), .groups = "drop") %>%
  arrange(desc(n_peaks))

write.csv(overlap_df, file.path(output_dir, "overlap_summary.csv"), row.names = FALSE)
message("Overlap summary 저장 완료")
print(overlap_df)

# ── UpSet plot ─────────────────────────────────────────────────
message("\nUpSet plot 생성 중...")
upset_data <- membership %>% dplyr::select(all_of(pair_names))
# ComplexUpset requires data frame with logical columns
upset_data[] <- lapply(upset_data, as.logical)

p_upset <- upset(
  upset_data,
  intersect  = pair_names,
  name       = "Comparison",
  width_ratio = 0.2,
  set_sizes  = upset_set_size(
    geom = geom_bar(fill = "#5B8DB8", width = 0.6)
  ) + ylab("Set size"),
  base_annotations = list(
    "Intersection size" = intersection_size(
      counts = TRUE,
      text   = list(size = 3)
    )
  )
) +
  labs(title = "DA Peak Overlap Across Comparisons") +
  theme(plot.title = element_text(face = "bold", hjust = 0.5))

ggsave(file.path(output_dir, "upset_plot.png"),
       p_upset, width = max(8, length(pair_names) * 1.5), height = 7, dpi = 150)
message("UpSet plot 저장 완료")

# ── Venn diagrams (subsets) ────────────────────────────────────
if (length(venn_subsets) > 0) {
  message("\nVenn diagram 생성 중...")
  for (subset in venn_subsets) {
    subset_pairs <- unlist(subset)
    if (!all(subset_pairs %in% pair_names)) {
      message(sprintf("  경고: subset에 없는 비교명 포함 (%s), 건너뜀",
                      paste(subset_pairs[!subset_pairs %in% pair_names], collapse = ", ")))
      next
    }
    # 3개 이하만 VennDiagram으로 그릴 수 있음
    n <- length(subset_pairs)
    if (n > 4) {
      message(sprintf("  경고: Venn은 최대 4-way, %d-way 건너뜀", n))
      next
    }
    sets   <- lapply(subset_pairs, function(p) sig_sets[[p]])
    labels <- gsub("_vs_", "\nvs\n", subset_pairs)
    safe_name <- gsub("[^a-zA-Z0-9_]", "_", paste(subset_pairs, collapse = "_"))
    out_venn  <- file.path(output_dir, sprintf("venn_%s.png", safe_name))

    cols <- c("#E57373", "#64B5F6", "#81C784", "#FFB74D")[seq_len(n)]
    venn.diagram(
      x          = sets,
      category.names = labels,
      filename   = out_venn,
      output     = TRUE,
      imagetype  = "png",
      height     = 1800, width = 1800, resolution = 150,
      col        = "white",
      fill       = cols,
      alpha      = 0.5,
      cex        = 1.2,
      fontface   = "bold",
      cat.cex    = 1.0,
      cat.fontface = "bold",
      margin     = 0.1,
      main       = sprintf("%d-way Venn Diagram", n),
      main.cex   = 1.3,
      main.fontface = "bold"
    )
    message(sprintf("  Venn (%d-way) 저장: %s", n, basename(out_venn)))
  }
}

# ── GO enrichment per overlap group ───────────────────────────
message("\n=== GO Enrichment per Overlap Group ===")

run_go_for_group <- function(peak_ids, group_label) {
  if (length(peak_ids) < min_peaks_go) {
    message(sprintf("    [%s] peak 수 부족 (%d < %d), 건너뜀",
                    group_label, length(peak_ids), min_peaks_go))
    return(NULL)
  }
  # peak_id → gene mapping
  if (!is.null(peak_info_df)) {
    genes <- peak_info_df %>%
      filter(peak_id %in% peak_ids, !is.na(gene_id), gene_id != "") %>%
      pull(gene_id) %>% unique()
  } else {
    message(sprintf("    [%s] peak_info 없어 GO 불가", group_label))
    return(NULL)
  }
  if (length(genes) < 5) {
    message(sprintf("    [%s] gene 수 부족 (%d), 건너뜀", group_label, length(genes)))
    return(NULL)
  }
  # Ensembl → Entrez 변환
  entrez <- tryCatch(
    bitr(genes, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org_db)$ENTREZID,
    error = function(e) character(0)
  )
  if (length(entrez) < 5) {
    message(sprintf("    [%s] Entrez 변환 후 gene 수 부족 (%d), 건너뜀",
                    group_label, length(entrez)))
    return(NULL)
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
    message(sprintf("    [%s] → 유의한 GO term 없음", group_label))
    return(NULL)
  }
  message(sprintf("    [%s] → %d GO terms", group_label, nrow(as.data.frame(res))))
  res
}

# 각 overlap 패턴별 GO
for (i in seq_len(nrow(overlap_df))) {
  pattern   <- overlap_df$pattern[i]
  n_peaks   <- overlap_df$n_peaks[i]
  peak_ids  <- membership %>%
    filter(apply(.[, pair_names, drop = FALSE], 1,
                 function(r) paste(pair_names[r], collapse = "|")) == pattern) %>%
    pull(peak_id)

  safe_pat  <- gsub("[^a-zA-Z0-9]", "_", pattern)
  safe_pat  <- substr(safe_pat, 1, 80)
  go_res    <- run_go_for_group(peak_ids, safe_pat)
  if (!is.null(go_res)) {
    out_csv <- file.path(output_dir, "go_enrichment",
                         sprintf("group_%s_%s.csv", safe_pat, go_ontology))
    write.csv(as.data.frame(go_res), out_csv, row.names = FALSE)

    apply_term_cluster_rrvgo(go_res, sprintf("group_%s", safe_pat), go_ontology,
                              file.path(output_dir, "go_enrichment"), org_db_name)
  }
}

message(sprintf("\nPeak overlap 분석 완료. 출력: %s", output_dir))
