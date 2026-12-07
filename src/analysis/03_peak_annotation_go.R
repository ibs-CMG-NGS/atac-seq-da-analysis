#!/usr/bin/env Rscript
# 03_peak_annotation_go.R
# Peak Annotation (ChIPseeker) + GO/KEGG Enrichment (clusterProfiler)
# ATAC-seq 고유 스텝: DA peaks → 가장 가까운 유전자 → GO/KEGG
#
# Usage:
#   Rscript src/analysis/03_peak_annotation_go.R <config> <compare> <base> <output_dir>

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
  library(tibble)
  library(ChIPseeker)
  library(GenomicRanges)
  library(clusterProfiler)
  library(enrichplot)
  library(ggplot2)
})

source("src/utils/load_data.R")

`%||%` <- function(a, b) if (!is.null(a)) a else b

# annotation 문자열의 gene_id(Ensembl/Entrez) → gene_symbol 치환 (org_db 이용)
# gene_symbol이 있으면 우선 사용, 없으면 원본 gene_id 유지
replace_gene_ids_with_symbols <- function(anno_df, org_db) {
  if (!all(c("annotation", "geneId") %in% colnames(anno_df))) return(anno_df)

  gene_ids <- unique(na.omit(anno_df$geneId))
  if (length(gene_ids) == 0) return(anno_df)

  key_type <- if (any(grepl("^ENS", gene_ids))) "ENSEMBL" else "ENTREZID"

  sym_map <- tryCatch(
    mapIds(org_db, keys = gene_ids, column = "SYMBOL",
           keytype = key_type, multiVals = "first"),
    error = function(e) {
      message("  symbol 매핑 오류 (annotation 원본 유지): ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(sym_map)) return(anno_df)

  anno_df$annotation <- mapply(function(anno, gid) {
    if (is.na(anno) || is.na(gid) || gid == "") return(anno)
    sym    <- sym_map[[gid]]
    symbol <- if (!is.na(sym) && nchar(trimws(sym)) > 0) sym else gid
    gsub(gid, symbol, anno, fixed = TRUE)
  }, anno_df$annotation, anno_df$geneId,
     SIMPLIFY = TRUE, USE.NAMES = FALSE)

  anno_df
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("Usage: Rscript 03_peak_annotation_go.R <config> <compare> <base> <output_dir>")
config_file   <- args[1]
compare_group <- args[2]
base_group    <- args[3]
output_dir    <- args[4]

config <- yaml::read_yaml(config_file)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

message("\n=== Peak Annotation + GO/KEGG Enrichment ===")
message(sprintf("Comparison: %s vs %s\n", compare_group, base_group))

# ── Load database by species ───────────────────────────────────
species  <- config$species
db_cfg   <- config$databases[[species]]

org_db_name <- db_cfg$organism_db
kegg_code   <- db_cfg$kegg_code
txdb_name   <- db_cfg$txdb

message("Loading TxDb: ", txdb_name)
library(txdb_name, character.only = TRUE)
txdb <- get(txdb_name)
library(org_db_name, character.only = TRUE)
org_db <- get(org_db_name)

# ── Load DA results ────────────────────────────────────────────
padj_cutoff <- config$da_analysis$padj_cutoff   %||% 0.05
lfc_cutoff  <- config$da_analysis$log2fc_cutoff  %||% 1.0

res_df <- load_da_results(file.path(output_dir, "final_da_results.csv"))
da_sets <- classify_da_peaks(res_df, padj_cutoff, lfc_cutoff)

message(sprintf("DA peaks — total: %d, up: %d, down: %d",
                length(da_sets$total), length(da_sets$up), length(da_sets$down)))

# ── Load peak_info for Interval_XXXX → coordinate mapping ──────
peak_info_path <- config$peak_info_path %||% NULL
peak_info_df   <- NULL
if (!is.null(peak_info_path) && file.exists(peak_info_path)) {
  peak_info_df <- read.csv(peak_info_path, stringsAsFactors = FALSE)
  message(sprintf("  peak_info 로드: %d peaks (%s)", nrow(peak_info_df), peak_info_path))
} else {
  # count_matrix_path 옆에 peak_info가 있는 경우 자동 탐색
  cm_path <- config$count_matrix_path %||% ""
  candidate <- file.path(dirname(cm_path), "peak_info.csv")
  # analysis_ready 쪽에서 탐색
  dataset_dir <- file.path("data", config$dataset_name %||% "")
  candidates <- c(
    candidate,
    Sys.glob(file.path("data", "*", "peak_info.csv")),
    Sys.glob("/home/ngs/data/ygkim/2026/count_matrix/*_peak_info.csv")
  )
  for (p in candidates) {
    if (file.exists(p)) {
      peak_info_df <- read.csv(p, stringsAsFactors = FALSE)
      message(sprintf("  peak_info 자동 탐색: %d peaks (%s)", nrow(peak_info_df), p))
      break
    }
  }
}

# ── Parse peak IDs → GRanges ───────────────────────────────────
# peak_id 형식: "Interval_XXXX" (peak_info 경유) 또는 "chr:start-end"
parse_peaks_to_gr <- function(peak_ids) {
  # Interval_XXXX 형식이고 peak_info_df가 있으면 좌표 조회
  if (!is.null(peak_info_df) && any(grepl("^Interval_", peak_ids))) {
    info <- peak_info_df[peak_info_df$peak_id %in% peak_ids, , drop = FALSE]
    if (nrow(info) == 0) {
      message(sprintf("  %d개 peak ID를 peak_info에서 찾을 수 없음", length(peak_ids)))
      return(GRanges())
    }
    missing <- length(peak_ids) - nrow(info)
    if (missing > 0) message(sprintf("  %d개 peak ID를 peak_info에서 찾을 수 없어 제외됨", missing))
    chr <- info$chr
    # 첫 peak 하나만 보고 전체에 prefix를 붙이면, 정렬 순서상 scaffold가
    # 먼저 나올 때 이미 "chr"가 붙은 표준 염색체까지 "chrchr1"로 중복
    # prefix되는 버그가 있었음 — 원소별로 없는 것만 붙이도록 수정
    chr <- ifelse(grepl("^chr", chr), chr, paste0("chr", chr))
    gr <- GRanges(
      seqnames = chr,
      ranges   = IRanges(start = as.integer(info$start), end = as.integer(info$end)),
      peak_id  = info$peak_id
    )
  } else {
    # chr:start-end 형식 파싱 (fallback)
    parts <- strsplit(peak_ids, "[:-]")
    valid <- sapply(parts, length) == 3
    if (!all(valid)) {
      message(sprintf("  %d개 peak ID를 파싱할 수 없어 제외됨", sum(!valid)))
    }
    parts <- parts[valid]
    if (length(parts) == 0) return(GRanges())
    gr <- GRanges(
      seqnames = sapply(parts, `[[`, 1),
      ranges   = IRanges(
        start = as.integer(sapply(parts, `[[`, 2)),
        end   = as.integer(sapply(parts, `[[`, 3))
      ),
      peak_id  = peak_ids[valid]
    )
  }

  # 표준 염색체만 유지 (GRCh38/GRCm39 primary_assembly의 unplaced/alt scaffold
  # accession 등 TxDb seqlevels에 없는 항목은 annotatePeak()에서
  # "no sequence levels in common" 오류를 유발하므로 제외)
  keep <- as.character(seqnames(gr)) %in% GenomeInfoDb::standardChromosomes(txdb)
  if (!all(keep)) {
    message(sprintf("  표준 염색체만 유지: %d -> %d peaks (scaffold/alt %d개 제외)",
                     length(gr), sum(keep), sum(!keep)))
    gr <- gr[keep]
  }
  gr
}

# ── Peak → Gene mapping via ChIPseeker ────────────────────────
tss_dist <- config$enrichment$tss_distance %||% 10000

annotate_peaks_to_genes <- function(peak_ids, txdb, tss_dist) {
  if (length(peak_ids) == 0) return(character(0))

  gr <- tryCatch(parse_peaks_to_gr(peak_ids), error = function(e) {
    message("  peak_id 파싱 오류: ", conditionMessage(e))
    return(GRanges())
  })
  if (length(gr) == 0) return(character(0))

  anno <- suppressMessages(
    annotatePeak(gr, tssRegion = c(-tss_dist, tss_dist),
                 TxDb = txdb, verbose = FALSE)
  )
  entrez_ids <- unique(na.omit(anno@anno$geneId))
  entrez_ids
}

message("Peak annotation 수행 중...")
gene_sets_entrez <- lapply(da_sets, annotate_peaks_to_genes,
                            txdb = txdb, tss_dist = tss_dist)

for (nm in names(gene_sets_entrez)) {
  message(sprintf("  [%s] → %d genes", nm, length(gene_sets_entrez[[nm]])))
}

# ── Peak Genomic Distribution ──────────────────────────────────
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

plot_peak_distribution <- function(peak_ids, label, txdb, tss_dist, out_dir) {
  if (length(peak_ids) == 0) {
    message(sprintf("  [%s] peaks 없음 — distribution 건너뜀", label))
    return(invisible(NULL))
  }

  gr <- tryCatch(parse_peaks_to_gr(peak_ids), error = function(e) GRanges())
  if (length(gr) == 0) return(invisible(NULL))

  anno <- suppressMessages(
    annotatePeak(gr, tssRegion = c(-tss_dist, tss_dist),
                 TxDb = txdb, verbose = FALSE)
  )

  anno_df <- replace_gene_ids_with_symbols(as.data.frame(anno@anno), org_db)
  write.csv(anno_df,
            file.path(out_dir, sprintf("peak_annotation_%s.csv", label)),
            row.names = FALSE)

  feat_cat <- dplyr::case_when(
    grepl("Promoter",   anno@anno$annotation) ~ "Promoter",
    grepl("5' UTR",     anno@anno$annotation) ~ "5' UTR",
    grepl("3' UTR",     anno@anno$annotation) ~ "3' UTR",
    grepl("Exon",       anno@anno$annotation) ~ "Exon",
    grepl("Intron",     anno@anno$annotation) ~ "Intron",
    grepl("Downstream", anno@anno$annotation) ~ "Downstream",
    TRUE                                      ~ "Distal Intergenic"
  )

  dist_df <- as.data.frame(table(feat_cat)) %>%
    dplyr::rename(Feature = feat_cat, Count = Freq) %>%
    dplyr::mutate(
      Pct     = Count / sum(Count) * 100,
      Feature = factor(Feature, levels = rev(FEATURE_ORDER))
    )

  p <- ggplot(dist_df, aes(x = Feature, y = Pct, fill = Feature)) +
    geom_col(alpha = 0.9, show.legend = FALSE) +
    geom_text(aes(label = sprintf("%.1f%%\n(n=%d)", Pct, Count)),
              hjust = -0.05, size = 3) +
    coord_flip() +
    scale_fill_manual(values = FEATURE_COLORS, drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
    labs(
      title = sprintf("Genomic Distribution — %s peaks (%s vs %s)",
                      label, compare_group, base_group),
      x = NULL, y = "Peaks (%)"
    ) +
    theme_bw(base_size = 12) +
    theme(plot.title = element_text(face = "bold", size = 11))

  ggsave(file.path(out_dir, sprintf("peak_distribution_%s.png", label)),
         p, width = 7, height = 4, dpi = 150)
  message(sprintf("  [%s] distribution plot 저장 (%d peaks)", label, length(peak_ids)))
  invisible(dist_df)
}

# "background" = padj/lfc 필터 이전, 그 pair의 contrast에서 테스트된 전체
# consensus peak(그 실험에서 관찰된 열린 크로마틴 영역 전체) — total/up/down(유의
# DA peak만)과 달리 배경(baseline) 지형을 보기 위한 용도. GO enrichment는 배경
# 전체에 대해 의미가 없으므로 da_sets/gene_sets_entrez에는 섞지 않고 genomic
# distribution 계산에만 추가한다.
dist_sets <- c(da_sets, list(background = res_df$peak_id))
message(sprintf("  [background] → %d peaks (padj/lfc 필터 이전 전체 consensus peak)",
                 length(dist_sets$background)))

message("\nPeak genomic distribution 시각화 중...")
dist_tables <- list()
for (gs_name in names(dist_sets)) {
  dist_tables[[gs_name]] <- plot_peak_distribution(dist_sets[[gs_name]], gs_name, txdb, tss_dist, output_dir)
}

# ── DA vs Background Enrichment (종 내부, 카테고리별 Fisher's exact test) ──
# total/up/down 각각의 genomic feature 비율이 배경(background) 대비 특정
# 카테고리에 쏠려 있는지(enrichment/depletion) 검정. 카테고리마다 2x2
# (해당 카테고리 vs 나머지) x (DA set vs background) 표로 Fisher's exact test.
message("\nDA vs Background enrichment 검정 중 (Fisher's exact test)...")
bg_table <- dist_tables[["background"]]
if (is.null(bg_table)) {
  message("  [enrichment] background distribution 없음 — 건너뜀")
} else {
  enrichment_rows <- list()
  for (gs_name in c("total", "up", "down")) {
    da_table <- dist_tables[[gs_name]]
    if (is.null(da_table)) next
    da_n <- sum(da_table$Count)
    bg_n <- sum(bg_table$Count)
    for (feat in FEATURE_ORDER) {
      da_in <- da_table$Count[da_table$Feature == feat]
      da_in <- if (length(da_in) == 0) 0 else da_in
      bg_in <- bg_table$Count[bg_table$Feature == feat]
      bg_in <- if (length(bg_in) == 0) 0 else bg_in
      ft <- tryCatch(
        fisher.test(matrix(c(da_in, da_n - da_in, bg_in, bg_n - bg_in), nrow = 2)),
        error = function(e) NULL
      )
      if (is.null(ft)) next
      enrichment_rows[[length(enrichment_rows) + 1]] <- data.frame(
        GeneSet = gs_name, Feature = feat,
        DA_Count = da_in, DA_Pct = 100 * da_in / da_n,
        Background_Count = bg_in, Background_Pct = 100 * bg_in / bg_n,
        OddsRatio = unname(ft$estimate), p_value = ft$p.value,
        stringsAsFactors = FALSE
      )
    }
  }

  if (length(enrichment_rows) == 0) {
    message("  [enrichment] 계산 가능한 DA set 없음 — 건너뜀")
  } else {
    enrichment_df <- do.call(rbind, enrichment_rows)
    enrichment_df <- enrichment_df %>%
      group_by(GeneSet) %>%
      mutate(p_adjust = p.adjust(p_value, method = "BH")) %>%
      ungroup() %>%
      as.data.frame()
    enrichment_df$Feature <- factor(enrichment_df$Feature, levels = FEATURE_ORDER)
    enrichment_df <- enrichment_df[order(enrichment_df$GeneSet, enrichment_df$Feature), ]

    enrichment_csv <- file.path(output_dir, "peak_annotation_enrichment.csv")
    write.csv(enrichment_df, enrichment_csv, row.names = FALSE)
    message(sprintf("  [enrichment] 저장: %s (%d rows)", enrichment_csv, nrow(enrichment_df)))

    plot_df <- enrichment_df
    plot_df$log2OR <- log2(plot_df$OddsRatio)
    plot_df$log2OR[!is.finite(plot_df$log2OR)] <- 0
    plot_df$Sig <- ifelse(!is.na(plot_df$p_adjust) & plot_df$p_adjust < 0.05, "FDR < 0.05", "n.s.")
    plot_df$Feature <- factor(plot_df$Feature, levels = rev(FEATURE_ORDER))
    plot_df$GeneSet <- factor(plot_df$GeneSet, levels = c("total", "up", "down"))

    p_enrich <- ggplot(plot_df, aes(x = Feature, y = log2OR, fill = Sig)) +
      geom_col() +
      geom_hline(yintercept = 0, color = "grey30") +
      coord_flip() +
      facet_wrap(~ GeneSet) +
      scale_fill_manual(values = c("FDR < 0.05" = "#E57373", "n.s." = "grey70")) +
      labs(x = NULL, y = "log2(Odds Ratio) vs background", fill = NULL,
           title = sprintf("DA peak genomic feature enrichment vs background (%s vs %s)",
                            compare_group, base_group)) +
      theme_bw(base_size = 12)

    enrichment_png <- file.path(output_dir, "peak_annotation_enrichment.png")
    ggsave(enrichment_png, plot = p_enrich, width = 10, height = 5, bg = "white")
    message(sprintf("  [enrichment] plot 저장: %s", enrichment_png))
  }
}

# ── GO Enrichment ─────────────────────────────────────────────
gene_lists  <- config$enrichment$gene_lists  %||% c("total", "up", "down")
go_ontos    <- config$enrichment$go_ontologies %||% c("BP", "CC", "MF")
pval_cut    <- config$enrichment$pvalue_cutoff %||% 0.05
qval_cut    <- config$enrichment$qvalue_cutoff %||% 0.25
min_gs      <- config$enrichment$min_gs_size   %||% 5
max_gs      <- config$enrichment$max_gs_size   %||% 500
min_count   <- config$enrichment$min_gene_count %||% 2
plot_top_n  <- config$enrichment$plot_top_n    %||% 15

# GO term clustering(Jaccard)에서 쓰는 공용 헬퍼
parse_ratio <- function(x) {
  parts <- as.numeric(strsplit(x, "/")[[1]])
  parts[1] / parts[2]
}
compute_fold_enrichment <- function(go_df) {
  mapply(function(gr, br) parse_ratio(gr) / parse_ratio(br), go_df$GeneRatio, go_df$BgRatio)
}

tc_cfg     <- config$enrichment$term_cluster
tc_enabled <- if (is.null(tc_cfg) || is.null(tc_cfg$enabled)) TRUE else isTRUE(tc_cfg$enabled)

rrvgo_cfg     <- config$enrichment$rrvgo
rrvgo_enabled <- if (is.null(rrvgo_cfg) || is.null(rrvgo_cfg$enabled)) TRUE else isTRUE(rrvgo_cfg$enabled)

# pvalueCutoff/qvalueCutoff=1.0로 호출해 테스트된 term 전체를 CSV에 저장한다
# (term_cluster/rrvgo/cross_condition이 각자의 cutoff로 나중에 다시 필터링할 수 있도록 —
# 여기서 걸러버리면 다른 cutoff로 재실험할 때 enrichGO를 처음부터 다시 돌려야 함).
# 유의미 term만 보여줘야 하는 dotplot은 res_sig로 별도 필터링해서 그린다.
run_go <- function(entrez_ids, ont, org_db, min_gs, max_gs) {
  if (length(entrez_ids) < 5) {
    message(sprintf("    유전자 수 부족 (%d), GO 건너뜀", length(entrez_ids)))
    return(NULL)
  }
  tryCatch(
    enrichGO(gene         = entrez_ids,
             OrgDb        = org_db,
             ont          = ont,
             keyType      = "ENTREZID",
             pAdjustMethod = "BH",
             pvalueCutoff = 1.0,
             qvalueCutoff = 1.0,
             minGSSize    = min_gs,
             maxGSSize    = max_gs,
             readable     = TRUE),
    error = function(e) {
      message("    GO 오류: ", conditionMessage(e))
      NULL
    }
  )
}

message("\nGO Enrichment 실행 중...")
for (gs_name in gene_lists) {
  entrez <- gene_sets_entrez[[gs_name]]
  for (ont in go_ontos) {
    message(sprintf("  [%s / %s]", gs_name, ont))
    go_res <- run_go(entrez, ont, org_db, min_gs, max_gs)

    out_csv <- file.path(output_dir, sprintf("go_enrichment_%s_%s.csv", gs_name, ont))
    if (!is.null(go_res) && nrow(go_res@result) > 0) {
      res_filt <- go_res@result %>% filter(Count >= min_count)
      write.csv(res_filt, out_csv, row.names = FALSE)
      message(sprintf("    → %d terms 저장 (raw, cutoff 미적용)", nrow(res_filt)))

      # Dotplot: 보고용 유의미 cutoff는 여기서만 적용 (저장된 CSV에는 적용 안 함)
      res_sig <- res_filt %>% filter(p.adjust <= pval_cut, qvalue <= qval_cut)
      if (nrow(res_sig) > 0) {
        go_res_sig <- go_res
        go_res_sig@result <- res_sig
        png(file.path(output_dir, sprintf("go_dotplot_%s_%s.png", gs_name, ont)),
            width = 900, height = 600, res = 120)
        print(dotplot(go_res_sig, showCategory = plot_top_n,
                      title = sprintf("GO %s — %s peaks (%s vs %s)", ont, gs_name,
                                      compare_group, base_group)))
        dev.off()
      }

      # --- GO term clustering (Jaccard, up/down 세트에만 적용, total은 제외) ---
      # RNA-Seq_DE_GO_analysis 03_enrichment_analysis.R의 term_cluster 블록 이식.
      # FDR<fdr_cutoff & FoldEnrichment>fe_cutoff로 유의 term만 추린 뒤, term 간
      # 유전자 중복도(Jaccard)로 pairwise_termsim()+treeplot() 클러스터링한다.
      if (tc_enabled && gs_name %in% c("up", "down")) {
        fdr_cutoff        <- tc_cfg$fdr_cutoff %||% 0.05
        fe_cutoff         <- tc_cfg$fold_enrichment_cutoff %||% 2.0
        similarity_cutoff <- if (!is.null(tc_cfg) && "similarity_cutoff" %in% names(tc_cfg)) tc_cfg$similarity_cutoff else 0.7
        n_clusters        <- tc_cfg$n_clusters %||% 5
        hclust_method     <- tc_cfg$hclust_method %||% "average"
        show_top_n        <- tc_cfg$show_top_n %||% 30

        go_df_tc <- res_filt
        go_df_tc$FoldEnrichment <- compute_fold_enrichment(go_df_tc)
        sig_ids <- go_df_tc$ID[!is.na(go_df_tc$p.adjust) & go_df_tc$p.adjust < fdr_cutoff &
                                !is.na(go_df_tc$FoldEnrichment) & go_df_tc$FoldEnrichment > fe_cutoff]

        out_termcluster     <- file.path(output_dir, sprintf("go_termcluster_%s_%s.png", gs_name, ont))
        out_termcluster_csv <- file.path(output_dir, sprintf("go_termcluster_%s_%s.csv", gs_name, ont))
        min_terms_needed <- 3

        if (length(sig_ids) >= min_terms_needed) {
          go_sig <- go_res
          go_sig@result <- go_df_tc[go_df_tc$ID %in% sig_ids, ]

          clus_result <- tryCatch({
            # showCategory 기본값이 200이라 명시하지 않으면 유의 term이 200개를
            # 넘을 때 조용히 상위 200개로만 유사도 행렬을 잘라버린다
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
              clus <- stats::cutree(hc_manual, k = min(n_clusters, length(sig_ids)))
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
            message(sprintf("    [term_cluster] %d terms -> %d clusters, %d singletons",
                             length(sig_ids), effective_n, n_singletons))

            # 주의: pairwise_termsim() 결과의 @termsim 행/열 이름은 GO ID가 아니라 Description
            cluster_df <- go_df_tc[match(names(clus), go_df_tc$Description),
                                    c("ID", "Description", "GeneRatio", "BgRatio", "FoldEnrichment",
                                      "pvalue", "p.adjust", "qvalue", "Count", "geneID")]
            cluster_df$cluster <- clus[cluster_df$Description]
            cluster_df <- cluster_df[order(cluster_df$cluster, cluster_df$p.adjust), ]
            write.csv(cluster_df, out_termcluster_csv, row.names = FALSE)
            message(sprintf("    [term_cluster] → %d terms, %d clusters 저장", nrow(cluster_df), effective_n))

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
              message(sprintf("    [term_cluster] plot 저장 (%d/%d terms)", show_n, length(sig_ids)))
            }
          }
        } else {
          message(sprintf("    [term_cluster] 유의 term %d개(FDR<%.3f & FE>%.1f, 최소 %d개 필요) — 클러스터링 건너뜀, placeholder 생성",
                           length(sig_ids), fdr_cutoff, fe_cutoff, min_terms_needed))
          empty_plot <- ggplot() +
            annotate("text", x = 0.5, y = 0.5,
                    label = sprintf("Not enough significant GO terms to cluster\n(FDR<%.3f & FoldEnrichment>%.1f)\nfor %s peaks - %s\n(%d term(s) found, need >= %d)",
                                     fdr_cutoff, fe_cutoff, gs_name, ont, length(sig_ids), min_terms_needed),
                     size = 5, hjust = 0.5) +
            theme_void()
          ggsave(out_termcluster, plot = empty_plot, width = 12, height = 8, bg = "white")
        }
      }

      # --- rrvgo 의미론적(semantic) 축약 (up/down 세트에만 적용, total은 제외) ---
      # RNA-Seq_DE_GO_analysis 03_enrichment_analysis.R의 rrvgo 블록 이식. term_cluster와
      # 별개의 cutoff로 유의 term을 추린 뒤 GO DAG 의미 거리 기반 축약(parentTerm)을 계산한다.
      # rrvgo는 GO ID만 사용하므로 symbol 변환 이슈(§2)는 해당 없음.
      if (rrvgo_enabled && gs_name %in% c("up", "down")) {
        suppressPackageStartupMessages(library(rrvgo))

        rrvgo_fdr       <- rrvgo_cfg$fdr_cutoff %||% 0.05
        rrvgo_fe        <- rrvgo_cfg$fold_enrichment_cutoff %||% 2.0
        rrvgo_method    <- rrvgo_cfg$method %||% "Rel"
        rrvgo_threshold <- rrvgo_cfg$threshold %||% 0.7
        rrvgo_score_by  <- rrvgo_cfg$score_by %||% "fdr"   # "fdr" | "count"

        go_df_rr <- res_filt
        go_df_rr$FoldEnrichment <- compute_fold_enrichment(go_df_rr)
        rr_sig_ids <- go_df_rr$ID[!is.na(go_df_rr$p.adjust) & go_df_rr$p.adjust < rrvgo_fdr &
                                   !is.na(go_df_rr$FoldEnrichment) & go_df_rr$FoldEnrichment > rrvgo_fe]

        out_rrvgo_csv     <- file.path(output_dir, sprintf("go_rrvgo_%s_%s.csv", gs_name, ont))
        out_rrvgo_treemap <- file.path(output_dir, sprintf("go_rrvgo_treemap_%s_%s.png", gs_name, ont))
        out_rrvgo_scatter <- file.path(output_dir, sprintf("go_rrvgo_scatter_%s_%s.png", gs_name, ont))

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
            message(sprintf("    [rrvgo] %d terms -> %d parent groups (threshold=%.2f) 저장",
                             length(rr_sig_ids), length(unique(reducedTerms$parent)), rrvgo_threshold))

            sp <- tryCatch(scatterPlot(rr_result$simMatrix, reducedTerms), error = function(e) {
              message("    [rrvgo] scatterPlot 실패: ", conditionMessage(e))
              NULL
            })
            if (!is.null(sp)) {
              ggsave(out_rrvgo_scatter, plot = sp, width = 10, height = 8, bg = "white")
            }

            tm_ok <- tryCatch({
              png(out_rrvgo_treemap, width = 12, height = 8, units = "in", res = 300, bg = "white")
              treemapPlot(reducedTerms)
              dev.off()
              TRUE
            }, error = function(e) {
              message("    [rrvgo] treemapPlot 실패: ", conditionMessage(e))
              if (dev.cur() > 1) dev.off()
              FALSE
            })
            if (isTRUE(tm_ok)) message("    [rrvgo] treemap/scatter plot 저장")
          }
        } else {
          message(sprintf("    [rrvgo] 유의 term %d개(FDR<%.3f & FE>%.1f, 최소 2개 필요) — 축약 건너뜀",
                           length(rr_sig_ids), rrvgo_fdr, rrvgo_fe))
        }
      }
    } else {
      # 결과 없어도 빈 CSV 생성 (Snakemake output 요구사항 충족)
      write.csv(data.frame(), out_csv, row.names = FALSE)
      message("    → 결과 없음 (빈 파일 생성)")
    }
  }
}

# ── KEGG Enrichment ───────────────────────────────────────────
message("\nKEGG Enrichment 실행 중...")
for (gs_name in gene_lists) {
  entrez <- gene_sets_entrez[[gs_name]]
  message(sprintf("  [%s / KEGG]", gs_name))

  kegg_res <- tryCatch(
    enrichKEGG(gene         = entrez,
               organism     = kegg_code,
               pAdjustMethod = "BH",
               pvalueCutoff = 1.0,
               qvalueCutoff = 1.0,
               minGSSize    = min_gs,
               maxGSSize    = max_gs),
    error = function(e) {
      message("    KEGG 오류: ", conditionMessage(e))
      NULL
    }
  )

  out_csv <- file.path(output_dir, sprintf("kegg_enrichment_%s.csv", gs_name))
  if (!is.null(kegg_res) && nrow(kegg_res@result) > 0) {
    res_filt <- kegg_res@result %>% filter(Count >= min_count)
    write.csv(res_filt, out_csv, row.names = FALSE)
    message(sprintf("    → %d pathways 저장 (raw, cutoff 미적용)", nrow(res_filt)))

    res_sig <- res_filt %>% filter(p.adjust <= pval_cut, qvalue <= qval_cut)
    if (nrow(res_sig) > 0) {
      kegg_res_sig <- kegg_res
      kegg_res_sig@result <- res_sig
      png(file.path(output_dir, sprintf("kegg_dotplot_%s.png", gs_name)),
          width = 900, height = 600, res = 120)
      print(dotplot(kegg_res_sig, showCategory = plot_top_n,
                    title = sprintf("KEGG — %s peaks (%s vs %s)", gs_name,
                                    compare_group, base_group)))
      dev.off()
    }
  } else {
    # 결과 없어도 빈 CSV 생성 (Snakemake output 요구사항 충족)
    write.csv(data.frame(), out_csv, row.names = FALSE)
    message("    → 결과 없음 (빈 파일 생성)")
  }
}

message("\nPeak annotation + GO/KEGG 완료. 출력: ", output_dir)
