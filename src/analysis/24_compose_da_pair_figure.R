#!/usr/bin/env Rscript
# 24_compose_da_pair_figure.R
#
# 한 프로젝트의 단일 pairwise 비교(treated vs control) 결과를 RNA-seq 쪽
# reference figure(volcano + clustered GO dot plot(UP/DOWN) + KEGG barplot(UP/DOWN)
# + GO treemap x BP/CC/MF x UP/DOWN, 총 11패널 a~k)와 동일한 구성으로 조합한다.
# 03_peak_annotation_go.R이 이미 pairwise/{pair}/ 아래 저장해 둔 source CSV만
# 재사용하고(DA/GO 재계산 없음), ggplot2 네이티브 패키지(ggrepel/treemapify)로
# 새로 그려서 패널 간 폰트/테마를 통일한다(20/21/22/23과 동일한 설계 원칙).
#
# 패널 매핑:
#   a. Volcano (final_da_results.csv, 상위 유전자 라벨은 peak_annotation_total.csv의
#      annotation 텍스트에서 gene symbol을 정규식으로 추출해 join)
#   b/c. Clustered GO dot plot BP, UP/DOWN (go_termcluster_{dir}_BP.csv — cluster별
#      대표 term(최소 p.adjust)만 표시, 크기=cluster 내 term 수, 색=Fold Enrichment)
#   d/e. KEGG barplot, UP/DOWN (kegg_enrichment_{dir}.csv)
#   f-k. GO Treemap x BP/CC/MF x UP/DOWN (go_rrvgo_{dir}_{ont}.csv, treemapify)
#
# 일부 (direction, ontology) 조합은 유의 term이 없거나(rare) term_cluster/rrvgo
# 단계가 실패해 소스 CSV가 없을 수 있다 — 이 경우 해당 패널은 "데이터 없음" 플레이스홀더로
# 대체하고 나머지 패널은 정상 출력한다(전체 스크립트가 중단되지 않음).
#
# 사용법: Rscript 24_compose_da_pair_figure.R <config_path> <pair_name> [output_dir]
#   예) Rscript 24_compose_da_pair_figure.R configs/config_2025-12-hiy-mouse-atac.yaml \
#         Acute_1D_vs_Control
#       (output_dir 생략 시 해당 pair의 pairwise 디렉토리에 저장)

suppressPackageStartupMessages({
  library(yaml)
  library(ggplot2)
  library(dplyr)
  library(patchwork)
  library(ggrepel)
  library(treemapify)
})

`%||%` <- function(x, y) if (is.null(x)) y else x

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript 24_compose_da_pair_figure.R <config_path> <pair_name> [output_dir]")
}
config_path <- args[1]
pair_name   <- args[2]
out_dir_arg <- if (length(args) >= 3) args[3] else NULL

config <- yaml::read_yaml(config_path)
project_dir <- config$output_dir
pair_dir <- file.path(project_dir, "pairwise", pair_name)
if (!dir.exists(pair_dir)) stop(sprintf("[FATAL] pair 디렉토리를 찾을 수 없음: %s", pair_dir))

padj_cutoff <- config$da_analysis$padj_cutoff   %||% 0.05
lfc_cutoff  <- config$da_analysis$log2fc_cutoff %||% 1.0
up_color    <- config$plot_aesthetics$volcano$up_color     %||% "#FF5733"
down_color  <- config$plot_aesthetics$volcano$down_color   %||% "#3375FF"
base_color  <- config$plot_aesthetics$volcano$base_color   %||% "grey"
dot_low     <- config$plot_aesthetics$dotplot$low_color    %||% "#FFC300"
dot_high    <- config$plot_aesthetics$dotplot$high_color   %||% "#C70039"
label_top_n <- 15L

out_dir <- out_dir_arg %||% pair_dir
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

message(sprintf("[24_compose_da_pair_figure] pair=%s, padj_cutoff=%s, lfc_cutoff=%s (FC>=%.2f)",
                 pair_name, padj_cutoff, lfc_cutoff, 2^lfc_cutoff))

read_csv_safe <- function(path) {
  if (!file.exists(path)) return(NULL)
  d <- tryCatch(read.csv(path, check.names = FALSE, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(d) || nrow(d) == 0) return(NULL)
  d
}

blank_panel <- function(title, msg = "no significant terms") {
  ggplot() +
    annotate("text", x = 0, y = 0, label = msg, size = 3.2, color = "grey50") +
    labs(title = title) +
    theme_void(base_size = 9) +
    theme(plot.title = element_text(size = 10, face = "plain"))
}

# ─────────────────────────────── a. Volcano ───────────────────────────────
da_df <- read_csv_safe(file.path(pair_dir, "final_da_results.csv"))
if (is.null(da_df)) stop("[FATAL] final_da_results.csv 없음")
da_df <- da_df[!is.na(da_df$padj), ]
da_df$Group <- with(da_df, ifelse(padj < padj_cutoff & log2FoldChange >  lfc_cutoff, "UP",
                             ifelse(padj < padj_cutoff & log2FoldChange < -lfc_cutoff, "DOWN", "NS")))
n_up <- sum(da_df$Group == "UP"); n_down <- sum(da_df$Group == "DOWN"); n_ns <- sum(da_df$Group == "NS")

# peak_annotation_total.csv의 annotation 텍스트(예: "Intron (ENSMUST.../Prex2, intron 1
# of 39)")에서 gene symbol만 정규식으로 추출 — 03_peak_annotation_go.R이 이미
# replace_gene_ids_with_symbols()로 Entrez ID를 symbol로 바꿔 넣어둔 텍스트를 재사용.
anno_df <- read_csv_safe(file.path(pair_dir, "peak_annotation_total.csv"))
extract_symbol <- function(annotation) {
  # regmatches(x, regexpr(...))는 매치 안 된 원소를 조용히 드롭해서 길이가 짧아지는
  # 함정이 있다(x와 길이 불일치) — vapply로 원소별 처리해 길이를 항상 보존한다.
  vapply(annotation, function(a) {
    m <- regmatches(a, regexpr("[A-Za-z0-9_.]+/[A-Za-z0-9_.\\-]+(?=[,)])", a, perl = TRUE))
    if (length(m) == 0) NA_character_ else sub(".*/", "", m)
  }, character(1), USE.NAMES = FALSE)
}
if (!is.null(anno_df) && all(c("peak_id", "annotation") %in% colnames(anno_df))) {
  anno_df$gene_symbol <- extract_symbol(anno_df$annotation)
  da_df <- dplyr::left_join(da_df, anno_df[, c("peak_id", "gene_symbol")], by = "peak_id")
} else {
  da_df$gene_symbol <- NA_character_
}
da_df$label <- ifelse(!is.na(da_df$gene_symbol) & nchar(da_df$gene_symbol) > 0, da_df$gene_symbol, da_df$peak_id)

label_df <- da_df %>%
  dplyr::filter(Group != "NS") %>%
  dplyr::group_by(Group) %>%
  dplyr::slice_min(padj, n = label_top_n, with_ties = FALSE) %>%
  dplyr::ungroup()

pair_title <- gsub("_vs_", " vs ", pair_name, fixed = TRUE)

panel_a <- ggplot(da_df, aes(x = log2FoldChange, y = -log10(pmax(padj, 1e-300)), color = Group)) +
  geom_point(size = 0.7, alpha = 0.55) +
  geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dashed", color = "grey50", linewidth = 0.3) +
  geom_hline(yintercept = -log10(padj_cutoff), linetype = "dashed", color = "grey50", linewidth = 0.3) +
  ggrepel::geom_text_repel(data = label_df, aes(label = label), size = 2.5, color = "black",
                            max.overlaps = 30, segment.size = 0.2, seed = 1) +
  scale_color_manual(values = c(UP = up_color, DOWN = down_color, NS = "grey70"),
                      breaks = c("NS", "DOWN", "UP"),
                      labels = c(sprintf("NS (%d)", n_ns), sprintf("DOWN (%d)", n_down), sprintf("UP (%d)", n_up))) +
  labs(x = "Log2 Fold Change", y = "-Log10(padj)", title = sprintf("a. %s", pair_title), color = NULL) +
  theme_bw(base_size = 10) +
  theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1),
        legend.background = element_rect(fill = alpha("white", 0.6), color = NA),
        legend.key.size = unit(0.3, "cm"), legend.text = element_text(size = 7))

# ──────────────────────── b/c. Clustered GO dot plot (BP) ────────────────────────
build_cluster_dotplot <- function(dir_label, panel_letter, top_n_clusters = 30) {
  path <- file.path(pair_dir, sprintf("go_termcluster_%s_BP.csv", tolower(dir_label)))
  d <- read_csv_safe(path)
  if (is.null(d) || !("cluster" %in% colnames(d))) {
    return(blank_panel(sprintf("%s. Clustered GO BP (%s)", panel_letter, dir_label)))
  }
  rep_rows <- d %>%
    dplyr::group_by(cluster) %>%
    dplyr::slice_min(p.adjust, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup()
  members <- d %>% dplyr::count(cluster, name = "Members")
  agg <- dplyr::left_join(rep_rows, members, by = "cluster") %>%
    dplyr::arrange(p.adjust) %>%
    dplyr::slice_head(n = top_n_clusters)
  agg$cluster_label <- sprintf("C%03d: %s", agg$cluster, agg$Description)
  agg$cluster_label <- factor(agg$cluster_label, levels = rev(agg$cluster_label))

  ggplot(agg, aes(x = -log10(p.adjust), y = cluster_label)) +
    geom_point(aes(size = Members, color = FoldEnrichment)) +
    scale_color_gradient(low = dot_low, high = dot_high, name = "Fold\nEnrichment") +
    scale_size_continuous(name = "Members", range = c(1.5, 6)) +
    labs(x = "-Log10(FDR)", y = NULL, title = sprintf("%s. Clustered GO BP (%s)", panel_letter, dir_label)) +
    theme_bw(base_size = 8) +
    theme(axis.text.y = element_text(size = 6.5), legend.key.size = unit(0.3, "cm"),
          legend.text = element_text(size = 6), legend.title = element_text(size = 7))
}
panel_b <- build_cluster_dotplot("UP", "b")
panel_c <- build_cluster_dotplot("DOWN", "c")

# ──────────────────────────── d/e. KEGG barplot ────────────────────────────
build_kegg_barplot <- function(dir_label, panel_letter, bar_color, top_n = 20) {
  path <- file.path(pair_dir, sprintf("kegg_enrichment_%s.csv", tolower(dir_label)))
  d <- read_csv_safe(path)
  if (is.null(d)) return(blank_panel(sprintf("%s. KEGG (%s-regulated)", panel_letter, dir_label)))
  d <- d %>% dplyr::arrange(p.adjust) %>% dplyr::slice_head(n = top_n)
  d$Description <- gsub(" - Mus musculus.*| - Homo sapiens.*", "", d$Description)
  d$Description <- factor(d$Description, levels = rev(d$Description))
  ggplot(d, aes(x = -log10(p.adjust), y = Description)) +
    geom_col(fill = bar_color) +
    labs(x = "-Log10(FDR)", y = NULL, title = sprintf("%s. KEGG (%s-regulated)", panel_letter, dir_label)) +
    theme_bw(base_size = 8) +
    theme(axis.text.y = element_text(size = 6.5))
}
panel_d <- build_kegg_barplot("UP", "d", up_color)
panel_e <- build_kegg_barplot("DOWN", "e", down_color)

# ──────────────────────── f-k. GO Treemap x BP/CC/MF x UP/DOWN ────────────────────────
build_treemap <- function(ont, dir_label, panel_letter) {
  path <- file.path(pair_dir, sprintf("go_rrvgo_%s_%s.csv", tolower(dir_label), ont))
  d <- read_csv_safe(path)
  if (is.null(d) || !all(c("size", "parentTerm", "term") %in% colnames(d))) {
    return(blank_panel(sprintf("%s. GO %s Treemap (%s)", panel_letter, ont, dir_label)))
  }
  d$area <- pmax(d$size, 1)
  ggplot(d, aes(area = area, fill = parentTerm, label = term, subgroup = parentTerm)) +
    treemapify::geom_treemap() +
    treemapify::geom_treemap_subgroup_border(color = "white", linewidth = 1.5) +
    treemapify::geom_treemap_subgroup_text(place = "topleft", grow = FALSE, alpha = 0.7,
                                            colour = "black", fontface = "italic", size = 8) +
    treemapify::geom_treemap_text(colour = "white", place = "center", grow = FALSE, size = 6, reflow = TRUE) +
    labs(title = sprintf("%s. GO %s Treemap (%s)", panel_letter, ont, dir_label)) +
    theme(legend.position = "none")
}
panel_f <- build_treemap("BP", "UP",   "f")
panel_g <- build_treemap("BP", "DOWN", "g")
panel_h <- build_treemap("CC", "UP",   "h")
panel_i <- build_treemap("CC", "DOWN", "i")
panel_j <- build_treemap("MF", "UP",   "j")
panel_k <- build_treemap("MF", "DOWN", "k")

# ──────────────── l. Peak genomic feature enrichment vs background ────────────────
# 03_peak_annotation_go.R이 이미 pair마다 Fisher's exact test로 계산해 둔
# peak_annotation_enrichment.csv(DA peak이 background 대비 어느 feature에 더/덜
# 몰려있는지, OddsRatio+p_adjust)를 재사용 — ATAC 논문에서 흔한 관례적 패널
# ("DA peak이 Promoter에 background보다 더 몰려있다" 류) 추가(2026-08-30).
build_enrichment_panel <- function() {
  path <- file.path(pair_dir, "peak_annotation_enrichment.csv")
  d <- read_csv_safe(path)
  if (is.null(d)) return(blank_panel("l. Peak Feature Enrichment vs Background"))
  d$log2OR <- log2(d$OddsRatio)
  d$log2OR[!is.finite(d$log2OR)] <- 0
  d$Sig <- ifelse(!is.na(d$p_adjust) & d$p_adjust < 0.05, "FDR < 0.05", "n.s.")
  d$Feature <- factor(d$Feature, levels = rev(c("Promoter", "5' UTR", "3' UTR", "Exon",
                                                 "Intron", "Downstream", "Distal Intergenic")))
  d$GeneSet <- factor(d$GeneSet, levels = intersect(c("total", "up", "down"), unique(d$GeneSet)))
  ggplot(d, aes(x = Feature, y = log2OR, fill = Sig)) +
    geom_col() +
    geom_hline(yintercept = 0, color = "grey30", linewidth = 0.3) +
    coord_flip() +
    facet_wrap(~ GeneSet, nrow = 1) +
    scale_fill_manual(values = c("FDR < 0.05" = "#E57373", "n.s." = "grey70")) +
    labs(x = NULL, y = "log2(Odds Ratio) vs background", fill = NULL,
         title = "l. Peak Feature Enrichment vs Background") +
    theme_bw(base_size = 8) +
    theme(axis.text.y = element_text(size = 6.5), strip.text = element_text(size = 7),
          legend.key.size = unit(0.3, "cm"), legend.text = element_text(size = 6.5))
}
panel_l <- build_enrichment_panel()

# ──────────────────────────────── 조합 ────────────────────────────────
row1 <- (panel_a | panel_b | panel_c | panel_d | panel_e | panel_l) +
  plot_layout(widths = c(1.4, 1, 1, 1, 1, 1.3))
row2 <- (panel_f | panel_g)
row3 <- (panel_h | panel_i)
row4 <- (panel_j | panel_k)

combined <- (row1 / row2 / row3 / row4) +
  plot_layout(heights = c(1, 1.1, 1.1, 1.1)) +
  plot_annotation(
    title = sprintf("DA Pair Summary: %s (%s)", pair_title, basename(project_dir)),
    theme = theme(plot.title = element_text(size = 13, face = "bold"))
  )

# --- 재현성 표: 패널별로 실제 읽은 파일 + 가공 내용을 기록 ---
prov_rows <- list()
add_prov <- function(panel, title, source_paths, processing) {
  status <- vapply(source_paths, function(p) if (file.exists(p)) "OK" else "MISSING (blank panel로 대체)", character(1))
  prov_rows[[length(prov_rows) + 1]] <<- data.frame(
    Panel = panel, Title = title,
    `Source File` = source_paths, Status = status, Processing = processing,
    check.names = FALSE, stringsAsFactors = FALSE
  )
}

add_prov("a", sprintf("Volcano (%s)", pair_title),
         c(file.path(pair_dir, "final_da_results.csv"), file.path(pair_dir, "peak_annotation_total.csv")),
         c(sprintf("padj<%s & log2FC 기준(|FC|>=%.2f)으로 UP/DOWN/NS 분류", padj_cutoff, 2^lfc_cutoff),
           "annotation 텍스트에서 정규식으로 gene symbol 추출해 상위 15개(UP/DOWN 각각) 라벨링(ggrepel)"))

for (dir_label in c("UP", "DOWN")) {
  add_prov(if (dir_label == "UP") "b" else "c", sprintf("Clustered GO BP (%s)", dir_label),
           file.path(pair_dir, sprintf("go_termcluster_%s_BP.csv", tolower(dir_label))),
           "cluster별 대표 term(최소 p.adjust)만 표시, size=cluster 내 term 수(Members), color=대표 term의 Fold Enrichment; cluster_id는 sprintf('C%03d', cluster)로 표기")
  add_prov(if (dir_label == "UP") "d" else "e", sprintf("KEGG (%s-regulated)", dir_label),
           file.path(pair_dir, sprintf("kegg_enrichment_%s.csv", tolower(dir_label))),
           "p.adjust 오름차순 상위 20개, Description에서 종명 접미사(' - Mus musculus'/' - Homo sapiens') 제거")
}
add_prov("l", "Peak Feature Enrichment vs Background",
         file.path(pair_dir, "peak_annotation_enrichment.csv"),
         "03_peak_annotation_go.R이 이미 계산(fisher.test, DA peak vs background peak 2x2, feature별 OddsRatio + BH p_adjust)한 결과를 재렌더링(재계산 없음)")
treemap_letters <- c(UP_BP = "f", DOWN_BP = "g", UP_CC = "h", DOWN_CC = "i", UP_MF = "j", DOWN_MF = "k")
for (ont in c("BP", "CC", "MF")) {
  for (dir_label in c("UP", "DOWN")) {
    add_prov(treemap_letters[[paste0(dir_label, "_", ont)]], sprintf("GO %s Treemap (%s)", ont, dir_label),
             file.path(pair_dir, sprintf("go_rrvgo_%s_%s.csv", tolower(dir_label), ont)),
             "rrvgo::reduceSimMatrix() 결과(03_peak_annotation_go.R이 이미 계산)를 treemapify::geom_treemap()으로 재렌더링(area=size, fill/subgroup=parentTerm)")
  }
}
prov_df <- do.call(rbind, prov_rows)
prov_csv <- file.path(out_dir, sprintf("da_pair_figure_%s_provenance.csv", pair_name))
write.csv(prov_df, prov_csv, row.names = FALSE)
message(sprintf("[24_compose_da_pair_figure] provenance table saved: %s", prov_csv))

out_png <- file.path(out_dir, sprintf("da_pair_figure_%s.png", pair_name))
ggsave(out_png, plot = combined, width = 22, height = 16, dpi = 220, bg = "white", limitsize = FALSE)
message(sprintf("[24_compose_da_pair_figure] saved: %s", out_png))

out_pdf <- file.path(out_dir, sprintf("da_pair_figure_%s.pdf", pair_name))
ggsave(out_pdf, plot = combined, width = 22, height = 16, bg = "white", limitsize = FALSE)
message(sprintf("[24_compose_da_pair_figure] saved: %s", out_pdf))

message("\n[24_compose_da_pair_figure] Done.")
