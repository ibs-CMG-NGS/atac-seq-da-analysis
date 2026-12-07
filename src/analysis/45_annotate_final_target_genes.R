#!/usr/bin/env Rscript
# 45_annotate_final_target_genes.R
#
# 44번 최종 tier 테이블(322개 유전자)에 gene_full_name(공식 전체 명칭)과
# short_description(요약 기능 설명)을 추가한다. 둘 다 org.Hs.eg.db/GO.db(오프라인,
# 이미 이 파이프라인이 GO enrichment에 쓰던 DB)에서만 가져온다 — 인터넷 조회(NCBI
# summary 등) 없이 재현 가능하게 유지.
#   gene_full_name    : org.Hs.eg.db GENENAME (공식 전체 명칭)
#   short_description : 그 유전자의 GO Biological Process 주석 중 실험적 근거
#                        (EXP/IDA/IPI/IMP/IGI/IEP/TAS) 우선으로 최대 3개 term을
#                        세미콜론으로 join (전산 추론 IEA만 있으면 그걸로 대체)
#                        — 이 study의 enrichment 결과가 아니라 그 유전자 자체의
#                        일반적으로 알려진 기능(전역 GO 주석)이라는 점에 주의.
#
# 사용법: Rscript 45_annotate_final_target_genes.R <cross_dataset_config.yaml>

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
  library(org.Hs.eg.db)
  library(GO.db)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("Usage: Rscript 45_annotate_final_target_genes.R <cross_dataset_config.yaml>")
cross_cfg <- yaml::read_yaml(args[1])
output_dir <- cross_cfg$output_dir %||% stop("[FATAL] output_dir not set.")

in_csv <- file.path(output_dir, "final_target_gene_table_tiered.csv")
tbl <- read.csv(in_csv, check.names = FALSE, stringsAsFactors = FALSE)
message(sprintf("[45] 입력: %d개 후보", nrow(tbl)))

symbols <- unique(tbl$human_symbol)

# ── gene_full_name ──
message("[45] GENENAME 조회 중...")
name_map <- AnnotationDbi::select(org.Hs.eg.db, keys = symbols, keytype = "SYMBOL", columns = "GENENAME")
name_map <- name_map[!duplicated(name_map$SYMBOL), ]
full_name_lookup <- setNames(name_map$GENENAME, name_map$SYMBOL)

# ── short_description (GO BP, 실험적 근거 우선) ──
message("[45] GO BP 주석 조회 중 (시간이 다소 걸릴 수 있음)...")
go_map <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = symbols, keytype = "SYMBOL",
                                                   columns = c("GO", "EVIDENCE", "ONTOLOGY")))
go_map <- go_map[!is.na(go_map$GO) & go_map$ONTOLOGY == "BP", ]

EXP_CODES <- c("EXP", "IDA", "IPI", "IMP", "IGI", "IEP", "TAS")
go_ids <- unique(go_map$GO)
term_map <- AnnotationDbi::select(GO.db, keys = go_ids, keytype = "GOID", columns = "TERM")
term_lookup <- setNames(term_map$TERM, term_map$GOID)

desc_lookup <- sapply(symbols, function(sym) {
  sub_go <- go_map[go_map$SYMBOL == sym, ]
  if (nrow(sub_go) == 0) return(NA_character_)
  exp_go <- unique(sub_go$GO[sub_go$EVIDENCE %in% EXP_CODES])
  use_go <- if (length(exp_go) > 0) exp_go else unique(sub_go$GO)
  terms <- unname(term_lookup[use_go])
  terms <- terms[!is.na(terms)]
  if (length(terms) == 0) return(NA_character_)
  paste(utils::head(terms, 3), collapse = "; ")
})

tbl$gene_full_name <- full_name_lookup[tbl$human_symbol]
tbl$short_description <- desc_lookup[tbl$human_symbol]

n_named <- sum(!is.na(tbl$gene_full_name))
n_desc <- sum(!is.na(tbl$short_description))
message(sprintf("[45] gene_full_name 확보: %d/%d, short_description 확보: %d/%d",
                 n_named, nrow(tbl), n_desc, nrow(tbl)))

out_csv <- file.path(output_dir, "final_target_gene_table_annotated.csv")
write.csv(tbl, out_csv, row.names = FALSE)
message(sprintf("\n[45] 주석 추가된 최종 테이블 저장: %s", out_csv))

message("\n[45] Top-tier(Tier1) 미리보기:")
print(tbl[tbl$tier == 1, c("human_symbol", "gene_full_name", "short_description")])

prov_df <- data.frame(
  Item = c("gene_full_name", "short_description"),
  `Source File` = c("org.Hs.eg.db::GENENAME", "org.Hs.eg.db::GO + GO.db::TERM"),
  Processing = c(
    "SYMBOL -> GENENAME 직접 조회(공식 전체 명칭)",
    "SYMBOL -> GO(ONTOLOGY=BP) 조회, EVIDENCE가 실험적 근거(EXP/IDA/IPI/IMP/IGI/IEP/TAS)인 것 우선, 없으면 전체 중 최대 3개 term, GO.db로 term 이름 변환 후 세미콜론 join. 이 study의 enrichment 결과가 아니라 유전자 자체의 전역 GO 주석."
  ),
  check.names = FALSE, stringsAsFactors = FALSE
)
write.csv(prov_df, file.path(output_dir, "final_target_gene_table_annotated_provenance.csv"), row.names = FALSE)

message("\n[45_annotate_final_target_genes] Done.")
