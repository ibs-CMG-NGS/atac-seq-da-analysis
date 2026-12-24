# "14200/12832/..." (enrichKEGG geneID, Entrez) → "Fn1/Col4a2/...". 매핑되지 않는 ID는 그대로 둔다.
entrez_to_symbols <- function(ids_strings, org_db) {
  ids    <- unique(unlist(strsplit(as.character(ids_strings), "/")))
  lookup <- suppressMessages(AnnotationDbi::mapIds(getExportedValue(org_db, org_db), keys = ids,
                                                   column = "SYMBOL", keytype = "ENTREZID",
                                                   multiVals = "first"))
  lookup[is.na(lookup)] <- names(lookup)[is.na(lookup)]
  vapply(strsplit(as.character(ids_strings), "/"), function(x) paste(lookup[x], collapse = "/"), character(1))
}
