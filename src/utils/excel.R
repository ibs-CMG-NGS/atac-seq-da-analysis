# 비교 조합 이름 → Excel 시트 이름 (31자 제한, 중복 불가).
# "6H_vs_CONTROL_1D_vs_CONTROL"처럼 대조군이 하나뿐이면 "_vs_CONTROL"을 떼어 "6H_1D"로 줄이고,
# 그래도 잘라서 같아지는 이름에는 ~2, ~3을 붙인다.
group_sheet_name <- function(label, suffix, pairs, used) {
  bases <- unique(vapply(pairs, function(p) as.character(p[[2]]), character(1)))
  if (length(bases) == 1) label <- gsub(paste0("_vs_", bases), "", label, fixed = TRUE)
  full <- paste0(label, "_", suffix)
  name <- substr(full, 1, 31)
  k <- 1
  while (tolower(name) %in% tolower(used)) {
    k <- k + 1
    name <- paste0(substr(full, 1, 31 - nchar(k) - 1), "~", k)
  }
  name
}
