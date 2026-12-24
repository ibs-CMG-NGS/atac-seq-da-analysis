# chromVAR deviation z-score의 비교군별 차등 검정 (limma).
# 순위 검정(Wilcoxon)은 3 vs 3에서 p가 0.081 아래로 내려가지 못해 유의한 TF가 나올 수 없으므로,
# motif 전체에서 분산을 빌려 오는 moderated t-test를 쓴다. 분산은 전체 그룹의 표본으로 추정한다.
suppressPackageStartupMessages(library(limma))

fit_tf_deviation <- function(z_mat, group) {
  group  <- factor(as.character(group))
  design <- model.matrix(~ 0 + group)
  colnames(design) <- paste0("g", seq_len(nlevels(group)))   # 그룹 이름의 '-' 등이 contrast에서 깨지지 않게
  list(fit = lmFit(z_mat, design), levels = levels(group))
}

# motif별 p-value. 반복이 없어 분산을 추정할 수 없으면 NA
test_tf_deviation <- function(tf_fit, compare_group, base_group) {
  contrast <- (tf_fit$levels == compare_group) - (tf_fit$levels == base_group)
  if (all(tf_fit$fit$df.residual == 0)) {
    message("    경고: 반복 표본이 없어 검정하지 않음 (p-value = NA)")
    return(rep(NA_real_, nrow(tf_fit$fit$coefficients)))
  }
  contrast <- matrix(contrast, ncol = 1, dimnames = list(colnames(tf_fit$fit$coefficients), "diff"))
  unname(eBayes(contrasts.fit(tf_fit$fit, contrast))$p.value[, 1])
}
