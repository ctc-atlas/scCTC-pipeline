`%||%` <- if (!exists("%||%", mode = "function")) {
  function(x, y) if (is.null(x) || (length(x) == 1 && is.na(x))) y else x
} else {
  get("%||%")
}

cnv_noisy_gene_patterns <- function(extra_patterns = character()) {
  unique(c(
    "^IGH",
    "^IGK",
    "^IGL",
    "^JCHAIN",
    "^TR[ABDG][VJC]",
    "^HLA-",
    "^S100A",
    "^RP[SL]",
    "^MT-",
    extra_patterns
  ))
}

cnv_noisy_gene_pattern <- function(extra_patterns = character()) {
  paste(cnv_noisy_gene_patterns(extra_patterns), collapse = "|")
}

cnv_noisy_genes <- function(genes, extra_patterns = character()) {
  grep(cnv_noisy_gene_pattern(extra_patterns), genes, value = TRUE)
}

mask_cnv_noisy_genes <- function(mat, extra_patterns = character(),
                                 label = "CNV input", logger = NULL) {
  genes <- cnv_noisy_genes(rownames(mat), extra_patterns = extra_patterns)
  if (length(genes) > 0) {
    mat[genes, ] <- 0
  }
  msg <- sprintf(
    "%s: masked %d noisy genes before CNV modeling (%s)",
    label,
    length(genes),
    cnv_noisy_gene_pattern(extra_patterns)
  )
  if (!is.null(logger) && !is.null(logger$info)) {
    logger$info(msg)
  } else {
    message(msg)
  }
  mat
}

mask_and_renormalize_cnv_lambdas_ref <- function(lambdas_ref,
                                                 extra_patterns = character(),
                                                 label = "Numbat lambdas_ref",
                                                 logger = NULL) {
  genes <- cnv_noisy_genes(rownames(lambdas_ref), extra_patterns = extra_patterns)
  if (length(genes) > 0) {
    lambdas_ref[genes, ] <- 0
    col_totals <- colSums(lambdas_ref, na.rm = TRUE)
    valid_cols <- !is.na(col_totals) & col_totals > 0
    lambdas_ref[, valid_cols] <- sweep(
      lambdas_ref[, valid_cols, drop = FALSE],
      2,
      col_totals[valid_cols],
      "/"
    )
  }
  msg <- sprintf(
    "%s: masked %d noisy genes and renormalized reference columns",
    label,
    length(genes)
  )
  if (!is.null(logger) && !is.null(logger$info)) {
    logger$info(msg)
  } else {
    message(msg)
  }
  lambdas_ref
}
