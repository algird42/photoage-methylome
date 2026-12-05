# Read the GEO beta matrix -------------------------------------------------
#
# Returns list(beta = probes x samples matrix, detp = matrix or NULL).
# Columns are Sentrix IDs (e.g. 7512560015_R01C01); detection p-value columns,
# if GEO provides them, are detected by name and kept separately.
read_beta_matrix <- function(path) {
  dt <- data.table::fread(path, data.table = FALSE, showProgress = FALSE)
  ids <- dt[[1]]
  dt <- dt[, -1, drop = FALSE]
  is_p <- grepl("detection|pval|p\\.?value", names(dt), ignore.case = TRUE)
  to_mat <- function(x) {
    m <- as.matrix(x)
    storage.mode(m) <- "double"
    rownames(m) <- ids
    m
  }
  beta <- to_mat(dt[, !is_p, drop = FALSE])
  detp <- if (any(is_p)) to_mat(dt[, is_p, drop = FALSE]) else NULL
  if (!is.null(detp)) colnames(detp) <- colnames(beta)
  list(beta = beta, detp = detp)
}
