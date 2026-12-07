# Shared helpers for the report. English pages live in reports/, Russian ones in
# reports/ru/; everything is read from <repo>/results.
root <- if (file.exists("_quarto.yml")) "." else ".."
ru <- root == ".."
res <- function(...) file.path(root, "..", "results", ...)
read_res <- function(...) {
  p <- res(...)
  if (!file.exists(p)) return(NULL)
  if (grepl("\\.gz$", p)) data.table::fread(p, data.frame = TRUE) else utils::read.csv(p, check.names = FALSE)
}
# figures live in results/; copy them to reports/figs so the site is self-contained
fig <- function(...) {
  src <- res(...)
  dir.create(file.path(root, "figs"), showWarnings = FALSE)
  dst <- file.path(root, "figs", gsub("/", "_", file.path(...)))
  if (file.exists(src)) file.copy(src, dst, overwrite = TRUE)
  knitr::include_graphics(dst)
}
tab <- function(x, ...) {
  if (is.null(x)) cat(if (ru) "_Результаты ещё не посчитаны._" else "_Results not computed yet._")
  else knitr::kable(x, ...)
}
fmt <- function(x, d = 0) format(round(x, d), big.mark = if (ru) " " else ",", nsmall = d)
