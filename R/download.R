download_geo <- function(gse, dest) {
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  GEOquery::getGEOSuppFiles(gse, baseDir = dest)
  file.path(dest, gse)
}
