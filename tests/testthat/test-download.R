# Download checks; no network: the downloader is replaced by a local copy.
source(file.path("..", "..", "R", "download.R"))

make_gz <- function(path, lines = paste("cg", 1:5000, runif(5000))) {
  con <- gzfile(path, "w"); writeLines(lines, con); close(con); path
}
copy_from <- function(src, calls = new.env()) {
  calls$n <- 0
  f <- function(url, destfile) { calls$n <- calls$n + 1; file.copy(src, destfile, overwrite = TRUE) }
  list(fun = f, calls = calls)
}

test_that("a valid gzip is accepted", {
  p <- make_gz(tempfile(fileext = ".txt.gz"))
  expect_identical(check_file(p), "")
  expect_identical(check_file(p, md5 = unname(tools::md5sum(p))), "")
})

test_that("empty and truncated gzip files are rejected", {
  empty <- tempfile(fileext = ".txt.gz"); file.create(empty)
  expect_identical(check_file(empty), "empty")
  good <- make_gz(tempfile(fileext = ".txt.gz"))
  cut <- tempfile(fileext = ".txt.gz")
  writeBin(readBin(good, "raw", file.size(good))[seq_len(file.size(good) %/% 2)], cut)
  expect_match(check_file(cut), "truncated or corrupt")
  expect_identical(check_file(good, size = file.size(good) + 1), sprintf("size %s, expected %s", file.size(good), file.size(good) + 1))
  expect_identical(check_file(good, md5 = "0123"), "MD5 mismatch")
})

test_that("an empty file with the expected name is replaced by a fresh download", {
  src <- make_gz(tempfile(fileext = ".txt.gz"))
  dest <- file.path(tempdir(), "GSE51954_Beta_values_non-normalized.txt.gz")
  unlink(dest); file.create(dest)
  d <- copy_from(src)
  expect_message(out <- safe_download("http://example.invalid/x", dest, size = NA, downloader = d$fun),
                 "empty; downloading again")
  expect_identical(out, dest)
  expect_identical(d$calls$n, 1)
  expect_identical(unname(tools::md5sum(dest)), unname(tools::md5sum(src)))
  # a valid file is reused without downloading
  expect_identical(safe_download("http://example.invalid/x", dest, size = NA, downloader = d$fun), dest)
  expect_identical(d$calls$n, 1)
})

test_that("download_geo_files rejects an empty matrix (reviewer's case)", {
  dir <- file.path(tempdir(), "geo"); unlink(dir, recursive = TRUE)
  dir.create(dir)
  file.create(file.path(dir, "GSE51954_Beta_values_non-normalized.txt.gz"))
  src <- make_gz(tempfile(fileext = ".txt.gz"))
  d <- copy_from(src)
  out <- suppressMessages(download_geo_files("GSE51954", dest = dir, checksums = character(),
                                             size = NA, downloader = d$fun))
  expect_identical(check_file(out[["beta"]]), "")
  expect_identical(d$calls$n, 1)
})

test_that("a broken download fails and never leaves a final or .part file", {
  dest <- file.path(tempdir(), "broken.txt.gz"); unlink(dest)
  bad <- tempfile(fileext = ".txt.gz"); writeBin(as.raw(c(0x1f, 0x8b, 8, 0, 1, 2)), bad)
  d <- copy_from(bad)
  expect_error(safe_download("http://example.invalid/x", dest, size = NA, downloader = d$fun), "failed the check")
  expect_false(file.exists(dest))
  expect_false(file.exists(paste0(dest, ".part")))
  # an MD5 from the manifest is enforced
  good <- make_gz(tempfile(fileext = ".txt.gz"))
  d2 <- copy_from(good)
  expect_error(safe_download("http://example.invalid/x", dest, md5 = "ffff", downloader = d2$fun), "MD5 mismatch")
  expect_false(file.exists(dest))
})

test_that("the pure-R gzip check agrees with gzip -t", {
  good <- make_gz(tempfile(fileext = ".txt.gz"))
  cut <- tempfile(fileext = ".txt.gz")
  writeBin(readBin(good, "raw", file.size(good))[seq_len(file.size(good) %/% 2)], cut)
  local_mocked <- function(path) { old <- Sys.getenv("PATH"); Sys.setenv(PATH = ""); on.exit(Sys.setenv(PATH = old)); gzip_ok(path) }
  expect_true(local_mocked(good))
  expect_false(local_mocked(cut))
})

test_that("checksum manifest parses md5sum format", {
  f <- tempfile(); writeLines(c("abc  data/raw/a.gz", "def *data/raw/b.idat", ""), f)
  expect_identical(read_checksums(f), c("data/raw/a.gz" = "abc", "data/raw/b.idat" = "def"))
  expect_identical(read_checksums(tempfile()), character())
})
