# Cell-type deconvolution ---------------------------------------------------------
deconvolve <- function(beta, pheno, out_dir = "results/deconv") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  e <- new.env()
  utils::data("centEpiFibIC.m", "centBloodSub.m", package = "EpiDISH", envir = e)
  f1 <- EpiDISH::epidish(beta, ref.m = e$centEpiFibIC.m, method = "RPC")$estF
  h <- EpiDISH::hepidish(beta, ref1.m = e$centEpiFibIC.m, ref2.m = e$centBloodSub.m,
                         h.CT.idx = 3, method = "RPC")
  colnames(h) <- paste0("h_", colnames(h))
  fr <- data.frame(sentrix = rownames(f1), f1, h, check.names = FALSE)

  p <- pheno[match(fr$sentrix, pheno$sentrix), c("gsm", "sentrix", "donor", "tissue", "exposure", "age_group", "age", "sex")]
  out <- cbind(p, fr[, -1])
  utils::write.csv(out, file.path(out_dir, "cell_fractions.csv"), row.names = FALSE)
  out
}

# EpiSCORE was checked and skipped: the current GitHub version needs R >= 4.4
# and ships no skin reference (Bladder, Brain, Breast, Colon, Eso, Heart,
# Kidney, Liver, Lung, OE, Pancreas only).

summarise_deconv <- function(fr, out_dir = "results/deconv") {
  num <- names(fr)[vapply(fr, is.numeric, logical(1)) & !names(fr) %in% "age"]
  grp <- stats::aggregate(fr[num], by = fr[c("tissue", "age_group", "exposure")], FUN = mean)
  grp[num] <- round(grp[num], 3)
  utils::write.csv(grp, file.path(out_dir, "fraction_means.csv"), row.names = FALSE)

  tests <- list()
  for (l in levels(factor(fr$tissue))) for (ct in c("Epi", "Fib", "IC")) {
    d <- fr[fr$tissue == l, ]
    w <- stats::reshape(d[, c("donor", "exposure", ct)], idvar = "donor", timevar = "exposure", direction = "wide")
    w <- w[stats::complete.cases(w), ]
    dsun <- w[[paste0(ct, ".exposed")]] - w[[paste0(ct, ".protected")]]
    pr <- d[d$exposure == "protected", ]
    tests[[length(tests) + 1]] <- data.frame(
      layer = l, cell = ct,
      sun_mean_diff = round(mean(dsun), 4), sun_p_wilcox_paired = signif(stats::wilcox.test(dsun)$p.value, 3),
      age_mean_diff_protected = round(mean(pr[[ct]][pr$age_group == "old"]) - mean(pr[[ct]][pr$age_group == "young"]), 4),
      age_p_wilcox = signif(stats::wilcox.test(pr[[ct]] ~ pr$age_group)$p.value, 3))
  }
  tests <- do.call(rbind, tests)
  utils::write.csv(tests, file.path(out_dir, "fraction_tests.csv"), row.names = FALSE)

  grDevices::png(file.path(out_dir, "fractions.png"), width = 2400, height = 900, res = 150)
  graphics::par(mfrow = c(1, 3), mar = c(9, 4, 3, 1))
  g <- interaction(fr$tissue, fr$age_group, fr$exposure, sep = " ", lex.order = TRUE)
  for (ct in c("Epi", "Fib", "IC")) {
    graphics::boxplot(fr[[ct]] ~ g, las = 2, xlab = "", ylab = "fraction", main = paste("EpiDISH:", ct),
                      col = rep(c("#9fd3cf", "#f2b48f"), 4))
  }
  grDevices::dev.off()
  list(means = grp, tests = tests)
}

# cell-type specific DMCs, epidermis old sun-exposed vs young sun-protected
run_celldmc <- function(beta, pheno, fr, cores = 2, out_dir = "results/deconv") {
  p <- pheno[match(colnames(beta), pheno$sentrix), ]
  keep <- p$tissue == "epidermis" &
    ((p$age_group == "old" & p$exposure == "exposed") | (p$age_group == "young" & p$exposure == "protected"))
  p <- p[keep, ]
  frac <- as.matrix(fr[match(p$sentrix, fr$sentrix), c("Epi", "Fib", "IC")])
  rownames(frac) <- p$sentrix
  pv <- as.integer(p$age_group == "old")
  cov <- stats::model.matrix(~ sex, data = p)
  res <- EpiDISH::CellDMC(beta[, keep], pv, frac, adjPMethod = "fdr", adjPThresh = 0.05,
                          cov.mod = cov, mc.cores = cores)
  dmct <- res$dmct
  counts <- data.frame(cell = c("Epi", "Fib", "IC"),
                       n_hypo = colSums(dmct[, c("Epi", "Fib", "IC")] == -1),
                       n_hyper = colSums(dmct[, c("Epi", "Fib", "IC")] == 1))
  counts$n_any <- counts$n_hypo + counts$n_hyper
  counts <- rbind(counts, data.frame(cell = "any (DMC flag)", n_hypo = NA, n_hyper = NA, n_any = sum(dmct[, "DMC"] == 1)))
  utils::write.csv(counts, file.path(out_dir, "celldmc_epidermis_oldexp_vs_youngprot.csv"), row.names = FALSE)
  counts
}

# fractions as covariates (drop IC: fractions sum to 1)
fraction_covars <- function(fr) {
  cv <- fr[, c("Epi", "Fib")]
  rownames(cv) <- fr$sentrix
  cv
}

# DMRs from the main model that have no overlapping DMR after adjustment
lost_dmrs <- function(main, adj, out_file) {
  rows <- list()
  for (k in names(main)) {
    a <- main[[k]]; b <- adj[[k]]
    if (is.null(a)) next
    ga <- GenomicRanges::makeGRangesFromDataFrame(a, keep.extra.columns = TRUE)
    kept <- if (is.null(b)) rep(FALSE, length(ga)) else
      IRanges::overlapsAny(ga, GenomicRanges::makeGRangesFromDataFrame(b))
    lc <- strsplit(k, "__")[[1]]
    rows[[k]] <- data.frame(layer = lc[1], contrast = lc[2], a[!kept, c("seqnames", "start", "end", "width", "no.cpgs", "meandiff", "min_smoothed_fdr", "overlapping.genes")])
    attr(rows[[k]], "pct") <- 100 * mean(kept)
  }
  pct <- data.frame(key = names(rows), pct_retained = round(sapply(rows, attr, "pct"), 1))
  lost <- do.call(rbind, rows)
  data.table::fwrite(lost, out_file)
  utils::write.csv(pct, sub("\\.csv\\.gz$", "_retained.csv", out_file), row.names = FALSE)
  list(lost = lost, pct = pct)
}
