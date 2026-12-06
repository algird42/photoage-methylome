# EpiSCORE skin deconvolution ------------------------------------------------------
#
# The EpiSCORE package (Teschendorff lab, GPL-2) now needs R >= 4.4 and its
# current version no longer ships the skin reference. The skin reference
# (Zhu et al., Nat Methods 2022: 7 cell types, 151 marker promoters) and the
# 450K probe-to-gene map are taken from commit 2e8cf607 of aet21/EpiSCORE, and
# its two small functions (constAvBetaTSS, wRPC) are re-implemented below.

episcore_commit <- "2e8cf607"

download_episcore_ref <- function(dest = "data/raw/episcore") {
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  files <- c("SkinRef.rda", "probeInfo450k.rda")
  for (f in files) {
    path <- file.path(dest, f)
    if (!file.exists(path)) {
      utils::download.file(sprintf("https://raw.githubusercontent.com/aet21/EpiSCORE/%s/data/%s",
                                   episcore_commit, f), path, mode = "wb")
    }
  }
  file.path(dest, files)
}

# average beta over TSS200 probes (gene group 2), else 1st-exon probes (group 4)
avg_beta_tss <- function(beta, probe_info) {
  idx <- match(rownames(beta), probe_info$probeID)
  grp <- probe_info$GeneGroup[idx]; eid <- probe_info$EID[idx]
  per_group <- lapply(c(`4` = 4, `2` = 2), function(g) {
    sel <- which(grp == g & !is.na(eid))
    rowsum(beta[sel, , drop = FALSE], group = eid[sel]) / as.vector(table(eid[sel])[as.character(sort(unique(eid[sel])))])
  })
  ids <- unique(c(rownames(per_group[["2"]]), rownames(per_group[["4"]])))
  out <- matrix(NA_real_, length(ids), ncol(beta), dimnames = list(ids, colnames(beta)))
  for (g in c("4", "2")) out[rownames(per_group[[g]]), ] <- per_group[[g]]
  out
}

# weighted robust partial correlation (EpiSCORE::wRPC)
wrpc <- function(avb, ref, wth = 0.4, maxit = 500) {
  common <- intersect(rownames(ref), rownames(avb))
  x <- ref[common, -ncol(ref), drop = FALSE]; w <- ref[common, ncol(ref)]
  sel <- which(w > wth)
  est <- t(apply(avb[common, , drop = FALSE], 2, function(y) {
    yy <- sqrt(w[sel]) * y[sel]
    X <- diag(sqrt(w[sel])) %*% x[sel, ]
    cf <- stats::coef(MASS::rlm(yy ~ X, maxit = maxit))[-1]
    cf[cf < 0] <- 0
    cf / sum(cf)
  }))
  colnames(est) <- colnames(x)
  attr(est, "n_genes") <- length(sel)
  est
}

deconvolve_episcore <- function(beta, ref_files, out_dir = "results/deconv") {
  e <- new.env()
  for (f in ref_files) load(f, envir = e)
  avb <- avg_beta_tss(beta, e$probeInfoALL.lv)
  est <- wrpc(avb, e$mrefSkin.m)
  out <- data.frame(sentrix = rownames(est), est, check.names = FALSE)
  utils::write.csv(out, file.path(out_dir, "cell_fractions_episcore.csv"), row.names = FALSE)
  attr(out, "n_genes") <- attr(est, "n_genes")
  out
}

compare_deconv <- function(fr, es, out_dir = "results/deconv") {
  d <- merge(fr, es, by = "sentrix")
  d$Kera <- d$Kera_diff + d$Kera_undiff
  d$ES_immune <- d$Macro + d$Tcell
  pairs <- list(c("Epi", "Kera"), c("Fib", "Fib.y"), c("IC", "ES_immune"))
  names(d)[names(d) == "Fib.x"] <- "Fib"
  res <- do.call(rbind, lapply(pairs, function(pr) {
    a <- pr[1]; b <- if (pr[2] == "Fib.y") "Fib.y" else pr[2]
    do.call(rbind, lapply(c("all", "epidermis", "dermis"), function(l) {
      dd <- if (l == "all") d else d[d$tissue == l, ]
      data.frame(epidish = a, episcore = sub("\\.y$", "", b), layer = l,
                 r = round(stats::cor(dd[[a]], dd[[b]]), 3))
    }))
  }))
  utils::write.csv(res, file.path(out_dir, "epidish_vs_episcore.csv"), row.names = FALSE)
  es_cols <- c("EC", "Fib.y", "Kera_diff", "Kera_undiff", "Macro", "Mela", "Tcell")
  m <- stats::aggregate(d[es_cols], by = d[c("tissue", "age_group", "exposure")], FUN = mean)
  names(m) <- sub("\\.y$", "", names(m))
  m[-(1:3)] <- round(m[-(1:3)], 3)
  utils::write.csv(m, file.path(out_dir, "episcore_fraction_means.csv"), row.names = FALSE)
  list(agreement = res, means = m)
}
