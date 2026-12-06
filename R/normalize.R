# BMIQ normalization ------------------------------------------------------------
probe_type <- function(ids) {
  e <- new.env()
  utils::data("Manifest", package = "IlluminaHumanMethylation450kanno.ilmn12.hg19", envir = e)
  man <- as.data.frame(e$Manifest)
  type <- man[ids, "Type"]
  ifelse(type == "I", 1L, 2L)
}

normalize_bmiq <- function(beta, cores = 2, out_dir = "results/qc", plot_file = "bmiq_type_density.png") {
  design <- probe_type(rownames(beta))
  # load before forking: parallel first-time loads of HDF5Array race on a temp file
  loadNamespace("wateRmelon")
  # BMIQ fails on exact 0/1
  beta <- pmin(pmax(beta, 1e-4), 1 - 1e-4)
  cols <- parallel::mclapply(seq_len(ncol(beta)), function(j) {
    out <- utils::capture.output(res <- wateRmelon::BMIQ(beta[, j], design, plots = FALSE, pri = FALSE))
    res$nbeta
  }, mc.cores = cores)
  failed <- vapply(cols, function(x) inherits(x, "try-error") || is.null(x), logical(1))
  if (any(failed)) stop("BMIQ failed for samples: ", paste(colnames(beta)[failed], collapse = ", "))
  nbeta <- do.call(cbind, cols)
  dimnames(nbeta) <- dimnames(beta)

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  grDevices::png(file.path(out_dir, plot_file), width = 2000, height = 900, res = 150)
  graphics::par(mfrow = c(1, 2))
  for (m in list(list(beta, "raw"), list(nbeta, "BMIQ"))) {
    plot(NULL, xlim = c(0, 1), ylim = c(0, 6), xlab = "beta", ylab = "density",
         main = paste0("Probe type I vs II, ", m[[2]]))
    for (j in seq_len(ncol(beta))) {
      graphics::lines(stats::density(m[[1]][design == 1, j], from = 0, to = 1), col = grDevices::adjustcolor("#c2571a", 0.3))
      graphics::lines(stats::density(m[[1]][design == 2, j], from = 0, to = 1), col = grDevices::adjustcolor("#1b7f79", 0.3))
    }
    graphics::legend("top", c("type I", "type II"), col = c("#c2571a", "#1b7f79"), lwd = 2, bty = "n")
  }
  grDevices::dev.off()
  nbeta
}

beta_to_m <- function(beta) log2(beta / (1 - beta))

# PCA on M-values, R2 of each PC with sample variables
pca_assoc <- function(beta, pheno, n_pc = 10, out_dir = "results/qc") {
  m <- beta_to_m(beta)
  p <- pheno[match(colnames(m), pheno$sentrix), ]
  top <- order(apply(m, 1, stats::var), decreasing = TRUE)[seq_len(min(50000, nrow(m)))]
  pc <- stats::prcomp(t(m[top, ]), center = TRUE, scale. = FALSE)
  var_expl <- pc$sdev^2 / sum(pc$sdev^2)
  p$chip <- sub("_.*$", "", p$sentrix)
  vars <- c("tissue", "exposure", "age_group", "sex", "chip", "donor")
  res <- expand.grid(pc = paste0("PC", seq_len(n_pc)), variable = vars, stringsAsFactors = FALSE)
  res$r2 <- res$p <- NA_real_
  for (i in seq_len(nrow(res))) {
    y <- pc$x[, res$pc[i]]
    f <- stats::lm(y ~ factor(p[[res$variable[i]]]))
    s <- summary(f)
    res$r2[i] <- s$r.squared
    fs <- s$fstatistic
    res$p[i] <- stats::pf(fs[1], fs[2], fs[3], lower.tail = FALSE)
  }
  res$var_explained <- var_expl[match(res$pc, colnames(pc$x))]
  utils::write.csv(res, file.path(out_dir, "pca_assoc.csv"), row.names = FALSE)

  grDevices::png(file.path(out_dir, "pca.png"), width = 2400, height = 800, res = 150)
  graphics::par(mfrow = c(1, 3))
  lab <- sprintf("PC%d (%.1f%%)", 1:2, 100 * var_expl[1:2])
  pal <- c("#1b7f79", "#c2571a")
  for (v in c("tissue", "exposure", "age_group")) {
    f <- factor(p[[v]])
    plot(pc$x[, 1], pc$x[, 2], col = pal[f], pch = c(16, 17)[factor(p$tissue)],
         xlab = lab[1], ylab = lab[2], main = v)
    graphics::legend("topright", levels(f), col = pal, pch = 16, bty = "n")
  }
  grDevices::dev.off()
  res
}
