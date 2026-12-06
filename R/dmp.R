# Differential methylation per probe (limma on M-values) ----------------------
#
# Per skin layer: ~ 0 + group + sex, group = age_group x exposure; donor as a
# random effect via duplicateCorrelation (protected/exposed come from the same
# donor). Samples with no donor get their own id.
dmp_contrasts <- c(
  age_in_protected     = "old_protected - young_protected",
  sun_in_young         = "young_exposed - young_protected",
  sun_in_old           = "old_exposed - old_protected",
  interaction          = "(old_exposed - old_protected) - (young_exposed - young_protected)",
  oldexp_vs_youngprot  = "old_exposed - young_protected"
)

# covars: optional data.frame of extra covariates, rownames = sentrix IDs
fit_dmp_layer <- function(beta, pheno, layer, covars = NULL) {
  p <- pheno[match(colnames(beta), pheno$sentrix), ]
  keep <- p$tissue == layer
  beta <- beta[, keep, drop = FALSE]
  p <- p[keep, ]
  m <- beta_to_m(beta)
  group <- factor(paste(p$age_group, p$exposure, sep = "_"),
                  levels = c("young_protected", "young_exposed", "old_protected", "old_exposed"))
  form <- ~ 0 + group + sex
  if (!is.null(covars)) {
    cv <- covars[p$sentrix, , drop = FALSE]
    p <- cbind(p, cv)
    form <- stats::update(form, stats::as.formula(paste("~ . +", paste(colnames(cv), collapse = " + "))))
  }
  design <- stats::model.matrix(form, data = p)
  colnames(design) <- sub("^group", "", colnames(design))
  donor <- ifelse(is.na(p$donor), p$gsm, p$donor)
  dc <- limma::duplicateCorrelation(m, design, block = donor)
  fit <- limma::lmFit(m, design, block = donor, correlation = dc$consensus.correlation)
  cm <- limma::makeContrasts(contrasts = dmp_contrasts, levels = design)
  colnames(cm) <- names(dmp_contrasts)
  fit2 <- limma::eBayes(limma::contrasts.fit(fit, cm))

  # delta beta = difference of group mean betas, same contrast weights
  gm <- sapply(levels(group), function(g) rowMeans(beta[, group == g, drop = FALSE]))
  delta <- gm %*% cm[levels(group), , drop = FALSE]

  tabs <- lapply(names(dmp_contrasts), function(cn) {
    tt <- limma::topTable(fit2, coef = cn, number = Inf, sort.by = "none")
    data.frame(probe = rownames(tt), logFC_M = tt$logFC, delta_beta = delta[rownames(tt), cn],
               AveM = tt$AveExpr, t = tt$t, P.Value = tt$P.Value, adj.P.Val = tt$adj.P.Val)
  })
  names(tabs) <- names(dmp_contrasts)
  list(layer = layer, tables = tabs, donor_cor = dc$consensus.correlation,
       n = table(group))
}

fit_dmp <- function(beta, pheno, cfg_dmp, covars = NULL) {
  lapply(c(epidermis = "epidermis", dermis = "dermis"),
         function(l) fit_dmp_layer(beta, pheno, l, covars = covars))
}

# Compare a refit (extra covariates) with the main fit
compare_dmp <- function(main, alt, cfg_dmp, label, out_file) {
  rows <- list()
  for (l in names(main)) for (cn in names(main[[l]]$tables)) {
    a <- main[[l]]$tables[[cn]]; b <- alt[[l]]$tables[[cn]]
    stopifnot(identical(a$probe, b$probe))
    sa <- a$adj.P.Val < cfg_dmp$fdr & abs(a$delta_beta) > cfg_dmp$delta_beta
    sb <- b$adj.P.Val < cfg_dmp$fdr & abs(b$delta_beta) > cfg_dmp$delta_beta
    rows[[length(rows) + 1]] <- data.frame(
      model = label, layer = l, contrast = cn, n_main = sum(sa), n_alt = sum(sb),
      pct_retained = if (any(sa)) round(100 * mean(sb[sa]), 1) else NA,
      cor_logFC = round(stats::cor(a$logFC_M, b$logFC_M), 3))
  }
  out <- do.call(rbind, rows)
  dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(out, out_file, row.names = FALSE)
  out
}

# Summary, tables and volcano plots
report_dmp <- function(dmp, cfg_dmp, out_dir = "results/dmp", full_dir = "data/processed/dmp") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(full_dir, recursive = TRUE, showWarnings = FALSE)
  fdr <- cfg_dmp$fdr; dbt <- cfg_dmp$delta_beta
  rows <- list()
  for (l in names(dmp)) {
    grDevices::png(file.path(out_dir, sprintf("volcano_%s.png", l)), width = 3000, height = 650, res = 150)
    graphics::par(mfrow = c(1, length(dmp[[l]]$tables)), mar = c(4, 4, 3, 1))
    for (cn in names(dmp[[l]]$tables)) {
      tt <- dmp[[l]]$tables[[cn]]
      sig <- tt$adj.P.Val < fdr & abs(tt$delta_beta) > dbt
      rows[[length(rows) + 1]] <- data.frame(
        layer = l, contrast = cn, n_tested = nrow(tt),
        n_fdr = sum(tt$adj.P.Val < fdr), n_dmp = sum(sig),
        n_hypo = sum(sig & tt$delta_beta < 0), n_hyper = sum(sig & tt$delta_beta > 0),
        pct_hypo = if (any(sig)) round(100 * mean(tt$delta_beta[sig] < 0), 1) else NA,
        donor_cor = round(dmp[[l]]$donor_cor, 3))
      data.table::fwrite(tt, file.path(full_dir, sprintf("dmp_%s_%s.csv.gz", l, cn)))
      data.table::fwrite(tt[tt$adj.P.Val < 0.1, ], file.path(out_dir, sprintf("dmp_%s_%s_fdr0.1.csv.gz", l, cn)))
      col <- ifelse(sig, ifelse(tt$delta_beta < 0, "#1f5fa8", "#c2571a"), "grey75")
      o <- order(sig)
      plot(tt$delta_beta[o], -log10(tt$P.Value[o]), pch = 16, cex = 0.25, col = col[o],
           xlab = "delta beta", ylab = "-log10 p", main = sprintf("%s: %s\n%d DMP", l, cn, sum(sig)),
           xlim = c(-0.4, 0.4))
      graphics::abline(v = c(-dbt, dbt), lty = 2, col = "grey40")
    }
    grDevices::dev.off()
  }
  summ <- do.call(rbind, rows)
  utils::write.csv(summ, file.path(out_dir, "dmp_summary.csv"), row.names = FALSE)
  summ
}
