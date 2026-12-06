# Epigenetic clocks -------------------------------------------------------------
#
# methylclock (Bioc 3.24) clock registry. Age clocks are in years; DunedinPACE
# is a pace of ageing (years per year) and epiTOC2 a mitotic-age score, so
# for those two only correlation and acceleration are reported, not MAE.
age_clocks <- c("Horvath", "skinHorvath", "Hannum", "Levine", "BLUP", "EN")
clock_names <- c(age_clocks, "DunedinPACE", "epiTOC2")

estimate_clocks <- function(beta, pheno, out_dir = "results/clocks") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  p <- pheno[match(colnames(beta), pheno$sentrix), ]
  cov <- methylclock::clockCoverage(beta, clocks = clock_names)
  utils::write.csv(cov, file.path(out_dir, "clock_cpg_coverage.csv"), row.names = FALSE)
  ages <- methylclock::DNAmAge(beta, clocks = clock_names, storage = "memory")$values
  out <- cbind(p[, c("gsm", "sentrix", "donor", "tissue", "exposure", "age_group", "age", "sex")],
               ages[match(p$sentrix, ages$id), clock_names])
  rownames(out) <- NULL
  utils::write.csv(out, file.path(out_dir, "clock_estimates.csv"), row.names = FALSE)
  out
}

# accuracy, acceleration, paired sun-exposed vs protected tests
summarise_clocks <- function(ck, out_dir = "results/clocks") {
  acc <- list(); tests <- list()
  for (cl in clock_names) for (l in levels(factor(ck$tissue))) {
    d <- ck[ck$tissue == l & !is.na(ck[[cl]]), ]
    res <- stats::residuals(stats::lm(d[[cl]] ~ d$age))
    names(res) <- rownames(d)
    ck[rownames(d), paste0(cl, "_accel")] <- res
    acc[[length(acc) + 1]] <- data.frame(
      clock = cl, layer = l, r = round(stats::cor(d[[cl]], d$age), 3),
      mae = if (cl %in% age_clocks) round(stats::median(abs(d[[cl]] - d$age)), 1) else NA)
    for (ag in c("young", "old", "all")) {
      dd <- if (ag == "all") d else d[d$age_group == ag, ]
      dd$acc <- res[rownames(dd)]
      w <- stats::reshape(dd[, c("donor", "exposure", "acc")], idvar = "donor",
                          timevar = "exposure", direction = "wide")
      w <- w[stats::complete.cases(w), ]
      if (nrow(w) < 3) next
      diff <- w$acc.exposed - w$acc.protected
      tests[[length(tests) + 1]] <- data.frame(
        clock = cl, layer = l, age_group = ag, n_pairs = nrow(w),
        mean_diff_years = round(mean(diff), 2),
        p_paired_t = signif(stats::t.test(diff)$p.value, 3))
    }
  }
  acc <- do.call(rbind, acc); tests <- do.call(rbind, tests)
  utils::write.csv(acc, file.path(out_dir, "clock_accuracy.csv"), row.names = FALSE)
  utils::write.csv(tests, file.path(out_dir, "clock_sun_acceleration_paired.csv"), row.names = FALSE)

  grDevices::png(file.path(out_dir, "clocks_vs_age.png"), width = 3200, height = 1500, res = 150)
  graphics::par(mfrow = c(2, 4))
  pal <- c(protected = "#1b7f79", exposed = "#c2571a")
  for (cl in clock_names) {
    plot(ck$age, ck[[cl]], col = pal[as.character(ck$exposure)], pch = c(16, 17)[factor(ck$tissue)],
         xlab = "chronological age", ylab = "DNAm age", main = cl,
         xlim = c(15, 95), ylim = if (cl %in% age_clocks) range(c(15, 95, ck[[cl]]), na.rm = TRUE) else range(ck[[cl]], na.rm = TRUE))
    if (cl %in% age_clocks) graphics::abline(0, 1, lty = 2, col = "grey40")
    graphics::legend("topleft", c("protected", "exposed", "dermis", "epidermis"),
                     col = c(pal, "black", "black"), pch = c(16, 16, 16, 17), bty = "n", cex = 0.8)
  }
  grDevices::dev.off()
  list(estimates = ck, accuracy = acc, paired = tests)
}
