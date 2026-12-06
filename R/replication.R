# Replication cohorts ----------------------------------------------------------------
#
# E-MTAB-4385 (Bormann et al. 2016): 108 female epidermis samples, outer forearm
#   (sun-exposed), 450K IDATs. Sampling method (punch vs suction blister) is not
#   annotated per sample; the two array batches (chip ID prefix) are used as a proxy.
# GSE90124 (TwinsUK): 322 female whole-skin samples, peri-umbilical (sun-protected),
#   non-normalized beta matrix, twins -> twin pair as a random effect.
#
# Both are normalized like GSE51954 (filter_probes + BMIQ), so effect sizes are
# comparable: E-MTAB-4385 starts from Noob-corrected betas.

# ---- E-MTAB-4385 -------------------------------------------------------------------
pheno_emtab <- function(sdrf_path) {
  s <- utils::read.delim(sdrf_path, check.names = FALSE)
  s <- s[grepl("_Grn$", s[["Assay Name"]]), ]
  data.frame(sample = s[["Source Name"]], sentrix = sub("_Grn$", "", s[["Assay Name"]]),
             age = as.numeric(s[["Characteristics[age]"]]), sex = s[["Characteristics[sex]"]],
             batch = factor(substr(s[["Assay Name"]], 1, 5)), stringsAsFactors = FALSE)
}

read_emtab <- function(idat_dir, pheno, cfg_qc, out_dir = "results/replication", chunk_size = 20) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  # one IDAT is truncated at the source (10006823042_R03C01_Grn.idat, 4 KB): drop such samples
  sz <- sapply(pheno$sentrix, function(x) min(file.size(file.path(idat_dir, paste0(x, c("_Grn.idat", "_Red.idat"))))))
  bad <- pheno$sentrix[is.na(sz) | sz < 1e6]
  if (length(bad)) message("Skipping samples with broken IDATs: ", paste(bad, collapse = ", "))
  pheno <- pheno[!pheno$sentrix %in% bad, ]
  # Noob (dyeMethod = "single") is per sample, so process in chunks of samples:
  # a full 107-sample run of read/detectionP/Noob needed > 8 GB
  chunks <- split(pheno$sentrix, ceiling(seq_along(pheno$sentrix) / chunk_size))
  parts <- lapply(chunks, function(ids) {
    rg <- minfi::read.metharray(file.path(idat_dir, ids), extended = FALSE)
    colnames(rg) <- ids
    detp <- minfi::detectionP(rg)
    failed <- colMeans(detp > cfg_qc$detection_p)
    beta <- minfi::getBeta(minfi::preprocessNoob(rg, dyeMethod = "single"))
    beta[detp[rownames(beta), colnames(beta)] > cfg_qc$detection_p] <- NA
    rm(rg, detp); gc()
    list(beta = beta, failed = failed)
  })
  probes <- Reduce(intersect, lapply(parts, function(x) rownames(x$beta)))
  beta <- do.call(cbind, lapply(parts, function(x) x$beta[probes, , drop = FALSE]))
  failed <- unlist(unname(lapply(parts, `[[`, "failed")))
  rm(parts); gc()
  qc <- data.frame(sentrix = colnames(beta), failed_frac = failed[colnames(beta)],
                   na_frac = colMeans(is.na(beta)))
  qc$pass <- qc$failed_frac <= cfg_qc$max_failed_frac
  utils::write.csv(qc, file.path(out_dir, "emtab4385_sample_qc.csv"), row.names = FALSE)
  list(b = list(beta = beta, detp = NULL), qc = qc)
}

# probe filter + BMIQ, shared by both cohorts; NA (failed detection) -> probe dropped
# if > 5% missing, else imputed with the probe mean before BMIQ
prepare_cohort <- function(beta, qc, cfg_filter, cohort, max_na = 0.05) {
  out_dir <- file.path("results/replication", cohort)
  beta <- beta[, qc$sentrix[qc$pass], drop = FALSE]
  beta <- beta[rowMeans(is.na(beta)) <= max_na, , drop = FALSE]
  na <- which(is.na(beta), arr.ind = TRUE)
  if (nrow(na)) beta[na] <- rowMeans(beta, na.rm = TRUE)[na[, 1]]
  qc2 <- data.frame(sentrix = colnames(beta), pass = TRUE)
  filt <- filter_probes(list(beta = beta, detp = NULL), qc2, cfg_filter, out_dir = out_dir)
  rm(beta, na); gc()
  # one process: forked BMIQ workers each duplicate the parent heap (> 8 GB here)
  normalize_bmiq(filt, cores = 1, out_dir = out_dir, plot_file = "bmiq_type_density.png")
}

# ---- GSE90124 ----------------------------------------------------------------------
pheno_gse90124 <- function(header_path) {
  h <- parse_series_header(header_path)
  get1 <- function(k) h$vals[[match(k, h$keys)]]
  p <- data.frame(gsm = get1("!Sample_geo_accession"), sample = tolower(get1("!Sample_description")))
  for (v in h$vals[h$keys == "!Sample_characteristics_ch1"]) {
    key <- unique(sub(":.*$", "", v)); p[[make.names(key)]] <- trimws(sub("^[^:]*:", "", v))
  }
  data.frame(gsm = p$gsm, sample = p$sample, sentrix = p$beadchip.and.order.on.beadchip..sentrix.id.,
             age = as.numeric(p$age.at.biopsy), sex = p$gender,
             twin_id = p$relatedness.identification.id,
             zygosity = sub("_.*$", "", p$relatedness.identification.id),
             chip = factor(sub("_.*$", "", p$beadchip.and.order.on.beadchip..sentrix.id.)),
             bmi = as.numeric(p$bmi), smoking = factor(p$smoking.status))
}

read_gse90124 <- function(path, pheno) {
  dt <- data.table::fread(path, data.table = FALSE, showProgress = FALSE)
  ids <- dt[[1]]
  keep <- grepl("^cg", ids)
  beta <- as.matrix(dt[keep, -1]); rm(dt); gc()
  rownames(beta) <- ids[keep]
  colnames(beta) <- pheno$sentrix[match(colnames(beta), pheno$sample)]
  qc <- data.frame(sentrix = colnames(beta), na_frac = colMeans(is.na(beta)))
  qc$pass <- qc$na_frac <= 0.05
  list(b = list(beta = beta, detp = NULL), qc = qc)
}

# ---- age models --------------------------------------------------------------------
# continuous age, effect per 10 years; delta beta per 10 years from a beta-scale fit
fit_age <- function(beta, pheno, covars = character(), block = NULL, chunk = 50000) {
  p <- pheno[match(colnames(beta), pheno$sentrix), ]
  ok <- stats::complete.cases(p[c("age", covars, block)])
  p <- p[ok, ]; beta <- beta[, ok, drop = FALSE]
  rownames(p) <- NULL
  form <- stats::as.formula(paste("~ age", if (length(covars)) paste("+", paste(covars, collapse = " + "))))
  design <- stats::model.matrix(form, data = p)
  blk <- if (is.null(block)) NULL else p[[block]]
  cor <- NULL
  # consensus correlation from a random probe subset: on all probes x 322 samples it takes hours
  if (!is.null(blk)) {
    set.seed(42)
    sub <- sort(sample(nrow(beta), min(nrow(beta), 20000)))
    cor <- limma::duplicateCorrelation(beta_to_m(beta[sub, ]), design, block = blk)$consensus.correlation
  }
  # probe chunks keep memory under the 8 GB cap (322 samples); eBayes runs on the joined fit
  parts <- lapply(split(seq_len(nrow(beta)), ceiling(seq_len(nrow(beta)) / chunk)), function(i) {
    b <- beta[i, , drop = FALSE]
    f <- limma::lmFit(beta_to_m(b), design, block = blk, correlation = cor)
    fb <- limma::lmFit(b, design, block = blk, correlation = cor)
    list(coef = f$coefficients, su = f$stdev.unscaled, sigma = f$sigma, df = f$df.residual,
         amean = f$Amean, db = fb$coefficients[, "age"])
  })
  get <- function(k, f = rbind) do.call(f, lapply(parts, `[[`, k))
  fit <- methods::new(methods::getClass("MArrayLM", where = asNamespace("limma")), list(coefficients = get("coef"), stdev.unscaled = get("su"),
                              sigma = get("sigma", c), df.residual = get("df", c),
                              Amean = get("amean", c), design = design))
  fit <- limma::eBayes(fit)
  tt <- limma::topTable(fit, coef = "age", number = Inf, sort.by = "none")
  db <- get("db", c); names(db) <- rownames(beta)
  out <- data.frame(probe = rownames(tt), logFC_M_10y = 10 * tt$logFC,
                    delta_beta_10y = 10 * db[rownames(tt)],
                    t = tt$t, P.Value = tt$P.Value, adj.P.Val = tt$adj.P.Val)
  attr(out, "n") <- ncol(beta); attr(out, "block_cor") <- cor
  out
}

# GSE51954 age contrast in sun-exposed epidermis (old_exposed - young_exposed),
# same model as fit_dmp_layer (donor random effect, sex)
fit_age_exposed_51954 <- function(beta, pheno) {
  p <- pheno[match(colnames(beta), pheno$sentrix), ]
  keep <- p$tissue == "epidermis"; beta <- beta[, keep]; p <- p[keep, ]
  group <- factor(paste(p$age_group, p$exposure, sep = "_"))
  design <- stats::model.matrix(~ 0 + group + sex, data = p)
  colnames(design) <- sub("^group", "", colnames(design))
  m <- beta_to_m(beta)
  dc <- limma::duplicateCorrelation(m, design, block = p$donor)
  fit <- limma::lmFit(m, design, block = p$donor, correlation = dc$consensus.correlation)
  cm <- limma::makeContrasts(age_in_exposed = old_exposed - young_exposed, levels = design)
  tt <- limma::topTable(limma::eBayes(limma::contrasts.fit(fit, cm)), number = Inf, sort.by = "none")
  db <- rowMeans(beta[, group == "old_exposed"]) - rowMeans(beta[, group == "young_exposed"])
  data.frame(probe = rownames(tt), logFC_M = tt$logFC, delta_beta = db[rownames(tt)], t = tt$t,
             P.Value = tt$P.Value, adj.P.Val = tt$adj.P.Val)
}

# ---- replication -------------------------------------------------------------------
replicate_set <- function(disc, rep, probes, label) {
  r <- rep[match(probes, rep$probe), ]; d <- disc[match(probes, disc$probe), ]
  ok <- !is.na(r$probe)
  same <- sign(d$delta_beta[ok]) == sign(r$t[ok])
  data.frame(set = label, n_disc = length(probes), n_tested = sum(ok),
             pct_same_dir = round(100 * mean(same), 1),
             pct_p05_same_dir = round(100 * mean(same & r$P.Value[ok] < 0.05), 1),
             pct_fdr05_same_dir = round(100 * mean(same & r$adj.P.Val[ok] < 0.05), 1),
             spearman_effect = round(stats::cor(d$logFC_M[ok], r$logFC_M_10y[ok], method = "spearman"), 3),
             binom_p_same_dir = signif(stats::binom.test(sum(same), length(same))$p.value, 3))
}

replicate_age <- function(dmp, age_exp, rep_list, dmr, cfg_dmp, out_dir = "results/replication") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  disc <- list(age_in_protected = dmp$epidermis$tables$age_in_protected, age_in_exposed = age_exp)
  rows <- list(); rev <- list(); drows <- list()
  for (dn in names(disc)) {
    d <- disc[[dn]]
    sig <- d$probe[d$adj.P.Val < cfg_dmp$fdr & abs(d$delta_beta) > cfg_dmp$delta_beta]
    for (rn in names(rep_list)) {
      r <- rep_list[[rn]]
      for (dir in c("all", "hypo", "hyper")) {
        pr <- if (dir == "all") sig else sig[sign(d$delta_beta[match(sig, d$probe)]) == ifelse(dir == "hypo", -1, 1)]
        rows[[length(rows) + 1]] <- cbind(discovery = paste("GSE51954 epidermis", dn), replication = rn,
                                          direction = dir, replicate_set(d, r, pr, "DMP"))
      }
      # reverse: top 1000 replication age DMPs (FDR < 0.05) checked in GSE51954
      top <- r[r$adj.P.Val < 0.05, ]; top <- utils::head(top[order(top$P.Value), ], 1000)
      dd <- d[match(top$probe, d$probe), ]; ok <- !is.na(dd$probe)
      same <- sign(dd$logFC_M[ok]) == sign(top$t[ok])
      rev[[length(rev) + 1]] <- data.frame(
        replication = rn, discovery = paste("GSE51954 epidermis", dn), n_top = nrow(top), n_tested = sum(ok),
        pct_same_dir = round(100 * mean(same), 1),
        pct_p05_same_dir = round(100 * mean(same & dd$P.Value[ok] < 0.05), 1),
        spearman_effect = round(stats::cor(top$logFC_M_10y[ok], dd$logFC_M[ok], method = "spearman"), 3))
      # DMRs (age in protected only): mean replication t over the DMR's probes
      if (dn == "age_in_protected") {
        g <- dmr[["epidermis__age_in_protected"]]
        loc <- probe_locations(r$probe)
        pr_gr <- GenomicRanges::GRanges(loc$chr, IRanges::IRanges(loc$pos, loc$pos), t = r$t)
        ov <- IRanges::findOverlaps(GenomicRanges::makeGRangesFromDataFrame(g), pr_gr)
        mt <- tapply(pr_gr$t[S4Vectors::subjectHits(ov)], S4Vectors::queryHits(ov), mean)
        idx <- as.integer(names(mt))
        same <- sign(g$meandiff[idx]) == sign(mt)
        drows[[length(drows) + 1]] <- data.frame(
          replication = rn, n_dmr = nrow(g), n_tested = length(mt), pct_same_dir = round(100 * mean(same), 1),
          pct_mean_abs_t_gt2_same_dir = round(100 * mean(same & abs(mt) > 2), 1))
      }
    }
  }
  fwd <- do.call(rbind, rows); rev <- do.call(rbind, rev); drows <- do.call(rbind, drows)
  utils::write.csv(fwd, file.path(out_dir, "replication_forward_dmp.csv"), row.names = FALSE)
  utils::write.csv(rev, file.path(out_dir, "replication_reverse_top1000.csv"), row.names = FALSE)
  utils::write.csv(drows, file.path(out_dir, "replication_dmr.csv"), row.names = FALSE)
  list(forward = fwd, reverse = rev, dmr = drows)
}

age_dmp_summary <- function(rep_list, out_dir = "results/replication") {
  s <- do.call(rbind, lapply(names(rep_list), function(rn) {
    r <- rep_list[[rn]]; sig <- r$adj.P.Val < 0.05
    data.frame(cohort = rn, n_samples = attr(r, "n"), n_probes = nrow(r),
               block_cor = if (is.null(attr(r, "block_cor"))) NA else round(attr(r, "block_cor"), 3),
               n_fdr05 = sum(sig), n_fdr05_db10y_gt0.01 = sum(sig & abs(r$delta_beta_10y) > 0.01),
               pct_hyper = round(100 * mean(r$t[sig] > 0), 1))
  }))
  utils::write.csv(s, file.path(out_dir, "age_dmp_summary.csv"), row.names = FALSE)
  for (rn in names(rep_list)) {
    r <- rep_list[[rn]]
    data.table::fwrite(r[r$adj.P.Val < 0.05, ], file.path(out_dir, sprintf("age_dmp_%s_fdr05.csv.gz", rn)))
  }
  s
}

clocks_cohort <- function(beta, pheno, cohort, out_dir = "results/replication") {
  cl <- c("Horvath", "skinHorvath", "Hannum", "Levine", "DunedinPACE")
  ages <- methylclock::DNAmAge(beta, clocks = cl, storage = "memory")$values
  p <- pheno[match(ages$id, pheno$sentrix), ]
  res <- do.call(rbind, lapply(cl, function(k) data.frame(
    cohort = cohort, clock = k, n = sum(!is.na(ages[[k]])),
    r = round(stats::cor(ages[[k]], p$age, use = "complete.obs"), 3),
    mae = if (k == "DunedinPACE") NA else round(stats::median(abs(ages[[k]] - p$age), na.rm = TRUE), 1))))
  est <- cbind(cohort = cohort, sentrix = ages$id, age = p$age, ages[cl])
  utils::write.csv(est, file.path(out_dir, sprintf("clocks_%s.csv", cohort)), row.names = FALSE)
  res
}

# Memory-lean variant for large cohorts (GSE90124, 322 samples): probe set is
# decided once, then BMIQ (per sample anyway) runs on column chunks that are
# written to disk and bound at the end. A whole-matrix run exceeded 8 GB.
prepare_cohort_chunked <- function(raw, cfg_filter, cohort, max_na = 0.05, chunk = 40,
                                   tmp = file.path("data/processed", cohort, "bmiq_chunks")) {
  out_dir <- file.path("results/replication", cohort)
  dir.create(tmp, recursive = TRUE, showWarnings = FALSE)
  ids <- raw$qc$sentrix[raw$qc$pass]
  beta <- raw$b$beta
  rm(raw); gc()
  na_frac <- rowMeans(is.na(beta[, ids, drop = FALSE]))
  mu <- rowMeans(beta[, ids, drop = FALSE], na.rm = TRUE)
  rows <- rownames(beta)[na_frac <= max_na]
  probe_set <- rownames(filter_probes(list(beta = beta[rows, ids[1:2], drop = FALSE], detp = NULL),
                                      data.frame(sentrix = ids[1:2], pass = TRUE), cfg_filter, out_dir = out_dir))
  files <- character()
  for (k in split(ids, ceiling(seq_along(ids) / chunk))) {
    x <- beta[probe_set, k, drop = FALSE]
    na <- which(is.na(x), arr.ind = TRUE)
    if (nrow(na)) x[na] <- mu[probe_set][na[, 1]]
    nb <- normalize_bmiq(x, cores = 1, out_dir = tempdir(), plot_file = "bmiq_chunk.png")
    f <- file.path(tmp, sprintf("chunk_%03d.rds", length(files) + 1))
    saveRDS(nb, f); files <- c(files, f)
    rm(x, nb); gc()
  }
  rm(beta); gc()
  out <- do.call(cbind, lapply(files, readRDS))
  utils::write.csv(data.frame(n_samples = ncol(out), n_probes = nrow(out)),
                   file.path(out_dir, "bmiq_summary.csv"), row.names = FALSE)
  out
}
