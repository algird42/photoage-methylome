# Regions: DMRcate on stage-2 limma statistics, and large blocks --------------

dmr_contrasts <- c("age_in_protected", "sun_in_young", "sun_in_old", "oldexp_vs_youngprot")

probe_locations <- function(ids) {
  e <- new.env()
  utils::data("Locations", package = "IlluminaHumanMethylation450kanno.ilmn12.hg19", envir = e)
  as.data.frame(e$Locations)[ids, c("chr", "pos")]
}

# limma table (with donor random effect) -> CpGannotated -> dmrcate
dmrcate_from_table <- function(tt, cfg_dmr, fdr) {
  loc <- probe_locations(tt$probe)
  gr <- GenomicRanges::GRanges(loc$chr, IRanges::IRanges(loc$pos, loc$pos),
                               stat = tt$t, diff = tt$delta_beta, rawpval = tt$P.Value,
                               ind.fdr = tt$adj.P.Val, is.sig = tt$adj.P.Val < fdr)
  names(gr) <- tt$probe
  # DMRcate >= 3 also has a betas slot (used only for plotting): left empty
  ann <- methods::new(methods::getClass("CpGannotated", where = asNamespace("DMRcate")),
                      ranges = sort(gr), betas = matrix(numeric(0), 0, 0))
  if (sum(gr$is.sig) == 0) return(NULL)
  d <- DMRcate::dmrcate(ann, lambda = cfg_dmr$lambda, C = cfg_dmr$C)
  r <- DMRcate::extractRanges(d, genome = "hg19")
  df <- as.data.frame(r)
  df$direction <- ifelse(df$meandiff < 0, "hypo", "hyper")
  df
}

run_dmrcate <- function(dmp, cfg_dmr, cfg_dmp) {
  res <- list()
  for (l in names(dmp)) for (cn in dmr_contrasts) {
    res[[paste(l, cn, sep = "__")]] <- dmrcate_from_table(dmp[[l]]$tables[[cn]], cfg_dmr, cfg_dmp$fdr)
  }
  res
}

report_dmr <- function(dmr, out_dir = "results/dmr", prefix = "dmr") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  rows <- lapply(names(dmr), function(k) {
    d <- dmr[[k]]; lc <- strsplit(k, "__")[[1]]
    if (!is.null(d)) data.table::fwrite(d, file.path(out_dir, sprintf("%s_%s_%s.csv.gz", prefix, lc[1], lc[2])))
    genes <- if (is.null(d)) "" else {
      top <- d[order(d$min_smoothed_fdr, -abs(d$meandiff)), ]
      g <- unlist(strsplit(stats::na.omit(top$overlapping.genes), ", "))
      paste(utils::head(unique(g[g != ""]), 10), collapse = ", ")
    }
    data.frame(layer = lc[1], contrast = lc[2],
               n_dmr = if (is.null(d)) 0L else nrow(d),
               pct_hypo = if (is.null(d)) NA else round(100 * mean(d$direction == "hypo"), 1),
               median_width = if (is.null(d)) NA else stats::median(d$width),
               total_mb = if (is.null(d)) 0 else round(sum(d$width) / 1e6, 2),
               top_genes = genes)
  })
  out <- do.call(rbind, rows)
  utils::write.csv(out, file.path(out_dir, sprintf("%s_summary.csv", prefix)), row.names = FALSE)
  out
}

# Large hypo/hypermethylated blocks (Hansen et al. 2011; as in Vandiver 2015):
# cpgCollapse + blockFinder, old sun-exposed vs young sun-protected per layer.
find_blocks <- function(beta, pheno, cfg_blocks, out_dir = "results/blocks") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  p_all <- pheno[match(colnames(beta), pheno$sentrix), ]
  doParallel::registerDoParallel(cores = cfg_blocks$cores)
  on.exit(doParallel::stopImplicitCluster())
  set.seed(cfg_blocks$seed)
  out <- list(); summ <- list()
  for (l in c("epidermis", "dermis")) {
    keep <- p_all$tissue == l &
      ((p_all$age_group == "old" & p_all$exposure == "exposed") |
       (p_all$age_group == "young" & p_all$exposure == "protected"))
    p <- p_all[keep, ]
    grset <- minfi::makeGenomicRatioSetFromMatrix(beta[, keep], array = "IlluminaHumanMethylation450k",
                                                  annotation = "ilmn12.hg19", what = "Beta")
    # minfi 1.48 cpgCollapse() fails when the CN assay is absent: add a dummy one
    SummarizedExperiment::assay(grset, "CN", withDimnames = FALSE) <-
      matrix(0, nrow(grset), ncol(grset))
    col <- minfi::cpgCollapse(grset, what = "Beta", returnBlockInfo = FALSE, verbose = FALSE)
    design <- stats::model.matrix(~ I(age_group == "old") + sex, data = p)
    bf <- minfi::blockFinder(col, design, coef = 2, what = "Beta", cutoff = cfg_blocks$cutoff,
                             nullMethod = "bootstrap", B = cfg_blocks$B, verbose = FALSE)
    tab <- bf$table
    tab$direction <- ifelse(tab$value < 0, "hypo", "hyper")
    data.table::fwrite(tab, file.path(out_dir, sprintf("blocks_%s_oldexp_vs_youngprot.csv.gz", l)))
    sig <- tab[tab$fwer < 0.05, ]
    summ[[l]] <- data.frame(layer = l, n_candidates = nrow(tab), n_fwer05 = nrow(sig),
                            n_hypo = sum(sig$direction == "hypo"), n_hyper = sum(sig$direction == "hyper"),
                            mb_hypo = round(sum((sig$end - sig$start)[sig$direction == "hypo"]) / 1e6, 1),
                            mb_total = round(sum(sig$end - sig$start) / 1e6, 1))
    out[[l]] <- tab
  }
  s <- do.call(rbind, summ)
  utils::write.csv(s, file.path(out_dir, "blocks_summary.csv"), row.names = FALSE)
  list(tables = out, summary = s)
}
