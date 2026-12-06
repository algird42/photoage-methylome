# Gene-set enrichment with missMethyl ----------------------------------------------
#
# gometh (DMPs, hypo/hyper separately) and goregion (DMRs) correct for the
# number of CpGs per gene on the 450K array; universe = all tested probes.

enrich_contrasts <- c("age_in_protected", "sun_in_young", "sun_in_old", "oldexp_vs_youngprot")

# KEGG gene sets fetched once (with retries) instead of once per gometh call
fetch_kegg <- function(tries = 5) {
  for (i in seq_len(tries)) {
    out <- tryCatch({
      links <- limma::getGeneKEGGLinks(species.KEGG = "hsa")
      nm <- limma::getKEGGPathwayNames(species.KEGG = "hsa", remove.qualifier = TRUE)
      sets <- split(links$GeneID, links$PathwayID)
      list(sets = sets, names = stats::setNames(nm$Description, nm$PathwayID))
    }, error = function(e) NULL)
    if (!is.null(out)) return(out)
    Sys.sleep(30)
  }
  stop("KEGG download failed")
}

tidy_gsa <- function(res, collection, keep_fdr = 1, kegg = NULL) {
  tab <- missMethyl::topGSA(res, number = Inf)
  tab$term_id <- rownames(tab)
  tab$term <- if (collection == "GO") tab$TERM else unname(kegg$names[tab$term_id])
  tab$collection <- collection
  tab$ontology <- if ("ONTOLOGY" %in% names(tab)) tab$ONTOLOGY else NA_character_
  tab[tab$FDR <= keep_fdr, c("collection", "term_id", "term", "ontology", "N", "DE", "P.DE", "FDR")]
}

run_gometh <- function(dmp, cfg_dmp, kegg, model = "main") {
  suppressMessages(library(IlluminaHumanMethylation450kanno.ilmn12.hg19))
  out <- list()
  for (l in names(dmp)) for (cn in enrich_contrasts) {
    tt <- dmp[[l]]$tables[[cn]]
    for (dir in c("hypo", "hyper")) {
      sig <- tt$probe[tt$adj.P.Val < cfg_dmp$fdr & abs(tt$delta_beta) > cfg_dmp$delta_beta &
                        (if (dir == "hypo") tt$delta_beta < 0 else tt$delta_beta > 0)]
      if (length(sig) < 50) next
      for (col in c("GO", "KEGG")) {
        r <- suppressMessages(if (col == "GO")
          missMethyl::gometh(sig, all.cpg = tt$probe, collection = "GO", array.type = "450K") else
          missMethyl::gsameth(sig, all.cpg = tt$probe, collection = kegg$sets, array.type = "450K"))
        tab <- tidy_gsa(r, col, kegg = kegg)
        out[[length(out) + 1]] <- data.frame(model = model, feature = "DMP", layer = l, contrast = cn,
                                             direction = dir, n_sig = length(sig), tab, row.names = NULL)
      }
    }
  }
  do.call(rbind, out)
}

run_goregion <- function(dmr, universe, kegg, model = "main") {
  suppressMessages(library(IlluminaHumanMethylation450kanno.ilmn12.hg19))
  out <- list()
  for (k in names(dmr)) {
    d <- dmr[[k]]; lc <- strsplit(k, "__")[[1]]
    if (is.null(d) || !lc[2] %in% enrich_contrasts || nrow(d) < 20) next
    gr <- GenomicRanges::makeGRangesFromDataFrame(d)
    for (col in c("GO", "KEGG")) {
      r <- suppressMessages(if (col == "GO")
        missMethyl::goregion(gr, all.cpg = universe, collection = "GO", array.type = "450K") else
        missMethyl::gsaregion(gr, all.cpg = universe, collection = kegg$sets, array.type = "450K"))
      tab <- tidy_gsa(r, col, kegg = kegg)
      out[[length(out) + 1]] <- data.frame(model = model, feature = "DMR", layer = lc[1], contrast = lc[2],
                                           direction = "all", n_sig = nrow(d), tab, row.names = NULL)
    }
  }
  do.call(rbind, out)
}

report_enrichment <- function(..., out_dir = "results/enrichment", full_dir = "data/processed/enrichment") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(full_dir, recursive = TRUE, showWarnings = FALSE)
  all <- do.call(rbind, list(...))
  data.table::fwrite(all, file.path(full_dir, "enrichment_all.csv.gz"))
  sig <- all[all$FDR < 0.05, ]
  data.table::fwrite(sig, file.path(out_dir, "enrichment_fdr05.csv.gz"))

  key <- c("feature", "layer", "contrast", "direction", "collection")
  grp <- split(sig, interaction(sig[c("model", key)], drop = TRUE))
  summ <- do.call(rbind, lapply(grp, function(g) {
    g <- g[order(g$FDR), ]
    data.frame(g[1, c("model", key)], n_terms = nrow(g),
               top_terms = paste(utils::head(g$term, 5), collapse = "; "))
  }))
  rownames(summ) <- NULL
  utils::write.csv(summ, file.path(out_dir, "enrichment_summary.csv"), row.names = FALSE)

  # terms significant in the main model but not after composition adjustment
  m <- sig[sig$model == "main", ]; a <- sig[sig$model == "adjusted", ]
  id <- function(x) paste(x$feature, x$layer, x$contrast, x$direction, x$collection, x$term_id)
  lost <- m[!id(m) %in% id(a), c(key, "term_id", "term", "FDR")]
  utils::write.csv(lost, file.path(out_dir, "terms_lost_after_composition_adj.csv"), row.names = FALSE)
  list(summary = summ, lost = lost)
}
