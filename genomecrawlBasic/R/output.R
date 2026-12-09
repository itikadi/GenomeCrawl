# Outputs of genome_crawl_edgeR.R: the "Write outputs", "Plots" and "Summary"
# sections, unchanged apart from reading their inputs from the result object.

#' Write genome crawl results to files
#'
#' Writes what `genome_crawl_edgeR.R` writes, in the same order and format:
#' `gene_level_results.tsv`, `window_results.tsv`, `significant_regions.tsv`,
#' `run_info.txt` (parameters and session info) and, with `plots = TRUE`,
#' `genome_crawl_plots.pdf`.
#'
#' Numbers are written with `options(scipen = 999)`, as the script sets it;
#' the option is restored on exit.
#'
#' @param result A `genome_crawl` result from [genome_crawl()].
#' @param outdir Output folder; created if missing.
#' @param plots Also write the PDF of tracks.
#' @return `outdir`, invisibly.
#' @export
write_crawl <- function(result, outdir = "genome_crawl_results", plots = TRUE) {
  stopifnot(inherits(result, "genome_crawl"))
  old <- options(scipen = 999)
  on.exit(options(old), add = TRUE)
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  p <- result$params
  utils::write.table(result$genes,   file.path(outdir, "gene_level_results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  utils::write.table(result$windows, file.path(outdir, "window_results.tsv"),     sep = "\t", quote = FALSE, row.names = FALSE)
  utils::write.table(result$regions, file.path(outdir, "significant_regions.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  writeLines(c(sprintf("%s = %s", names(p), vapply(p, as.character, "")), "",
               utils::capture.output(utils::sessionInfo())),
             file.path(outdir, "run_info.txt"))
  if (plots) {
    pl <- plot_crawl(result)
    grDevices::pdf(file.path(outdir, "genome_crawl_plots.pdf"),
                   width = max(11, 0.9 * nlevels(result$placed$chr)), height = 4.5)
    for (x in pl) print(x)
    invisible(grDevices::dev.off())
  }
  invisible(outdir)
}

#' Plot genome crawl tracks
#'
#' The script's plots, as ggplot objects: the Savitzky-Golay track (genes,
#' smoothed log2FC, significant windows and merged regions), the signed fry
#' track (when `fry` was run) and the meta-gene track (when the summed-count
#' test was run).
#'
#' @param result A `genome_crawl` result.
#' @return A list of ggplot objects.
#' @export
plot_crawl <- function(result) {
  stopifnot(inherits(result, "genome_crawl"))
  p <- result$params; gpos <- result$placed; win <- result$windows
  regions <- result$regions; sig <- result$significant; dir <- result$direction
  region_basis <- result$region_basis

  lev  <- levels(gpos$chr)
  gpl  <- transform(gpos, chr = factor(as.character(chr), levels = lev))
  wpl  <- transform(win,  chr = factor(chr, levels = lev), sig = sig, dir = dir)
  rpl  <- transform(regions, chr = factor(chr, levels = lev))
  ylim <- stats::quantile(gpos$logFC, c(0.005, 0.995))
  base <- list(ggplot2::facet_grid(. ~ chr, scales = "free_x", space = "free_x", switch = "x"),
               ggplot2::theme_minimal(base_size = 10),
               ggplot2::theme(panel.spacing = grid::unit(2, "pt"), strip.placement = "outside",
                              axis.text.x = ggplot2::element_blank(), panel.grid.minor = ggplot2::element_blank(),
                              panel.border = ggplot2::element_rect(fill = NA, colour = "grey85")),
               ggplot2::scale_colour_manual(values = c(Up = "#c0392b", Down = "#2471a3"), limits = c("Up", "Down"), name = NULL),
               ggplot2::scale_fill_manual(values = c(Up = "#c0392b", Down = "#2471a3"), limits = c("Up", "Down"), name = NULL),
               ggplot2::xlab("Genomic position (Mb, by chromosome)"))
  region_layer <- if (nrow(rpl)) ggplot2::geom_rect(data = rpl, ggplot2::aes(xmin = start / 1e6, xmax = end / 1e6,
                    ymin = -Inf, ymax = Inf, fill = direction), alpha = 0.15, inherit.aes = FALSE)

  p1 <- ggplot2::ggplot() + region_layer +
    ggplot2::geom_point(data = gpl, ggplot2::aes(mid / 1e6, logFC), size = 0.25, alpha = 0.25, colour = "grey40") +
    ggplot2::geom_hline(yintercept = 0, linewidth = 0.3) +
    ggplot2::geom_line(data = wpl, ggplot2::aes(center / 1e6, sg_logFC), colour = "black", linewidth = 0.5) +
    ggplot2::geom_point(data = wpl[wpl$sig, ], ggplot2::aes(center / 1e6, sg_logFC, colour = dir), size = 0.8) +
    ggplot2::coord_cartesian(ylim = ylim) + base +
    ggplot2::labs(y = "log2 fold change",
         title = sprintf("Savitzky-Golay crawl: %.0f Mb window, degree %d, %s",
                         p$window_size / 1e6, p$sg_degree, p$contrast),
         subtitle = sprintf("Grey: genes. Line: SG-smoothed log2FC. Coloured: %s FDR < %g",
                            region_basis, p$fdr_cutoff))
  plots <- list(p1)

  if (p$run_fry) {
    wpl$signed <- -log10(wpl$fry_PValue) * ifelse(wpl$fry_Direction == "Up", 1, -1)
    plots[[length(plots) + 1]] <- ggplot2::ggplot(wpl, ggplot2::aes(center / 1e6, signed)) + region_layer +
      ggplot2::geom_hline(yintercept = 0, linewidth = 0.3) + ggplot2::geom_line(colour = "grey30", linewidth = 0.4) +
      ggplot2::geom_point(data = wpl[wpl$fry_FDR < p$fdr_cutoff, ], ggplot2::aes(colour = fry_Direction), size = 0.8) +
      base + ggplot2::labs(y = "signed -log10 P (fry)", title = "Regional gene-set test (fry) per window")
  }
  if (p$run_aggregate) {
    plots[[length(plots) + 1]] <- ggplot2::ggplot(wpl, ggplot2::aes(center / 1e6, agg_logFC)) + region_layer +
      ggplot2::geom_hline(yintercept = 0, linewidth = 0.3) + ggplot2::geom_line(colour = "grey30", linewidth = 0.4) +
      ggplot2::geom_point(data = wpl[wpl$agg_FDR < p$fdr_cutoff, ],
                 ggplot2::aes(colour = ifelse(agg_logFC > 0, "Up", "Down")), size = 0.8) +
      base + ggplot2::labs(y = "log2FC (summed counts)", title = "Regional meta-gene edgeR test per window")
  }
  plots
}

#' @export
print.genome_crawl <- function(x, ...) {
  p <- x$params; win <- x$windows; regions <- x$regions
  cat("\n==== Genome crawl summary ====\n")
  cat(sprintf("Windows tested: %d\n", nrow(win)))
  cat(sprintf("SG windows FDR < %g:        %d\n", p$fdr_cutoff, sum(win$sg_FDR < p$fdr_cutoff)))
  if (p$run_fry)       cat(sprintf("fry windows FDR < %g:       %d\n", p$fdr_cutoff, sum(win$fry_FDR < p$fdr_cutoff)))
  if (p$run_aggregate) cat(sprintf("Meta-gene windows FDR < %g: %d\n", p$fdr_cutoff, sum(win$agg_FDR < p$fdr_cutoff)))
  cat(sprintf("Merged significant regions (%s): %d\n", x$region_basis, nrow(regions)))
  if (nrow(regions)) {
    r <- regions[order(regions$min_FDR), ]
    r$start <- sprintf("%.1f Mb", r$start / 1e6); r$end <- sprintf("%.1f Mb", r$end / 1e6)
    print(utils::head(r, 15), row.names = FALSE, digits = 3)
  }
  invisible(x)
}

#' @export
summary.genome_crawl <- function(object, ...) {
  print(object)
}

utils::globalVariables(c("chr", "start", "end", "direction", "mid", "logFC", "center",
                         "sg_logFC", "signed", "fry_Direction", "agg_logFC"))
