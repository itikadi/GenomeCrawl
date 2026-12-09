# Circos views and file output of 06_genome_crawl_Reference.R, unchanged apart
# from reading their inputs from the result objects.

#' Circos plots of the reference genome crawl
#'
#' Draws one of the script's two circos figures on the current graphics
#' device (needs the circlize and ComplexHeatmap packages):
#' \describe{
#'   \item{`"crawl"`}{one ring per comparison, SG log2FC per window as bars
#'     (orange higher in the group, blue higher in the reference; pale where
#'     not significant), around an hg38 ideogram (plain chromosomes when the
#'     cytoband file cannot be fetched).}
#'   \item{`"samples"`}{one thin ring per sample, coloured by that sample's
#'     smoothed expression relative to the reference ([sample_profiles()]),
#'     grouped by sample type and sorted by 1q score; the group `"Normal"` is
#'     left out, as in the script. Needs a `1q` arm score.}
#' }
#'
#' @param result A `genome_crawl_reference` result.
#' @param which `"crawl"` or `"samples"`.
#' @param scores Output of [arm_scores()] (for `"samples"`).
#' @param profiles Output of [sample_profiles()] (for `"samples"`).
#' @return `NULL`, invisibly; called for its drawing.
#' @export
plot_crawl_circos <- function(result, which = c("crawl", "samples"), scores = NULL, profiles = NULL) {
  stopifnot(inherits(result, "genome_crawl_reference"))
  which <- match.arg(which)
  for (pkg in c("circlize", "ComplexHeatmap"))
    if (!requireNamespace(pkg, quietly = TRUE)) stop("plot_crawl_circos() needs the ", pkg, " package")
  circos.clear <- circlize::circos.clear; circos.par <- circlize::circos.par
  circos.initializeWithIdeogram <- circlize::circos.initializeWithIdeogram
  circos.initialize <- circlize::circos.initialize; circos.track <- circlize::circos.track
  circos.text <- circlize::circos.text; circos.lines <- circlize::circos.lines
  circos.genomicTrack <- circlize::circos.genomicTrack; circlize_xy <- circlize::circlize
  mm_h <- circlize::mm_h; convert_x <- circlize::convert_x; colorRamp2 <- circlize::colorRamp2
  CELL_META <- circlize::CELL_META
  Legend <- ComplexHeatmap::Legend; packLegend <- ComplexHeatmap::packLegend; draw <- ComplexHeatmap::draw
  gpar <- grid::gpar; unit <- grid::unit

  p <- result$params; res <- result$comparisons; groups <- result$groups
  sample_type <- result$sample_type; chr_levels <- result$chr_levels; ann <- result$ann
  dir_cols <- ref_dir_cols; fc_cols <- ref_fc_cols
  chr_len <- tapply(ann$end, ann$chr, max)[chr_levels]

  circos_init <- function() {
    circos.clear()
    circos.par(start.degree = 90, gap.after = c(rep(1, length(chr_levels) - 1), 24),
               track.margin = c(0.004, 0.004), cell.padding = c(0, 0, 0, 0))
    ok <- tryCatch({
      circos.initializeWithIdeogram(species = "hg38", chromosome.index = chr_levels,
                                    plotType = c("ideogram", "labels"), ideogram.height = mm_h(3), labels.cex = 0.8)
      TRUE }, error = function(e) FALSE)
    if (!ok) {   # no cytoband file (offline): plain chromosomes from gene coordinates
      circos.clear()
      circos.par(start.degree = 90, gap.after = c(rep(1, length(chr_levels) - 1), 24),
                 track.margin = c(0.004, 0.004), cell.padding = c(0, 0, 0, 0))
      circos.initialize(factor(chr_levels, levels = chr_levels), xlim = cbind(0, chr_len))
      circos.track(ylim = c(0, 1), track.height = mm_h(3), bg.col = "grey75", bg.border = NA,
                   panel.fun = function(x, y) circos.text(CELL_META$xcenter, 1.6, sub("chr", "", CELL_META$sector.index),
                                                          cex = 0.8, niceFacing = TRUE))
    }
  }
  # circos.rect costs ~2 ms per rectangle in R (250,000 bins in the per-sample
  # plot took ~10 min per file). Instead, the corners of all rectangles in a cell
  # are mapped to the canvas with circlize() and drawn in one polygon() call. Bins
  # are <= 2 Mb (< 0.3 degrees), so straight edges in place of arcs are invisible.
  fast_rects <- function(xl, yb, xr, yt, col) {
    px <- rbind(xl, xr, xr, xl, NA); py <- rbind(yb, yb, yt, yt, NA); ok <- !is.na(px)
    pol <- circlize_xy(px[ok], py[ok], sector.index = CELL_META$sector.index, track.index = CELL_META$track.index)
    X <- Y <- px
    X[ok] <- pol[, 2] * cos(pol[, 1] / 180 * pi); Y[ok] <- pol[, 2] * sin(pol[, 1] / 180 * pi)
    graphics::polygon(X, Y, col = col, border = NA)
  }
  # ring name in the gap after the last chromosome
  ring_label <- function(label, y) {
    if (CELL_META$sector.index == utils::tail(chr_levels, 1))
      circos.text(CELL_META$cell.xlim[2] + convert_x(1.5, "mm"), y, label, cex = 0.6, adj = c(0, 0.5),
                  facing = "inside", col = "#2b2a28")
  }
  fc_light <- c(Up = "#FBD4AE", Down = "#B5CBD9")   # pale versions of dir_cols for non-significant windows

  draw_crawl_circos <- function() {
    circos_init()
    for (g in groups) {
      w <- res[[g]]$windows
      bed <- data.frame(chr = w$chr, start = pmax(0, w$center - p$step_size / 2),
                        end = pmin(w$center + p$step_size / 2, chr_len[w$chr]),
                        value = pmax(-1, pmin(1, w$sg_logFC)), sig = w$significant)
      circos.genomicTrack(bed, ylim = c(-1, 1), track.height = 0.11, bg.border = "#e6e5e1",
        panel.fun = function(region, value, ...) {
          circos.lines(CELL_META$cell.xlim, c(0, 0), col = "grey60", lwd = 0.4)
          d <- ifelse(value$value > 0, "Up", "Down")
          fast_rects(region$start, 0, region$end, value$value, col = ifelse(value$sig, dir_cols[d], fc_light[d]))
          ring_label(g, 0)
        })
    }
    circos.clear()
    draw(packLegend(Legend(labels = c(paste("Higher in group (significant)"), "Higher in fetal kidney (significant)",
                                      "Not significant"), title = "SG log2 FC per window",
                           legend_gp = gpar(fill = c(dir_cols[["Up"]], dir_cols[["Down"]], "grey85")))),
         x = unit(1, "npc") - unit(4, "mm"), y = unit(4, "mm"), just = c("right", "bottom"))
    graphics::title(sprintf("Genome crawl vs fetal kidney: SG log2 FC (%.0f Mb window; bars capped at +-1; rings outside to inside: %s)",
                  p$window_size / 1e6, paste(groups, collapse = ", ")), cex.main = 0.75)
  }

  draw_sample_circos <- function() {
    if (is.null(scores) || is.null(profiles)) stop("which = \"samples\" needs scores and profiles")
    sc <- scores$scores; circ_win <- profiles$windows; sample_sg <- profiles$sg
    circ_types <- c(setdiff(groups, "Normal"), p$reference)
    circ_cols  <- lapply(stats::setNames(circ_types, circ_types), function(s) {
      j <- which(sample_type == s); j[order(sc[j, "1q"])] })   # highest 1q score outermost
    circ_lim <- 0.6
    circ_col <- colorRamp2(c(-circ_lim, 0, circ_lim), c(fc_cols[["low"]], fc_cols[["mid"]], fc_cols[["high"]]))
    circos_init()
    row_h <- 0.6 / sum(lengths(circ_cols))
    for (s in circ_types) {
      j <- circ_cols[[s]]; n <- length(j)
      circos.track(ylim = c(0, n), track.height = n * row_h, bg.border = NA, panel.fun = function(x, y) {
        wi <- which(circ_win$chr == CELL_META$sector.index)
        v  <- pmax(-circ_lim, pmin(circ_lim, sample_sg[wi, j, drop = FALSE]))
        fast_rects(rep(circ_win$start[wi], n), rep(seq_len(n) - 1, each = length(wi)),
                   rep(circ_win$end[wi], n), rep(seq_len(n), each = length(wi)), col = circ_col(as.vector(v)))
        ring_label(sprintf("%s (%d)", if (s == p$reference) "Fetal kidney" else s, n), n / 2)
      })
    }
    circos.clear()
    draw(Legend(col_fun = circ_col, title = "Expression vs\nfetal kidney (log2)", at = c(-circ_lim, 0, circ_lim)),
         x = unit(1, "npc") - unit(4, "mm"), y = unit(4, "mm"), just = c("right", "bottom"))
    graphics::title(sprintf("Per-sample expression relative to fetal kidney (%s, %.0f Mb window, every %.0f Mb; one ring per sample, sorted by 1q score)",
                  if (p$sample_sg_degree == 0) "weighted moving mean" else sprintf("SG degree %d", p$sample_sg_degree),
                  p$window_size / 1e6, p$circos_step / 1e6), cex.main = 0.75)
  }

  if (which == "crawl") draw_crawl_circos() else draw_sample_circos()
  invisible(NULL)
}

#' Write reference genome crawl results to files
#'
#' Writes the script's outputs that the given objects allow, with the
#' script's file names and formats: `genes_<reference>_vs_<group>.csv`,
#' `windows_<reference>_vs_<group>.csv`, `regions_Reference.csv`,
#' `arms_Reference.csv`, `run_info.txt`; with `scores`,
#' `arm_scores_per_sample.csv` and `arm_score_calls_summary.csv`; with
#' `sensitivity`, `sensitivity.csv`; with `profiles`, `per_sample_SG.rds`; and
#' with `plots = TRUE`, `genome_crawl_Reference_tracks.pdf`,
#' `genome_crawl_Reference_summary.pdf/.png` and the circos figures
#' `genome_crawl_Reference_circos(_samples).pdf/.png` (the per-sample circos
#' needs `scores` and `profiles`). With `report_dir`, the report figures
#' `genome_crawl_fig1`-`fig5` too.
#'
#' @param result A `genome_crawl_reference` result.
#' @param outdir Output folder; created if missing.
#' @param scores,sensitivity,profiles Optional outputs of [arm_scores()],
#'   [crawl_sensitivity()] and [sample_profiles()].
#' @param plots Also write the figures.
#' @param report_dir Folder for the report figures; `""` for none.
#' @return `outdir`, invisibly.
#' @export
write_crawl_reference <- function(result, outdir = "genome_crawl_results", scores = NULL,
                                  sensitivity = NULL, profiles = NULL, plots = TRUE, report_dir = "") {
  stopifnot(inherits(result, "genome_crawl_reference"))
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  p <- result$params; res <- result$comparisons
  for (grp in result$groups) {
    utils::write.csv(res[[grp]]$genes, file.path(outdir, sprintf("genes_%s_vs_%s.csv", p$reference, grp)), row.names = FALSE)
    utils::write.csv(res[[grp]]$windows, file.path(outdir, sprintf("windows_%s_vs_%s.csv", p$reference, grp)), row.names = FALSE)
  }
  utils::write.csv(result$regions, file.path(outdir, "regions_Reference.csv"), row.names = FALSE)
  utils::write.csv(result$arms,    file.path(outdir, "arms_Reference.csv"), row.names = FALSE)
  writeLines(c(sprintf("%s = %s", names(p), vapply(p, as.character, "")), "",
               utils::capture.output(utils::sessionInfo())), file.path(outdir, "run_info.txt"))
  if (!is.null(scores)) {
    utils::write.csv(scores$per_sample, file.path(outdir, "arm_scores_per_sample.csv"), row.names = FALSE)
    utils::write.csv(scores$call_summary, file.path(outdir, "arm_score_calls_summary.csv"), row.names = FALSE)
  }
  if (!is.null(sensitivity))
    utils::write.csv(sensitivity, file.path(outdir, "sensitivity.csv"), row.names = FALSE)
  if (!is.null(profiles))
    saveRDS(profiles, file.path(outdir, "per_sample_SG.rds"))
  if (!plots) return(invisible(outdir))

  pl <- plot_crawl_reference(result, scores)
  grDevices::pdf(file.path(outdir, "genome_crawl_Reference_tracks.pdf"), width = 14, height = 7)
  for (x in pl$tracks) print(x)
  invisible(grDevices::dev.off())
  ggplot2::ggsave(file.path(outdir, "genome_crawl_Reference_summary.pdf"), pl$summary, width = 14, height = 8)
  ggplot2::ggsave(file.path(outdir, "genome_crawl_Reference_summary.png"), pl$summary, width = 14, height = 8, dpi = 200, bg = "white")
  if (report_dir != "") {
    dir.create(report_dir, showWarnings = FALSE, recursive = TRUE)
    figs <- list(genome_crawl_fig1_genome = list(pl$summary, 14, 8),
                 genome_crawl_fig2_chr1_11_16 = list(pl$zoom, 11, 8),
                 genome_crawl_fig3_arm_scores = list(pl$arm_scores, 12, 9))
    figs <- figs[!vapply(figs, function(f) is.null(f[[1]]), TRUE)]
    for (f in names(figs)) for (ext in c("pdf", "png"))
      ggplot2::ggsave(file.path(report_dir, paste0(f, ".", ext)), figs[[f]][[1]], width = figs[[f]][[2]],
                      height = figs[[f]][[3]], dpi = 200, bg = "white")
  }

  if (requireNamespace("circlize", quietly = TRUE) && requireNamespace("ComplexHeatmap", quietly = TRUE)) {
    circos_figs <- list(genome_crawl_Reference_circos = "crawl")
    if (!is.null(scores) && !is.null(profiles)) circos_figs$genome_crawl_Reference_circos_samples <- "samples"
    for (f in names(circos_figs)) {
      grDevices::pdf(file.path(outdir, paste0(f, ".pdf")), width = 10, height = 10)
      plot_crawl_circos(result, circos_figs[[f]], scores, profiles); invisible(grDevices::dev.off())
      grDevices::png(file.path(outdir, paste0(f, ".png")), width = 10, height = 10, units = "in", res = 200)
      plot_crawl_circos(result, circos_figs[[f]], scores, profiles); invisible(grDevices::dev.off())
    }
    if (report_dir != "") {
      report_name <- c(genome_crawl_Reference_circos = "genome_crawl_fig4_circos",
                       genome_crawl_Reference_circos_samples = "genome_crawl_fig5_circos_samples")[names(circos_figs)]
      for (f in names(report_name)) for (ext in c("pdf", "png"))
        file.copy(file.path(outdir, paste0(f, ".", ext)), file.path(report_dir, paste0(report_name[[f]], ".", ext)),
                  overwrite = TRUE)
    }
  } else {
    message("circlize and ComplexHeatmap not installed: skipping the circos figures.")
  }
  invisible(outdir)
}

utils::globalVariables(c("signed_fry", "arm", "group", "weighted_logFC", "lab", "score", "lo", "hi",
                         "pct", "pct_high", "pct_low", "sample_type"))
