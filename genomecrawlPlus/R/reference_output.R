# Outputs of 06_genome_crawl_Reference.R: its CSV/RDS outputs, "Plots" and
# "Circos views" sections, unchanged apart from reading their inputs from the
# result objects. Nothing is drawn or written unless one of these is called.

# colours as in the script (script 05's): comparison colours and the fold-change ramp
ref_cmp_cols <- c(Primary = "#2a78d6", Recurrent = "#eb6834", Metastatic = "#1baf7a", Normal = "#eda100")
ref_dir_cols <- c(Up = "#F79830", Down = "#1B5F83")   # higher / lower in group than in fetal kidney
ref_fc_cols  <- c(low = "#1B5F83", mid = "white", high = "#F79830")

#' Plot the reference genome crawl
#'
#' The script's ggplot figures: per comparison, the SG track over the signed
#' fry track (`tracks`); SG log2FC along the genome for all comparisons with
#' the arm heatmap (`summary`); a close-up of chosen chromosomes (`zoom`); and,
#' when `scores` is given, the per-sample arm scores with the percentage of
#' samples outside the reference range (`arm_scores`). Labels say "fetal
#' kidney" as in the script, where the reference was fetal kidney.
#'
#' @param result A `genome_crawl_reference` result.
#' @param scores Optional output of [arm_scores()].
#' @param group_colours Colours of the sample groups in the arm-score plot;
#'   the script's colours by default.
#' @param zoom_chr Chromosomes of the close-up (the script's 1, 11, 16).
#' @param score_arms Arms in the arm-score plot (the script's six, those
#'   present).
#' @return A named list of ggplot / patchwork objects.
#' @export
plot_crawl_reference <- function(result, scores = NULL, group_colours = ref_cmp_cols,
                                 zoom_chr = c("chr1", "chr11", "chr16"),
                                 score_arms = c("1q", "6p", "12q", "18q", "11p", "16q")) {
  stopifnot(inherits(result, "genome_crawl_reference"))
  p <- result$params; res <- result$comparisons; groups <- result$groups
  sample_type <- result$sample_type; chr_levels <- result$chr_levels; arms <- result$arms
  CENTROMERE_MB <- result$centromeres
  dir_cols <- ref_dir_cols; fc_cols <- ref_fc_cols; cmp_cols <- group_colours
  plot_layout <- patchwork::plot_layout

  theme_crawl <- ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(panel.spacing = grid::unit(1, "pt"), strip.placement = "outside",
          strip.text = ggplot2::element_text(size = 8, colour = "#52514e"),
          axis.text.x = ggplot2::element_blank(), panel.grid.minor = ggplot2::element_blank(), panel.grid.major.x = ggplot2::element_blank(),
          panel.border = ggplot2::element_rect(fill = NA, colour = "#e6e5e1"),
          plot.title = ggplot2::element_text(face = "bold"), legend.position = "top")
  chr_facet <- ggplot2::facet_grid(. ~ chr, scales = "free_x", space = "free_x", switch = "x",
                          labeller = ggplot2::labeller(chr = function(x) sub("^chr", "", x)))
  fct_chr <- function(d) { d$chr <- factor(as.character(d$chr), levels = chr_levels); d }

  # Per comparison: genes + SG curve, then signed fry track
  tracks <- list()
  for (grp in groups) {
    gt  <- fct_chr(res[[grp]]$genes)
    win <- fct_chr(res[[grp]]$windows)
    rg  <- res[[grp]]$regions
    region_layer <- if (!is.null(rg) && nrow(rg))
      ggplot2::geom_rect(data = fct_chr(rg), ggplot2::aes(xmin = start / 1e6, xmax = end / 1e6, ymin = -Inf, ymax = Inf, fill = direction),
                alpha = 0.15, inherit.aes = FALSE)
    win$signed_fry <- -log10(win$fry_PValue) * ifelse(win$fry_Direction == "Up", 1, -1)
    dir_scales <- list(ggplot2::scale_colour_manual(values = dir_cols, limits = names(dir_cols), name = NULL,
                                           labels = c(Up = paste("Higher in", grp), Down = "Higher in fetal kidney")),
                       ggplot2::scale_fill_manual(values = dir_cols, limits = names(dir_cols), guide = "none"))
    p1 <- ggplot2::ggplot() + region_layer +
      ggplot2::geom_point(data = gt, ggplot2::aes(mid / 1e6, logFC), size = 0.2, alpha = 0.2, colour = "grey45") +
      ggplot2::geom_hline(yintercept = 0, linewidth = 0.3, colour = "#52514e") +
      ggplot2::geom_line(data = win, ggplot2::aes(center / 1e6, sg_logFC), colour = "#2b2a28", linewidth = 0.5) +
      ggplot2::geom_point(data = win[win$significant, ], ggplot2::aes(center / 1e6, sg_logFC, colour = direction), size = 0.9) +
      ggplot2::coord_cartesian(ylim = c(-1, 1) * max(1.5, stats::quantile(abs(gt$logFC), 0.99))) +
      chr_facet + dir_scales + theme_crawl +
      ggplot2::labs(x = NULL, y = sprintf("log2 FC (%s / fetal kidney)", grp),
           title = sprintf("%s vs fetal kidney: Savitzky-Golay genome crawl", grp),
           subtitle = sprintf("%d %s vs %d Reference samples, %d genes. Grey: genes. Line: SG log2 FC (%.0f Mb window, degree %d). Points: fry FDR < %g and |SG log2 FC| >= %g. Shaded: merged regions",
                              sum(sample_type == grp), grp, sum(sample_type == p$reference), nrow(gt),
                              p$window_size / 1e6, p$sg_degree, p$fdr_cutoff, p$min_abs_sg_lfc))
    p2 <- ggplot2::ggplot(win, ggplot2::aes(center / 1e6, signed_fry)) + region_layer +
      ggplot2::geom_hline(yintercept = 0, linewidth = 0.3, colour = "#52514e") +
      ggplot2::geom_line(colour = "grey35", linewidth = 0.4) +
      ggplot2::geom_point(data = win[win$significant, ], ggplot2::aes(colour = direction), size = 0.9) +
      chr_facet + dir_scales + theme_crawl + ggplot2::theme(legend.position = "none") +
      ggplot2::labs(x = "Genomic position (by chromosome)", y = "signed -log10 P (fry)")
    tracks[[grp]] <- p1 / p2 + plot_layout(heights = c(2, 1))
  }

  # Summary: SG log2FC along the genome for every comparison, and arm-level heatmap
  all_win <- fct_chr(do.call(rbind, lapply(groups, function(g) cbind(group = g, res[[g]]$windows))))
  all_win$group <- factor(all_win$group, levels = groups)
  s1 <- ggplot2::ggplot(all_win, ggplot2::aes(center / 1e6, sg_logFC)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = 0.3, colour = "#52514e") +
    ggplot2::geom_line(linewidth = 0.4, colour = "#2b2a28") +
    ggplot2::geom_point(data = all_win[all_win$significant, ], ggplot2::aes(colour = direction), size = 0.6) +
    ggplot2::facet_grid(group ~ chr, scales = "free_x", space = "free_x", switch = "x",
               labeller = ggplot2::labeller(chr = function(x) sub("^chr", "", x))) +
    ggplot2::coord_cartesian(ylim = c(-1.5, 1.5)) + theme_crawl +
    ggplot2::scale_colour_manual(values = dir_cols, limits = names(dir_cols), name = NULL,
                        labels = c(Up = "Higher in group", Down = "Higher in fetal kidney")) +
    ggplot2::labs(x = NULL, y = "SG log2 FC (group / fetal kidney)",
         title = "Regional expression relative to fetal kidney",
         subtitle = sprintf("Savitzky-Golay smoothed log2 FC, %.0f Mb window, degree %d. Points: fry FDR < %g and |SG log2 FC| >= %g",
                            p$window_size / 1e6, p$sg_degree, p$fdr_cutoff, p$min_abs_sg_lfc))
  arms_pl <- arms
  arms_pl$arm   <- factor(arms_pl$arm, levels = unique(arms$arm[order(match(arms$chr, chr_levels), arms$arm)]))
  arms_pl$group <- factor(arms_pl$group, levels = rev(groups))
  arms_pl$lab   <- ifelse(arms_pl$fry_FDR < p$fdr_cutoff & abs(arms_pl$weighted_logFC) >= p$min_abs_sg_lfc / 2, "*", "")
  lim <- max(abs(arms_pl$weighted_logFC))
  s2 <- ggplot2::ggplot(arms_pl, ggplot2::aes(arm, group, fill = weighted_logFC)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.5) +
    ggplot2::geom_text(ggplot2::aes(label = lab), size = 3.5, colour = "#2b2a28", vjust = 0.75) +
    ggplot2::scale_fill_gradient2(low = fc_cols[["low"]], mid = fc_cols[["mid"]], high = fc_cols[["high"]],
                         limits = c(-lim, lim), name = "Weighted mean\nlog2 FC") +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1, size = 7), panel.grid = ggplot2::element_blank(),
          plot.title = ggplot2::element_text(face = "bold")) +
    ggplot2::labs(x = "Chromosome arm", y = NULL, title = "Chromosome arms",
         subtitle = sprintf("* fry FDR < %g and |weighted log2 FC| >= %g", p$fdr_cutoff, p$min_abs_sg_lfc / 2))
  summary_plot <- s1 / s2 + plot_layout(heights = c(1.4, 1))

  # Close-up of chromosomes 1, 11 and 16 (1q gain, 11p and 16q loss are the
  # recurrent arm-level changes in Wilms tumour)
  zoom_df <- function(part, cols) do.call(rbind, lapply(groups, function(g) {
    d <- res[[g]][[part]]; d <- d[d$chr %in% zoom_chr, cols]; d$group <- g; d }))
  zg <- zoom_df("genes", c("chr", "mid", "logFC"))
  zw <- zoom_df("windows", c("chr", "center", "sg_logFC", "significant", "direction"))
  cen <- data.frame(chr = zoom_chr, cen = CENTROMERE_MB[zoom_chr])
  fz <- function(d) {
    d$chr <- factor(d$chr, levels = zoom_chr, labels = paste("Chromosome", sub("chr", "", zoom_chr)))
    if (!is.null(d$group)) d$group <- factor(d$group, levels = groups)
    d
  }
  zg <- fz(zg); zw <- fz(zw); cen <- fz(cen)
  zoom_plot <- ggplot2::ggplot() +
    ggplot2::geom_point(data = zg, ggplot2::aes(mid / 1e6, logFC), size = 0.3, alpha = 0.25, colour = "grey45") +
    ggplot2::geom_vline(data = cen, ggplot2::aes(xintercept = cen), linetype = 2, linewidth = 0.3, colour = "grey55") +
    ggplot2::geom_hline(yintercept = 0, linewidth = 0.3, colour = "#52514e") +
    ggplot2::geom_line(data = zw, ggplot2::aes(center / 1e6, sg_logFC), colour = "#2b2a28", linewidth = 0.5) +
    ggplot2::geom_point(data = zw[zw$significant, ], ggplot2::aes(center / 1e6, sg_logFC, colour = direction), size = 1) +
    ggplot2::facet_grid(group ~ chr, scales = "free_x", space = "free_x") +
    ggplot2::coord_cartesian(ylim = c(-1.5, 1.5)) +
    ggplot2::scale_colour_manual(values = dir_cols, limits = names(dir_cols), name = NULL,
                        labels = c(Up = "Higher in group", Down = "Higher in fetal kidney")) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), panel.border = ggplot2::element_rect(fill = NA, colour = "#e6e5e1"),
          legend.position = "top", plot.title = ggplot2::element_text(face = "bold")) +
    ggplot2::labs(x = "Position (Mb, hg38)", y = "log2 FC (group / fetal kidney)",
         title = "Chromosomes 1, 11 and 16",
         subtitle = "Grey: genes. Line: SG log2 FC. Points: significant windows. Dashed: centromere")

  out <- list(tracks = tracks, summary = summary_plot, zoom = zoom_plot)
  if (is.null(scores)) return(out)

  # Per-sample arm scores for the arms that differ most between tumours and fetal kidney
  sc <- scores$scores; call_summary <- scores$call_summary; arm_levels <- scores$arm_levels
  ref_cols <- which(sample_type == p$reference); score_types <- c(p$reference, groups)
  score_arms <- intersect(score_arms, arm_levels)
  type_cols <- c(cmp_cols, stats::setNames("#e87ba4", p$reference))[score_types]
  sl <- data.frame(sample_type = factor(rep(sample_type, length(score_arms)), levels = score_types),
                   arm = factor(rep(score_arms, each = nrow(sc)), levels = score_arms),
                   score = as.vector(sc[, score_arms]))
  band <- data.frame(arm = factor(score_arms, levels = score_arms),
                     lo = colMeans(sc[ref_cols, score_arms]) - scores$score_sd * apply(sc[ref_cols, score_arms], 2, stats::sd),
                     hi = colMeans(sc[ref_cols, score_arms]) + scores$score_sd * apply(sc[ref_cols, score_arms], 2, stats::sd))
  a1 <- ggplot2::ggplot(sl, ggplot2::aes(sample_type, score)) +
    ggplot2::geom_rect(data = band, ggplot2::aes(xmin = -Inf, xmax = Inf, ymin = lo, ymax = hi), inherit.aes = FALSE,
              fill = "grey85", alpha = 0.6) +
    ggplot2::geom_hline(yintercept = 0, linewidth = 0.3, colour = "#52514e") +
    ggplot2::geom_jitter(ggplot2::aes(colour = sample_type), width = 0.25, size = 0.7, alpha = 0.7) +
    ggplot2::geom_boxplot(fill = NA, outlier.shape = NA, width = 0.55, linewidth = 0.35) +
    ggplot2::facet_wrap(~arm, nrow = 1) + ggplot2::scale_colour_manual(values = type_cols, guide = "none") +
    ggplot2::scale_x_discrete(labels = function(x) ifelse(x == p$reference, "Fetal", x)) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1), panel.grid.minor = ggplot2::element_blank(),
          panel.border = ggplot2::element_rect(fill = NA, colour = "#e6e5e1"), plot.title = ggplot2::element_text(face = "bold")) +
    ggplot2::labs(x = NULL, y = "Arm score (log2, vs fetal kidney)", title = "Per-sample arm scores",
         subtitle = sprintf("Grey band: fetal kidney mean +- %g SD", scores$score_sd))
  cs <- call_summary[call_summary$sample_type %in% groups, ]
  cs <- rbind(transform(cs, call = "High", pct = pct_high), transform(cs, call = "Low", pct = pct_low))
  cs$arm <- factor(cs$arm, levels = arm_levels)
  cs$sample_type <- factor(cs$sample_type, levels = rev(groups))
  cs$call <- factor(cs$call, levels = c("High", "Low"), labels = c("Score above fetal kidney range", "Score below fetal kidney range"))
  a2 <- ggplot2::ggplot(cs, ggplot2::aes(arm, sample_type)) +
    ggplot2::geom_tile(ggplot2::aes(fill = pct), colour = "white", linewidth = 0.5) +
    ggplot2::geom_text(ggplot2::aes(label = ifelse(pct >= 10, round(pct), "")), size = 2.6, colour = "#2b2a28") +
    ggplot2::facet_wrap(~call, ncol = 1) +
    ggplot2::scale_fill_gradient(low = "white", high = "#52514e", limits = c(0, 100), name = "% samples") +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1, size = 7), panel.grid = ggplot2::element_blank(),
          plot.title = ggplot2::element_text(face = "bold")) +
    ggplot2::labs(x = "Chromosome arm", y = NULL, title = "Samples outside the fetal kidney range",
         subtitle = "Numbers shown where >= 10%")
  out$arm_scores <- a1 / a2 + plot_layout(heights = c(1, 1.1))
  out
}
