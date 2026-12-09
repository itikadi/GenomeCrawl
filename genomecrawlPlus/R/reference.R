# genome_crawl_reference(), arm_scores(), crawl_sensitivity(), sample_profiles():
# the analysis of 06_genome_crawl_Reference.R, unchanged. Script-level code is
# wrapped in functions, the script's `params` are arguments with the same
# defaults, its Wilms-only inputs (file paths) are arguments, and nothing is
# written or plotted here. The per-comparison crawl() and sg_window() read the
# parameter list `p` exactly as the script's do; the sensitivity reruns pass a
# modified `p`, as the script's reassignment of the global `p` does.

#' hg38 centromere positions
#'
#' Centromere midpoints in Mb (UCSC centromere track, hg38) used by
#' `06_genome_crawl_Reference.R` to split chromosomes into p and q arms. The
#' order of this vector also sets the chromosome order (1..22, X), and
#' chromosomes missing from it are dropped.
#'
#' @return Named numeric vector (Mb), names `chr1` ... `chr22`, `chrX`.
#' @export
hg38_centromeres <- function() {
  c(chr1 = 123.4, chr2 = 93.9, chr3 = 90.9, chr4 = 50.0, chr5 = 48.8, chr6 = 59.8,
    chr7 = 60.1, chr8 = 45.2, chr9 = 43.0, chr10 = 39.8, chr11 = 53.4, chr12 = 35.5,
    chr13 = 17.7, chr14 = 17.2, chr15 = 19.0, chr16 = 36.8, chr17 = 25.1, chr18 = 18.5,
    chr19 = 26.2, chr20 = 28.1, chr21 = 12.0, chr22 = 15.0, chrX = 60.6)
}

#' Genome crawl of each group against a reference group
#'
#' The crawl of `06_genome_crawl_Reference.R` by Tobias K. Karakach
#' (github.com/itikadi/WilmTumorBenchmark), packaged without changes to what it
#' computes. For each group, the group's samples and the reference samples are
#' compared on a normalized log-scale matrix (VST, logCPM, batch-corrected
#' values): limma-trend per gene, then windows along each chromosome with a
#' Savitzky-Golay fit and `fry`, merged regions, and chromosome-arm tests.
#' log2FC = group - reference.
#'
#' @section How it works, per comparison:
#' \enumerate{
#'   \item Genes with mean expression >= `min_mean_expr` in either group are
#'     kept. limma-trend (`lmFit`, `eBayes(trend = TRUE)`) on `~ cond`; the SE
#'     of each log2FC is `sqrt(s2.post) * stdev.unscaled`, floored at its 5th
#'     percentile.
#'   \item Genes are ordered by chromosome (the order of `centromeres`) and
#'     midpoint.
#'   \item Windows of `window_size` bp every `step_size` bp from 0 to the last
#'     gene end (`"grid"`), or centred on every gene (`"gene"`). Per window: a
#'     weighted SG fit at the centre, dropping to degree 0 when the centre has
#'     fewer than 2 genes on one side; and `limma::fry` on the window's genes.
#'   \item A window is significant when fry FDR < `fdr_cutoff`, |SG log2FC| >=
#'     `min_abs_sg_lfc`, and SG and fry directions agree. Overlapping
#'     significant windows with the same direction are merged into regions.
#'   \item Chromosome arms (p/q from `centromeres`) with at least `min_genes`
#'     genes: mean, median and weighted mean log2FC, and `fry` on the arm's
#'     genes.
#' }
#'
#' @param expr Normalized log-scale expression, genes x samples, gene IDs as
#'   row names.
#' @param sample_type Group of each column of `expr`.
#' @param annotation Gene coordinates: a data frame with `gene_id` (or gene
#'   IDs as row names), `chr` (or `seqnames`), `start`, `end`.
#' @param reference Name of the reference group in `sample_type`.
#' @param groups Groups to compare with the reference: a character vector, or
#'   one comma-separated string as in the script.
#' @param artefacts Gene IDs to exclude (the script's artefact filter list).
#' @param gene_name Gene symbols, in the row order of `expr`; used for
#'   `top_genes` of regions. Defaults to the row names.
#' @param centromeres Named centromere positions in Mb; see
#'   [hg38_centromeres()].
#' @param min_mean_expr Keep genes with mean expression >= this in either
#'   group (6 in the script, for VST values).
#' @param window_size,step_size Window width and step in bp.
#' @param center_mode `"grid"` or `"gene"`.
#' @param sg_degree SG polynomial degree.
#' @param kernel `"uniform"` or `"tricube"`.
#' @param precision_weights Weight genes by 1 / SE(log2FC)^2.
#' @param min_genes Minimum genes per window and per arm; must exceed
#'   `sg_degree`.
#' @param chrom_regex Chromosomes to keep.
#' @param fdr_cutoff FDR cut-off.
#' @param min_abs_sg_lfc Minimum |SG log2FC| for a significant window.
#' @param score_sd,run_sensitivity,circos_step,sample_sg_degree Further
#'   parameters of the script, stored with the result and used by
#'   [arm_scores()], [crawl_sensitivity()] and [sample_profiles()].
#'
#' @return An object of class `genome_crawl_reference`: a list with
#'   `comparisons` (per group: `genes`, `windows`, `regions`, `arms`),
#'   `regions` and `arms` (all comparisons, as the script's
#'   `regions_Reference.csv` and `arms_Reference.csv`), `params`, and the
#'   filtered inputs used by the other functions.
#' @seealso [arm_scores()], [crawl_sensitivity()], [sample_profiles()],
#'   [write_crawl_reference()], [plot_crawl_reference()], [plot_crawl_circos()]
#' @export
genome_crawl_reference <- function(expr, sample_type, annotation,
                                   reference         = "Reference",
                                   groups            = "Primary,Recurrent,Metastatic,Normal",
                                   artefacts         = NULL,
                                   gene_name         = NULL,
                                   centromeres       = hg38_centromeres(),
                                   min_mean_expr     = 6,
                                   window_size       = 10e6,
                                   step_size         = 1e6,
                                   center_mode       = "grid",
                                   sg_degree         = 2,
                                   kernel            = "uniform",
                                   precision_weights = TRUE,
                                   min_genes         = 10,
                                   chrom_regex       = "^chr([0-9]+|X)$",
                                   fdr_cutoff        = 0.05,
                                   min_abs_sg_lfc    = 0.25,
                                   score_sd          = 3,
                                   run_sensitivity   = TRUE,
                                   circos_step       = 2e6,
                                   sample_sg_degree  = 0) {
  p <- list(reference = reference, groups = paste(groups, collapse = ","),
            min_mean_expr = min_mean_expr, window_size = window_size, step_size = step_size,
            center_mode = center_mode, sg_degree = sg_degree, kernel = kernel,
            precision_weights = precision_weights, min_genes = min_genes,
            chrom_regex = chrom_regex, fdr_cutoff = fdr_cutoff, min_abs_sg_lfc = min_abs_sg_lfc,
            score_sd = score_sd, run_sensitivity = run_sensitivity,
            circos_step = circos_step, sample_sg_degree = sample_sg_degree)
  stopifnot(p$center_mode %in% c("grid", "gene"), p$kernel %in% c("uniform", "tricube"),
            p$sg_degree >= 0, p$min_genes > p$sg_degree, p$window_size > 0, p$step_size > 0)
  groups <- trimws(strsplit(p$groups, ",")[[1]])

  # ---- Load inputs -------------------------------------------------------------
  E <- as.matrix(expr)
  sample_type <- as.character(sample_type)
  if (length(sample_type) != ncol(E)) stop("sample_type must have one entry per column of expr")
  missing_groups <- setdiff(c(p$reference, groups), sample_type)
  if (length(missing_groups)) stop("Sample types not in expression file: ", paste(missing_groups, collapse = ", "))
  if (is.null(gene_name)) gene_name <- rownames(E)

  ann <- as_reference_annotation(annotation)
  ann <- ann[grepl(p$chrom_regex, ann$chr), ]
  ann$mid <- (ann$start + ann$end) / 2

  keep_gene <- !rownames(E) %in% artefacts & rownames(E) %in% ann$gene_id
  message(sprintf("%d genes in expression file; %d removed as artefacts (script 01); %d off %s or unplaced",
                  nrow(E), sum(rownames(E) %in% artefacts),
                  sum(!rownames(E) %in% ann$gene_id & !rownames(E) %in% artefacts), p$chrom_regex))
  E0 <- E
  E <- E[keep_gene, ]
  gene_name <- stats::setNames(gene_name[match(rownames(E), rownames(E0))], rownames(E))

  ctx <- list(E = E, sample_type = sample_type, ann = ann, gene_name = gene_name,
              centromeres = centromeres, groups = groups,
              chr_levels = names(centromeres)[names(centromeres) %in% ann$chr])

  res <- lapply(stats::setNames(groups, groups), ref_crawl, ctx = ctx, p = p)

  regions <- do.call(rbind, lapply(res, `[[`, "regions"))
  arms    <- do.call(rbind, lapply(res, `[[`, "arms"))
  if (is.null(regions)) regions <- data.frame(comparison = character())
  rownames(regions) <- rownames(arms) <- NULL

  structure(c(list(comparisons = res, regions = regions, arms = arms, params = p), ctx),
            class = "genome_crawl_reference")
}

# Accept the script's DGEList$genes layout (gene IDs as row names, seqnames)
# or a plain gene_id / chr / start / end table.
as_reference_annotation <- function(a) {
  a  <- as.data.frame(a, stringsAsFactors = FALSE)
  id <- if ("gene_id" %in% names(a)) as.character(a$gene_id) else rownames(a)
  ch <- if ("chr" %in% names(a)) a$chr else a$seqnames
  if (is.null(id) || is.null(ch) || is.null(a$start) || is.null(a$end))
    stop("annotation needs gene_id (or row names), chr (or seqnames), start, end")
  data.frame(gene_id = id, chr = as.character(ch), start = a$start, end = a$end,
             stringsAsFactors = FALSE)
}

arm_of_ctx <- function(ctx) {
  CENTROMERE_MB <- ctx$centromeres
  function(chr, mid) paste0(sub("^chr", "", chr), ifelse(mid / 1e6 < CENTROMERE_MB[chr], "p", "q"))
}

# ---- Savitzky-Golay local polynomial (script 06) ------------------------------
# x is position scaled to [-1, 1] within the window; returns the fit at x = 0.
ref_sg_window <- function(x, yv, se, degree, p) {
  n <- length(yv)
  k <- if (p$kernel == "tricube") (1 - pmin(abs(x), 1)^3)^3 else rep(1, n)
  w <- k * (if (p$precision_weights) 1 / se^2 else 1)
  # A centre with < 2 genes on one side (chromosome ends, centromeres, gene
  # deserts) would make the polynomial extrapolate: use the weighted mean there.
  if (min(sum(x < 0), sum(x > 0)) < 2) degree <- 0
  deg <- min(degree, length(unique(x[k > 0])) - 1)
  repeat {
    X <- outer(x, 0:deg, "^")
    A <- crossprod(X, X * w)
    if (deg == 0 || rcond(A) > 1e-10) break
    deg <- deg - 1
  }
  Ainv  <- solve(A)
  beta  <- Ainv %*% crossprod(X, w * yv)
  resid <- yv - drop(X %*% beta)
  # Sandwich variance with Var(logFC_i) = se_i^2, inflated by any extra
  # gene-to-gene heterogeneity (quasi-likelihood style dispersion phi >= 1).
  V   <- Ainv %*% crossprod(X, X * (w^2 * se^2)) %*% Ainv
  df  <- sum(k > 0) - (deg + 1)
  phi <- if (df > 0) max(1, sum(k * resid^2 / se^2) / df) else 1
  c(est = beta[1], se = sqrt(V[1, 1] * phi),
    slope = if (deg >= 1) beta[2] else NA, degree = deg, phi = phi)
}

# ---- One comparison (the script's crawl(), unchanged) -------------------------
ref_crawl <- function(grp, ctx, p) {
  E <- ctx$E; sample_type <- ctx$sample_type; ann <- ctx$ann; gene_name <- ctx$gene_name
  chr_levels <- ctx$chr_levels; arm_of <- arm_of_ctx(ctx)
  sg_window <- function(x, yv, se, degree) ref_sg_window(x, yv, se, degree, p)

  message(sprintf("\n---- %s vs %s ----", grp, p$reference))
  cols <- which(sample_type %in% c(p$reference, grp))
  cond <- factor(sample_type[cols], levels = c(p$reference, grp))
  Eg   <- E[, cols]
  expr_ok <- pmax(rowMeans(Eg[, cond == p$reference]), rowMeans(Eg[, cond == grp])) >= p$min_mean_expr
  Eg   <- Eg[expr_ok, ]
  des  <- stats::model.matrix(~cond)

  # 1. gene level
  fit <- limma::eBayes(limma::lmFit(Eg, des), trend = TRUE)
  tt  <- limma::topTable(fit, coef = 2, number = Inf, sort.by = "none")
  se  <- sqrt(fit$s2.post) * fit$stdev.unscaled[, 2]
  gt  <- data.frame(gene_id = rownames(Eg), gene_name = gene_name[rownames(Eg)],
                    ann[match(rownames(Eg), ann$gene_id), c("chr", "start", "end", "mid")],
                    logFC = tt$logFC, SE_logFC = pmax(se, stats::quantile(se, 0.05)), AveExpr = tt$AveExpr,
                    t = tt$t, P.Value = tt$P.Value, adj.P.Val = tt$adj.P.Val, row.names = NULL)
  gt$chr <- factor(gt$chr, levels = chr_levels)
  gt  <- gt[order(gt$chr, gt$mid), ]
  gt$arm <- arm_of(as.character(gt$chr), gt$mid)
  message(sprintf("%d %s vs %d %s; %d genes tested (mean VST >= %g in either group), %d at adj.P < %g",
                  sum(cond == grp), grp, sum(cond == p$reference), p$reference, nrow(gt),
                  p$min_mean_expr, sum(gt$adj.P.Val < p$fdr_cutoff), p$fdr_cutoff))
  row_in_Eg <- match(gt$gene_id, rownames(Eg))

  # 3. windows
  half <- p$window_size / 2
  win <- list(); idx <- list()
  for (ch in chr_levels) {
    g    <- which(gt$chr == ch)
    mids <- gt$mid[g]
    L    <- max(gt$end[g])
    centers <- if (p$center_mode == "gene") mids else seq(0, L, by = p$step_size)
    lo <- findInterval(centers - half, mids, left.open = TRUE) + 1L
    hi <- findInterval(centers + half, mids, left.open = TRUE)
    n  <- pmax(hi - lo + 1L, 0L)
    ok <- n >= p$min_genes
    if (!any(ok)) next
    win[[ch]] <- data.frame(chr = ch, center = centers[ok], start = pmax(0, centers[ok] - half),
                            end = pmin(L, centers[ok] + half), n_genes = n[ok])
    idx <- c(idx, Map(function(l, h) g[l:h], lo[ok], hi[ok]))
  }
  win <- do.call(rbind, win)
  rownames(win) <- NULL
  win$window_id <- sprintf("%s:%.0f-%.0f", win$chr, win$start, win$end)
  if (p$center_mode == "gene") win$window_id <- paste0(win$window_id, "@", round(win$center))
  names(idx) <- win$window_id
  win$arm <- arm_of(win$chr, win$center)

  # 3a. SG
  sg <- t(vapply(seq_len(nrow(win)), function(i) {
    ii <- idx[[i]]
    sg_window((gt$mid[ii] - win$center[i]) / half, gt$logFC[ii], gt$SE_logFC[ii], p$sg_degree)
  }, numeric(5)))
  win$sg_logFC        <- sg[, "est"]
  win$sg_SE           <- sg[, "se"]
  win$sg_slope_per_Mb <- sg[, "slope"] / half * 1e6
  win$sg_degree_used  <- sg[, "degree"]
  win$sg_phi          <- sg[, "phi"]
  win$sg_PValue       <- 2 * stats::pnorm(-abs(win$sg_logFC / win$sg_SE))
  win$sg_FDR          <- stats::p.adjust(win$sg_PValue, "BH")
  win$mean_logFC      <- vapply(idx, function(ii) mean(gt$logFC[ii]), 0)
  win$n_DE_up         <- vapply(idx, function(ii) sum(gt$adj.P.Val[ii] < p$fdr_cutoff & gt$logFC[ii] > 0), 0L)
  win$n_DE_down       <- vapply(idx, function(ii) sum(gt$adj.P.Val[ii] < p$fdr_cutoff & gt$logFC[ii] < 0), 0L)

  # 3b. fry
  fr <- limma::fry(Eg, index = lapply(idx, function(ii) row_in_Eg[ii]), design = des, contrast = 2, sort = "none")
  win$fry_Direction    <- fr$Direction
  win$fry_PValue       <- fr$PValue
  win$fry_FDR          <- fr$FDR
  win$fry_FDR_Mixed    <- fr$FDR.Mixed

  # 4. significant windows -> regions
  win$direction <- ifelse(win$sg_logFC > 0, "Up", "Down")
  win$significant <- win$fry_FDR < p$fdr_cutoff & abs(win$sg_logFC) >= p$min_abs_sg_lfc &
                     win$fry_Direction == win$direction
  ws <- win[win$significant, ]
  ws <- ws[order(factor(ws$chr, levels = chr_levels), ws$direction, ws$start), ]
  run_id <- integer(nrow(ws)); reach <- -Inf
  for (i in seq_len(nrow(ws))) {
    new_run <- i == 1 || ws$chr[i] != ws$chr[i - 1] || ws$direction[i] != ws$direction[i - 1] || ws$start[i] > reach
    run_id[i] <- if (i == 1) 1L else run_id[i - 1] + new_run
    reach <- if (new_run) ws$end[i] else max(reach, ws$end[i])
  }
  regions <- do.call(rbind, lapply(unique(run_id), function(r) {
    s  <- ws[run_id == r, ]
    gi <- unique(unlist(idx[s$window_id]))
    top <- gi[order(-abs(gt$logFC[gi]) * (sign(gt$logFC[gi]) == ifelse(s$direction[1] == "Up", 1, -1)))][1:min(5, length(gi))]
    data.frame(comparison = paste(grp, "vs", p$reference), chr = s$chr[1], start = min(s$start), end = max(s$end),
               arms = paste(unique(arm_of(s$chr[1], gt$mid[gi])), collapse = ","),
               direction = s$direction[1], n_windows = nrow(s), n_genes = length(gi),
               min_fry_FDR = min(s$fry_FDR), peak_sg_logFC = s$sg_logFC[which.max(abs(s$sg_logFC))],
               mean_gene_logFC = mean(gt$logFC[gi]),
               top_genes = paste(gt$gene_name[top], collapse = ","))
  }))

  # 5. arms
  arm_idx <- split(seq_len(nrow(gt)), factor(gt$arm, levels = unique(gt$arm)))
  arm_idx <- arm_idx[lengths(arm_idx) >= p$min_genes]
  fa <- limma::fry(Eg, index = lapply(arm_idx, function(ii) row_in_Eg[ii]), design = des, contrast = 2, sort = "none")
  arms <- data.frame(comparison = paste(grp, "vs", p$reference), group = grp, arm = names(arm_idx),
                     chr = gt$chr[vapply(arm_idx, `[`, 0L, 1)], n_genes = lengths(arm_idx),
                     mean_logFC = vapply(arm_idx, function(ii) mean(gt$logFC[ii]), 0),
                     median_logFC = vapply(arm_idx, function(ii) stats::median(gt$logFC[ii]), 0),
                     weighted_logFC = t(vapply(arm_idx, function(ii)
                       sg_window(rep(0, length(ii)), gt$logFC[ii], gt$SE_logFC[ii], 0), numeric(5)))[, "est"],
                     fry_Direction = fa$Direction, fry_PValue = fa$PValue, fry_FDR = fa$FDR, row.names = NULL)

  # SG curve interpolated back onto genes
  gt$sg_logFC_at_gene <- NA_real_
  for (ch in unique(win$chr)) {
    w <- win[win$chr == ch, ]; gi <- which(gt$chr == ch)
    gt$sg_logFC_at_gene[gi] <- stats::approx(w$center, w$sg_logFC, xout = gt$mid[gi], rule = 2, ties = mean)$y
  }

  message(sprintf("%d windows; fry FDR < %g: %d; significant (also |SG log2FC| >= %g, same direction): %d up, %d down; %d regions",
                  nrow(win), p$fdr_cutoff, sum(win$fry_FDR < p$fdr_cutoff), p$min_abs_sg_lfc,
                  sum(win$significant & win$direction == "Up"), sum(win$significant & win$direction == "Down"),
                  if (is.null(regions)) 0L else nrow(regions)))
  list(genes = gt, windows = win, regions = regions, arms = arms)
}

#' Per-sample chromosome-arm scores
#'
#' The script's per-sample arm scores. Each sample gets a score per arm: the
#' mean over the arm's genes of expression minus the reference median of that
#' gene (leave-one-out for the reference samples themselves), after centring
#' each sample on its genome-wide median. A sample is called `"High"` /
#' `"Low"` for an arm when its score lies beyond the reference mean +-
#' `score_sd` SD. Genes with overall mean expression >= `min_mean_expr` are
#' used, and arms tested in the crawl with at least `min_genes` such genes.
#'
#' @param result A `genome_crawl_reference` result.
#' @param score_sd SDs from the reference mean for a call; defaults to the
#'   value stored in `result`.
#' @param batch Optional batch label per sample, written as a column of
#'   `per_sample` as the script does.
#' @return A list: `scores` (samples x arms), `score_z`, `calls`,
#'   `per_sample` (the script's `arm_scores_per_sample.csv`), `call_summary`
#'   (`arm_score_calls_summary.csv`), and `D`, `score_genes`, `arm_levels`
#'   used by [sample_profiles()] and the plots.
#' @export
arm_scores <- function(result, score_sd = result$params$score_sd, batch = NULL) {
  stopifnot(inherits(result, "genome_crawl_reference"))
  p <- result$params; p$score_sd <- score_sd
  E <- result$E; ann <- result$ann; sample_type <- result$sample_type
  groups <- result$groups; arms <- result$arms
  arm_of <- arm_of_ctx(result)

  score_genes <- rownames(E)[rowMeans(E) >= p$min_mean_expr]
  score_arm   <- arm_of(ann$chr[match(score_genes, ann$gene_id)], ann$mid[match(score_genes, ann$gene_id)])
  ref_cols    <- which(sample_type == p$reference)
  D <- E[score_genes, ] - apply(E[score_genes, ref_cols], 1, stats::median)
  for (j in ref_cols) D[, j] <- E[score_genes, j] - apply(E[score_genes, setdiff(ref_cols, j)], 1, stats::median)
  D <- sweep(D, 2, apply(D, 2, stats::median))
  arm_levels <- unique(arms$arm)
  arm_levels <- arm_levels[arm_levels %in% names(which(table(score_arm) >= p$min_genes))]
  scores   <- sapply(arm_levels, function(a) colMeans(D[score_arm == a, , drop = FALSE]))
  score_z  <- sweep(sweep(scores, 2, colMeans(scores[ref_cols, ])), 2, apply(scores[ref_cols, ], 2, stats::sd), "/")
  calls    <- ifelse(score_z > p$score_sd, "High", ifelse(score_z < -p$score_sd, "Low", ""))
  # the script always has a batch column (ex$batch); here it is optional
  id_cols <- list(sample = colnames(E), sample_type = sample_type)
  if (!is.null(batch)) id_cols$batch <- batch
  per_sample <- do.call(data.frame, c(id_cols, list(round(scores, 4), check.names = FALSE)))
  score_types <- c(p$reference, groups)
  call_summary <- do.call(rbind, lapply(score_types, function(s) data.frame(
    sample_type = s, n = sum(sample_type == s), arm = arm_levels,
    ref_mean = colMeans(scores[ref_cols, ]), ref_sd = apply(scores[ref_cols, ], 2, stats::sd),
    median_score = apply(scores[sample_type == s, , drop = FALSE], 2, stats::median),
    pct_high = 100 * colMeans(calls[sample_type == s, , drop = FALSE] == "High"),
    pct_low  = 100 * colMeans(calls[sample_type == s, , drop = FALSE] == "Low"), row.names = NULL)))
  list(scores = scores, score_z = score_z, calls = calls, per_sample = per_sample,
       call_summary = call_summary, D = D, score_genes = score_genes, arm_levels = arm_levels,
       score_sd = p$score_sd)
}

#' Sensitivity of the crawl to its window settings
#'
#' The script's sensitivity analysis: the crawl is rerun with one setting
#' changed at a time and compared with the main run: correlation of the SG
#' curve at the genes (`r_SG`), significant windows, regions, overlap
#' (Jaccard, in bp) of the significant regions in each direction, and the
#' fraction of a target arm (1q by default, as in the script) covered by
#' regions higher in the group.
#'
#' @param result A `genome_crawl_reference` result.
#' @param variants Named list of parameter changes; the default is the
#'   script's six.
#' @param target_arm Arm for the coverage column, e.g. `"1q"` (the script's
#'   `frac_1q_up`). For a q arm the range is centromere to last gene end; for
#'   a p arm, 1 to centromere.
#' @return A data frame, the script's `sensitivity.csv`.
#' @export
crawl_sensitivity <- function(result,
                              variants = list("5 Mb window" = list(window_size = 5e6), "20 Mb window" = list(window_size = 20e6),
                                              "degree 0 (moving mean)" = list(sg_degree = 0), "degree 3" = list(sg_degree = 3),
                                              "tricube kernel" = list(kernel = "tricube"), "gene-centred windows" = list(center_mode = "gene")),
                              target_arm = "1q") {
  stopifnot(inherits(result, "genome_crawl_reference"))
  res <- result$comparisons; groups <- result$groups; chr_levels <- result$chr_levels
  ann <- result$ann; CENTROMERE_MB <- result$centromeres
  GRanges <- GenomicRanges::GRanges; IRanges <- IRanges::IRanges; width <- IRanges::width

  # all ranges share the same chromosome levels, so set operations do not warn
  region_ranges <- function(rg, dir) {
    if (is.null(rg) || !any(rg$direction == dir)) rg <- data.frame(chr = character(), start = numeric(), end = numeric())
    else rg <- rg[rg$direction == dir, ]
    GenomicRanges::reduce(GRanges(factor(rg$chr, levels = chr_levels), IRanges(rg$start + 1, rg$end)))
  }
  jaccard <- function(a, b) {
    u <- sum(width(GenomicRanges::union(a, b)))
    if (u == 0) NA else sum(width(GenomicRanges::intersect(a, b))) / u
  }
  t_chr <- paste0("chr", sub("[pq]$", "", target_arm))
  arm_1q <- if (grepl("q$", target_arm))
    GRanges(factor(t_chr, levels = chr_levels), IRanges(CENTROMERE_MB[[t_chr]] * 1e6, max(ann$end[ann$chr == t_chr])))
  else
    GRanges(factor(t_chr, levels = chr_levels), IRanges(1, CENTROMERE_MB[[t_chr]] * 1e6))
  frac_col <- paste0("frac_", target_arm, "_up")
  compare_runs <- function(r0, r1, variant, grp) {
    m <- match(r0$genes$gene_id, r1$genes$gene_id)
    up1 <- region_ranges(r1$regions, "Up")
    out <- data.frame(variant = variant, group = grp,
               r_SG = stats::cor(r0$genes$sg_logFC_at_gene, r1$genes$sg_logFC_at_gene[m], use = "complete.obs"),
               sig_windows = sum(r1$windows$significant),
               regions = if (is.null(r1$regions)) 0L else nrow(r1$regions),
               jaccard_up = jaccard(region_ranges(r0$regions, "Up"), up1),
               jaccard_down = jaccard(region_ranges(r0$regions, "Down"), region_ranges(r1$regions, "Down")),
               frac = sum(width(GenomicRanges::intersect(up1, arm_1q))) / width(arm_1q))
    names(out)[names(out) == "frac"] <- frac_col
    out
  }
  sens <- lapply(groups, function(g) compare_runs(res[[g]], res[[g]], "main run", g))
  p_main <- result$params
  for (v in names(variants)) {
    message("Sensitivity run: ", v)
    p <- utils::modifyList(p_main, variants[[v]])
    rv <- suppressMessages(lapply(stats::setNames(groups, groups), ref_crawl, ctx = result, p = p))
    sens <- c(sens, lapply(groups, function(g) compare_runs(res[[g]], rv[[g]], v, g)))
  }
  do.call(rbind, sens)
}

#' Per-sample smoothed profiles along the genome
#'
#' The values behind the script's per-sample circos (its `per_sample_SG.rds`):
#' each sample's expression relative to the reference (the arm-score values
#' `D`, capped at +-2) smoothed along the genome in windows of `window_size`
#' every `circos_step`, with genes weighted by 1 / their variance across
#' samples and SG degree `sample_sg_degree` (0, a weighted moving mean, by
#' default).
#'
#' @param result A `genome_crawl_reference` result.
#' @param scores The output of [arm_scores()] for `result`.
#' @return A list with `windows` (chr, start, end), `sg` (windows x samples)
#'   and `sample_type`.
#' @export
sample_profiles <- function(result, scores = arm_scores(result)) {
  stopifnot(inherits(result, "genome_crawl_reference"))
  p <- result$params; ann <- result$ann; chr_levels <- result$chr_levels
  E <- result$E; D <- scores$D; score_genes <- scores$score_genes

  sg_hat <- function(x, degree, w = rep(1, length(x))) {
    k <- w * if (p$kernel == "tricube") (1 - pmin(abs(x), 1)^3)^3 else 1
    if (min(sum(x < 0), sum(x > 0)) < 2) degree <- 0
    deg <- min(degree, length(unique(x[k > 0])) - 1)
    repeat {
      X <- outer(x, 0:deg, "^")
      A <- crossprod(X, X * k)
      if (deg == 0 || rcond(A) > 1e-10) break
      deg <- deg - 1
    }
    drop(solve(A, t(X * k))[1, ])
  }
  score_mid <- ann$mid[match(score_genes, ann$gene_id)]
  score_chr <- ann$chr[match(score_genes, ann$gene_id)]
  chr_len   <- tapply(ann$end, ann$chr, max)[chr_levels]
  gene_var  <- apply(D, 1, stats::var)
  gene_w    <- 1 / pmax(gene_var, stats::quantile(gene_var, 0.05))
  half <- p$window_size / 2
  circ_win <- list(); h_i <- h_j <- h_x <- list()
  for (ch in chr_levels) {
    g <- which(score_chr == ch); g <- g[order(score_mid[g])]
    for (cen in seq(p$circos_step / 2, chr_len[[ch]], by = p$circos_step)) {
      ii <- g[abs(score_mid[g] - cen) < half]
      if (length(ii) < p$min_genes) next
      n_win <- length(circ_win) + 1
      circ_win[[n_win]] <- data.frame(chr = ch, start = cen - p$circos_step / 2,
                                      end = min(cen + p$circos_step / 2, chr_len[[ch]]))
      h_i[[n_win]] <- rep(n_win, length(ii)); h_j[[n_win]] <- ii
      h_x[[n_win]] <- sg_hat((score_mid[ii] - cen) / half, p$sample_sg_degree, gene_w[ii])
    }
  }
  circ_win <- do.call(rbind, circ_win)
  H <- Matrix::sparseMatrix(i = unlist(h_i), j = unlist(h_j), x = unlist(h_x), dims = c(nrow(circ_win), length(score_genes)))
  D_cap <- D; D_cap[] <- pmax(-2, pmin(2, D))
  sample_sg <- as.matrix(H %*% D_cap)
  dimnames(sample_sg) <- list(sprintf("%s:%.0f-%.0f", circ_win$chr, circ_win$start, circ_win$end), colnames(E))
  list(windows = circ_win, sg = sample_sg, sample_type = result$sample_type)
}

#' @export
print.genome_crawl_reference <- function(x, ...) {
  res <- x$comparisons; groups <- x$groups; p <- x$params; regions <- x$regions
  cat("\n==== Genome crawl vs fetal kidney (logFC = group - Reference) ====\n")
  print(data.frame(comparison = paste(groups, "vs", p$reference),
                   genes = vapply(res, function(r) nrow(r$genes), 0L),
                   windows = vapply(res, function(r) nrow(r$windows), 0L),
                   sig_up = vapply(res, function(r) sum(r$windows$significant & r$windows$direction == "Up"), 0L),
                   sig_down = vapply(res, function(r) sum(r$windows$significant & r$windows$direction == "Down"), 0L),
                   regions = vapply(res, function(r) if (is.null(r$regions)) 0L else nrow(r$regions), 0L)),
        row.names = FALSE)
  if (nrow(regions)) {
    r <- regions[order(regions$min_fry_FDR), ]
    r$start <- sprintf("%.1f", r$start / 1e6); r$end <- sprintf("%.1f", r$end / 1e6)
    cat("\nTop regions (Mb):\n")
    print(utils::head(r[, c("comparison", "chr", "start", "end", "arms", "direction", "n_genes", "min_fry_FDR",
                            "peak_sg_logFC", "top_genes")], 25), row.names = FALSE, digits = 3)
  }
  invisible(x)
}
