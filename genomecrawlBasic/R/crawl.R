# genome_crawl(): the analysis of genome_crawl_edgeR.R (sections "Design and
# contrast" to "SG curve interpolated back onto genes"), unchanged. Only the
# script's top-level code is wrapped in a function, its `params` are the
# arguments (same defaults), and nothing is written or plotted here.

#' Genome crawl with edgeR
#'
#' Positional differential expression: genes are placed on their chromosomes
#' and a window (10 Mb by default) crawls along the genome. In each window a
#' Savitzky-Golay local polynomial smooths gene log2 fold changes against
#' position, `fry` tests the window's genes as a gene set, and (optionally) the
#' window's summed counts are tested as one "meta-gene". Adjacent significant
#' windows with the same direction are merged into regions.
#'
#' This is `genome_crawl_edgeR.R` by Tobias K. Karakach
#' (github.com/itikadi/WilmTumorBenchmark) as a function. It computes exactly what the
#' script computes.
#'
#' @section How it works:
#' \enumerate{
#'   \item Gene-level edgeR quasi-likelihood DE (`filterByExpr`, TMM,
#'     `estimateDisp`, `glmQLFit`, `glmQLFTest`), estimated genome-wide. The SE
#'     of each log2FC is recovered from the QL F statistic; where that is
#'     undefined it is interpolated from the SE-abundance trend, and SEs are
#'     floored at their 5th percentile.
#'   \item Genes are ordered by chromosome (1..22, X, Y, M) and midpoint.
#'   \item Windows of `window_size` bp every `step_size` bp (`center_mode =
#'     "grid"`) or centred on every gene (`"gene"`); windows with fewer than
#'     `min_genes` genes are skipped. Per window: the SG fit at the centre
#'     (smoothed log2FC, slope, sandwich SE with a dispersion factor
#'     \eqn{\phi \ge 1}), `fry`, and the summed-count meta-gene test.
#'   \item Significant windows (fry FDR, or SG FDR when `run_fry = FALSE`)
#'     that overlap or touch, on the same chromosome and in the same
#'     direction, are merged into regions.
#' }
#'
#' @section Direction of the comparison:
#' The log2 fold change is the first design column minus the second. Order
#' the factor levels so that the group you want as the numerator comes first:
#' with `factor(condition, levels = c("Tumour", "Normal"))` and
#' `~ 0 + condition`, positive values mean higher in Tumour.
#'
#' @param counts Raw counts, genes x samples, with gene IDs as row names.
#' @param samples Sample sheet: one row per sample, with the column
#'   `sample_col` naming the samples and the columns used in `design_formula`.
#' @param annotation Gene coordinates: data frame with `gene_id`, `chr`,
#'   `start`, `end`.
#' @param chrom_sizes Optional named vector of chromosome lengths. Without it
#'   (or for chromosomes missing from it) the largest gene end is used.
#' @param sample_col Column of `samples` matching the column names of
#'   `counts`.
#' @param design_formula Design formula, as a string.
#' @param contrast Kept from the script; the comparison is set by the design
#'   (see "Direction of the comparison").
#' @param window_size Window width in bp.
#' @param step_size Step between window centres in bp (`"grid"` mode).
#' @param center_mode `"grid"` or `"gene"` (a window centred on every gene).
#' @param sg_degree Polynomial degree: 0 is a weighted moving average, 2-3 is
#'   classic Savitzky-Golay.
#' @param kernel `"uniform"` (true SG) or `"tricube"` (LOESS-like taper).
#' @param precision_weights Weight genes by 1 / SE(log2FC)^2.
#' @param min_genes Windows with fewer genes are skipped; must exceed
#'   `sg_degree`.
#' @param chrom_regex Chromosomes to keep.
#' @param strip_gene_version Match `ENSG0000.12` in the counts to `ENSG0000`
#'   in the annotation (and the reverse).
#' @param run_fry Run `fry` per window.
#' @param run_aggregate Run the summed-count meta-gene test per window.
#' @param fdr_cutoff FDR cut-off for significant genes, windows and regions.
#' @param seed Passed to [set.seed()] before the analysis, as the script does.
#'
#' @return An object of class `genome_crawl`: a list with `genes` (the
#'   script's `gene_level_results.tsv`), `windows` (`window_results.tsv`),
#'   `regions` (`significant_regions.tsv`), `params` (the parameters, with
#'   `contrast` as the script overwrites it), and `placed`, `significant`,
#'   `direction`, `region_basis` used by [plot_crawl()].
#' @seealso [simulate_crawl_data()], [read_crawl_inputs()], [write_crawl()],
#'   [plot_crawl()]
#' @examples
#' \donttest{
#' demo <- simulate_crawl_data()
#' res <- genome_crawl(demo$counts, demo$samples, demo$annot,
#'                     chrom_sizes = demo$chrom_sizes,
#'                     design_formula = "~ 0 + group")
#' res
#' head(res$regions)
#' }
#' @export
genome_crawl <- function(counts, samples, annotation, chrom_sizes = NULL,
                         sample_col         = "sample",
                         design_formula     = "~ 0 + sample_type",
                         contrast           = "groupB - groupA",
                         window_size        = 10e6,
                         step_size          = 1e6,
                         center_mode        = "grid",
                         sg_degree          = 2,
                         kernel             = "uniform",
                         precision_weights  = TRUE,
                         min_genes          = 5,
                         chrom_regex        = "^(chr)?([0-9]+|X|Y)$",
                         strip_gene_version = TRUE,
                         run_fry            = TRUE,
                         run_aggregate      = TRUE,
                         fdr_cutoff         = 0.05,
                         seed               = 1) {
  p <- list(sample_col = sample_col, design_formula = design_formula, contrast = contrast,
            window_size = window_size, step_size = step_size, center_mode = center_mode,
            sg_degree = sg_degree, kernel = kernel, precision_weights = precision_weights,
            min_genes = min_genes, chrom_regex = chrom_regex,
            strip_gene_version = strip_gene_version, run_fry = run_fry,
            run_aggregate = run_aggregate, fdr_cutoff = fdr_cutoff, seed = seed)
  stopifnot(p$center_mode %in% c("grid", "gene"),
            p$kernel %in% c("uniform", "tricube"),
            p$sg_degree >= 0, p$min_genes > p$sg_degree,
            p$window_size > 0, p$step_size > 0)
  set.seed(p$seed)

  clean_ids <- function(x) {
    if (p$strip_gene_version) sub("^(ENS[A-Z]*[0-9]+)\\.[0-9]+", "\\1", x) else x
  }

  # ---- Samples (from the script's "Load inputs") ------------------------------
  counts <- as.matrix(counts)
  annot  <- annotation
  ids <- as.character(samples[[p$sample_col]])
  if (!all(ids %in% colnames(counts))) {          # e.g. featureCounts BAM paths
    colnames(counts) <- sub("\\.(bam|sam|cram)$", "", basename(colnames(counts)))
  }
  missing <- setdiff(ids, colnames(counts))
  if (length(missing)) stop("Samples not found in counts: ", paste(missing, collapse = ", "))
  counts <- counts[, ids, drop = FALSE]

  # ---- Design and contrast -----------------------------------------------------
  design <- stats::model.matrix(stats::as.formula(p$design_formula), data = samples)
  colnames(design) <- make.names(gsub("[()]", "", colnames(design)))
  colnames(design) <- gsub("sample_type" ,"", colnames(design))
  designNames<-make.names(colnames(design))
  conditions <- as.character(unique(designNames))
  #
  contr <- apply(utils::combn(conditions, 2), 2, paste, collapse = " - ")
  message("Tested contrasts: ",
          paste(gsub(" - ", "_vs_", contr), collapse = ", "))
  p$contrast<-contr
  contr <- limma::makeContrasts(contrasts = p$contrast, levels = design)[, 1]
  message("Design columns: ", paste(colnames(design), collapse = ", "))
  message("Contrast: ", p$contrast)

  # ---- 1. Gene-level edgeR -----------------------------------------------------
  y    <- edgeR::DGEList(counts = counts)
  keep <- edgeR::filterByExpr(y, design = design)
  y    <- y[keep, , keep.lib.sizes = FALSE]
  y    <- if (exists("normLibSizes", envir = asNamespace("edgeR"))) edgeR::normLibSizes(y) else edgeR::calcNormFactors(y)
  y    <- edgeR::estimateDisp(y, design, robust = TRUE)

  fit  <- edgeR::glmQLFit(y, design, robust = TRUE)
  qlf  <- edgeR::glmQLFTest(fit, ncol(fit$design),contrast = contr)
  gt   <- edgeR::topTags(qlf, n = Inf, sort.by = "none")$table
  gt   <- data.frame(gene_id = rownames(y), gt, check.names = FALSE)
  message(sprintf("Gene level: %d genes tested, %d at FDR < %g",
                  nrow(gt), sum(gt$FDR < p$fdr_cutoff), p$fdr_cutoff))

  # SE of log2FC recovered from the QL F statistic (F = (logFC/SE)^2 for a
  # 1-df contrast). Genes where that is undefined get a value interpolated from
  # the SE-abundance trend, and SEs are floored so no single gene dominates.
  se    <- abs(gt$logFC) / sqrt(gt$F)
  valid <- is.finite(se) & se > 0 & gt$F > 1e-8
  trend <- stats::lowess(gt$logCPM[valid], log(se[valid]), f = 0.3)
  se[!valid] <- exp(stats::approx(trend$x, trend$y, xout = gt$logCPM[!valid], rule = 2, ties = mean)$y)
  gt$SE_logFC <- pmax(se, stats::quantile(se, 0.05))

  # ---- 2. Place genes on chromosomes -------------------------------------------
  annot$gene_id <- clean_ids(annot$gene_id)
  annot <- annot[!duplicated(annot$gene_id) & grepl(p$chrom_regex, annot$chr), ]
  m <- match(clean_ids(gt$gene_id), annot$gene_id)
  gpos <- data.frame(row = which(!is.na(m)), annot[m[!is.na(m)], c("chr", "start", "end")])
  gpos$mid <- (gpos$start + gpos$end) / 2
  gpos$chr <- factor(gpos$chr, levels = chrom_levels(gpos$chr))
  gpos <- gpos[order(gpos$chr, gpos$mid), ]
  gpos$logFC <- gt$logFC[gpos$row]
  gpos$SE    <- gt$SE_logFC[gpos$row]
  gpos <- droplevels(gpos)
  message(sprintf("%d of %d tested genes placed on %d chromosomes",
                  nrow(gpos), nrow(gt), nlevels(gpos$chr)))
  if (nrow(gpos) == 0) stop("No genes could be matched to annotation / chrom_regex")

  if (is.null(chrom_sizes)) chrom_sizes <- tapply(gpos$end, gpos$chr, max)
  chrom_sizes <- chrom_sizes[levels(gpos$chr)]
  chrom_sizes[is.na(chrom_sizes)] <- tapply(gpos$end, gpos$chr, max)[is.na(chrom_sizes)]

  # ---- 3. Crawl: build windows -------------------------------------------------
  # Each window is [centre - W/2, centre + W/2) and holds genes whose midpoint
  # falls inside it. Edge windows are asymmetric; the polynomial is still
  # evaluated at the centre, as in Savitzky-Golay edge handling.
  half <- p$window_size / 2
  win_list <- list(); idx <- list()
  for (ch in levels(gpos$chr)) {
    g    <- which(gpos$chr == ch)
    mids <- gpos$mid[g]
    L    <- chrom_sizes[[ch]]
    centers <- if (p$center_mode == "gene") mids else seq(0, L, by = p$step_size)
    lo <- findInterval(centers - half, mids, left.open = TRUE) + 1L
    hi <- findInterval(centers + half, mids, left.open = TRUE)
    n  <- pmax(hi - lo + 1L, 0L)
    ok <- n >= p$min_genes
    if (!any(ok)) next
    win_list[[ch]] <- data.frame(
      chr = ch, center = centers[ok],
      start = pmax(0, centers[ok] - half), end = pmin(L, centers[ok] + half),
      n_genes = n[ok])
    idx <- c(idx, Map(function(l, h) g[l:h], lo[ok], hi[ok]))
  }
  win <- do.call(rbind, win_list)
  rownames(win) <- NULL
  win$window_id <- sprintf("%s:%.0f-%.0f", win$chr, win$start, win$end)
  if (p$center_mode == "gene") win$window_id <- paste0(win$window_id, "@", round(win$center))
  names(idx) <- win$window_id
  message(sprintf("%d windows (%s mode, %.1f Mb window, >= %d genes each)",
                  nrow(win), p$center_mode, p$window_size / 1e6, p$min_genes))

  # ---- 3a. Savitzky-Golay local polynomial -------------------------------------
  sg_window <- function(x, yv, se, degree) {
    n <- length(yv)
    k <- if (p$kernel == "tricube") (1 - pmin(abs(x), 1)^3)^3 else rep(1, n)
    w <- k * (if (p$precision_weights) 1 / se^2 else 1)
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
      slope = if (deg >= 1) beta[2] else NA, slope_se = if (deg >= 1) sqrt(V[2, 2] * phi) else NA,
      degree = deg, phi = phi)
  }

  sg <- t(vapply(seq_len(nrow(win)), function(i) {
    ii <- idx[[i]]
    sg_window((gpos$mid[ii] - win$center[i]) / half, gpos$logFC[ii], gpos$SE[ii], p$sg_degree)
  }, numeric(6)))
  win$sg_logFC        <- sg[, "est"]
  win$sg_SE           <- sg[, "se"]
  win$sg_slope_per_Mb <- sg[, "slope"] / half * 1e6    # d(log2FC)/d(position), per Mb
  win$sg_degree_used  <- sg[, "degree"]
  win$sg_phi          <- sg[, "phi"]
  win$sg_PValue       <- 2 * stats::pnorm(-abs(win$sg_logFC / win$sg_SE))   # treats genes as independent
  win$sg_FDR          <- stats::p.adjust(win$sg_PValue, "BH")
  win$mean_logFC      <- vapply(idx, function(ii) mean(gpos$logFC[ii]), 0)
  win$n_DE_up         <- vapply(idx, function(ii) sum(gt$FDR[gpos$row[ii]] < p$fdr_cutoff & gpos$logFC[ii] > 0), 0L)
  win$n_DE_down       <- vapply(idx, function(ii) sum(gt$FDR[gpos$row[ii]] < p$fdr_cutoff & gpos$logFC[ii] < 0), 0L)

  rows_idx <- lapply(idx, function(ii) gpos$row[ii])   # indices into y

  # ---- 3b. fry: window as a gene set -------------------------------------------
  if (p$run_fry) {
    fr <- limma::fry(y, index = rows_idx, design = design, contrast = contr, sort = "none")
    win$fry_Direction    <- fr$Direction
    win$fry_PValue       <- fr$PValue
    win$fry_FDR          <- fr$FDR
    win$fry_PValue_Mixed <- fr$PValue.Mixed
    win$fry_FDR_Mixed    <- fr$FDR.Mixed
  }

  # ---- 3c. Regional meta-gene (summed counts) through edgeR --------------------
  # Counts are dominated by the most highly expressed genes in the window.
  # Interpret this alongside fry and SG, not in place of them.
  if (p$run_aggregate) {
    M  <- Matrix::sparseMatrix(i = rep(seq_along(rows_idx), lengths(rows_idx)),
                               j = unlist(rows_idx), x = 1,
                               dims = c(length(rows_idx), nrow(y)))
    wc <- as.matrix(M %*% y$counts)
    dimnames(wc) <- list(win$window_id, colnames(y))
    yw <- edgeR::DGEList(counts = wc, lib.size = y$samples$lib.size,
                         norm.factors = y$samples$norm.factors)
    yw   <- edgeR::estimateDisp(yw, design, robust = TRUE)
    fitw <- edgeR::glmQLFit(yw, design, robust = TRUE)
    aw   <- edgeR::topTags(edgeR::glmQLFTest(fitw, contrast = contr), n = Inf, sort.by = "none")$table
    win$agg_logFC  <- aw$logFC
    win$agg_logCPM <- aw$logCPM
    win$agg_PValue <- aw$PValue
    win$agg_FDR    <- aw$FDR
  }

  # ---- 4. Merge consecutive significant windows into regions -------------------
  if (p$run_fry) {
    sig <- win$fry_FDR < p$fdr_cutoff
    dir <- win$fry_Direction
    region_basis <- "fry"
  } else {
    sig <- win$sg_FDR < p$fdr_cutoff
    dir <- ifelse(win$sg_logFC > 0, "Up", "Down")
    region_basis <- "sg"
  }
  # Significant windows that overlap or touch, on the same chromosome and in the
  # same direction, are chained into one region.
  o     <- order(factor(win$chr, levels = levels(gpos$chr)), dir, win$start)
  o     <- o[sig[o]]
  ws    <- win[o, ]; dir_o <- dir[o]
  run_id <- integer(nrow(ws))
  for (i in seq_len(nrow(ws))) {
    if (i == 1 || ws$chr[i] != ws$chr[i - 1] || dir_o[i] != dir_o[i - 1] || ws$start[i] > reach) {
      run_id[i] <- if (i == 1) 1L else run_id[i - 1] + 1L
      reach <- ws$end[i]
    } else {
      run_id[i] <- run_id[i - 1]
      reach <- max(reach, ws$end[i])
    }
  }
  regions <- do.call(rbind, lapply(unique(run_id), function(r) {
    s <- ws[run_id == r, ]
    genes_in <- unique(unlist(idx[s$window_id]))
    data.frame(chr = s$chr[1], start = min(s$start), end = max(s$end),
               direction = dir_o[run_id == r][1], n_windows = nrow(s),
               n_genes = length(genes_in),
               min_FDR = min(if (region_basis == "fry") s$fry_FDR else s$sg_FDR),
               peak_sg_logFC = s$sg_logFC[which.max(abs(s$sg_logFC))],
               mean_gene_logFC = mean(gpos$logFC[genes_in]))
  }))
  if (!is.null(regions)) {
    regions <- regions[order(factor(regions$chr, levels = levels(gpos$chr)), regions$start), ]
  } else {
    regions <- data.frame(chr = character(), start = numeric(), end = numeric(),
                          direction = character(), n_windows = integer(), n_genes = integer(),
                          min_FDR = numeric(), peak_sg_logFC = numeric(), mean_gene_logFC = numeric())
  }

  # ---- SG curve interpolated back onto genes -----------------------------------
  gt$chr <- NA_character_; gt$start <- NA_real_; gt$end <- NA_real_; gt$sg_logFC_at_gene <- NA_real_
  gt$chr[gpos$row]   <- as.character(gpos$chr)
  gt$start[gpos$row] <- gpos$start
  gt$end[gpos$row]   <- gpos$end
  for (ch in unique(win$chr)) {
    w  <- win[win$chr == ch, ]
    gi <- gpos$row[gpos$chr == ch]
    gt$sg_logFC_at_gene[gi] <- stats::approx(w$center, w$sg_logFC, xout = (gt$start[gi] + gt$end[gi]) / 2,
                                             rule = 2, ties = mean)$y
  }

  structure(list(genes = gt, windows = win, regions = regions, params = p,
                 placed = gpos, significant = sig, direction = dir,
                 region_basis = region_basis),
            class = "genome_crawl")
}

# Natural chromosome order: 1, 2, ..., 22, X, Y, M, then anything else
chrom_levels <- function(chr) {
  chr <- unique(chr)
  b   <- sub("^chr", "", chr, ignore.case = TRUE)
  num <- suppressWarnings(as.numeric(b))
  sp  <- match(toupper(b), c("X", "Y", "M", "MT"))
  key <- ifelse(!is.na(num), num, ifelse(!is.na(sp), 1e4 + sp, 2e4))
  chr[order(key, chr)]
}
