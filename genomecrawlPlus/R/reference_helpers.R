# Optional helper tools for the reference crawl. None of them changes what
# genome_crawl_reference() computes.

#' Check the inputs of a reference crawl before running it
#'
#' Runs the same matching steps as [genome_crawl_reference()] without fitting
#' anything, and reports what it finds: whether the expression looks like
#' log-scale data, the sample groups, gene and chromosome matching, and how
#' many genes pass `min_mean_expr` on each chromosome in each comparison.
#'
#' @inheritParams genome_crawl_reference
#' @return An object of class `crawl_check` (see [check_crawl_inputs()]), with
#'   `genes_per_chromosome` giving, per comparison and chromosome, the genes
#'   that pass `min_mean_expr`.
#' @examples
#' set.seed(1)
#' genes <- data.frame(gene_id = paste0("g", 1:400), chr = rep(c("chr1", "chr2"), each = 200),
#'                     start = rep(seq(1e6, 200e6, length.out = 200), 2))
#' genes$end <- genes$start + 1e4
#' expr <- matrix(rnorm(400 * 8, 8), 400, dimnames = list(genes$gene_id, paste0("s", 1:8)))
#' check_reference_inputs(expr, rep(c("Normal", "Tumour"), each = 4), genes,
#'                        reference = "Normal", groups = "Tumour")
#' @export
check_reference_inputs <- function(expr, sample_type, annotation,
                                   reference = "Reference",
                                   groups = "Primary,Recurrent,Metastatic,Normal",
                                   artefacts = NULL,
                                   centromeres = hg38_centromeres(),
                                   min_mean_expr = 6,
                                   window_size = 10e6, step_size = 1e6,
                                   min_genes = 10,
                                   chrom_regex = "^chr([0-9]+|X)$") {
  out <- list()
  add <- function(item, status, detail) {
    out[[length(out) + 1]] <<- data.frame(item = item, status = status, detail = detail,
                                          stringsAsFactors = FALSE)
  }
  groups <- trimws(strsplit(paste(groups, collapse = ","), ",")[[1]])
  per_chr <- NULL

  # expression
  E <- as.matrix(expr)
  if (!is.numeric(E)) {
    add("Expression", "problem", "expr is not numeric")
  } else {
    add("Expression", "ok", sprintf("%d genes x %d samples; values %.3g to %.3g, median %.3g",
                                    nrow(E), ncol(E), min(E, na.rm = TRUE), max(E, na.rm = TRUE),
                                    stats::median(E, na.rm = TRUE)))
    if (is.null(rownames(E))) add("Gene IDs", "problem", "expr has no row names (gene IDs)")
    if (anyNA(E)) add("Expression", "problem", sprintf("%d missing values", sum(is.na(E))))
    if (max(E, na.rm = TRUE) > 100 && all(abs(E - round(E)) < 1e-8, na.rm = TRUE))
      add("Expression", "warning", paste("values look like raw counts; the reference crawl needs",
                                         "log-scale expression (e.g. DESeq2::vst(), edgeR::cpm(log = TRUE));",
                                         "for raw counts use genome_crawl()"))
    m <- stats::median(rowMeans(E), na.rm = TRUE)
    st <- if (mean(rowMeans(E) >= min_mean_expr) < 0.2) "warning" else "ok"
    add("Expression filter", st, sprintf(paste("%.0f%% of genes have mean >= min_mean_expr (%g); median gene mean %.3g.",
                                               "6 suits VST values; for logCPM try 1 to 2"),
                                         100 * mean(rowMeans(E) >= min_mean_expr), min_mean_expr, m))
  }

  # samples and groups
  sample_type <- as.character(sample_type)
  if (length(sample_type) != ncol(E)) {
    add("Sample groups", "problem", sprintf("sample_type has %d entries; expr has %d columns",
                                            length(sample_type), ncol(E)))
  } else {
    tab <- table(sample_type)
    add("Sample groups", "ok", paste(sprintf("%s (%d)", names(tab), as.integer(tab)), collapse = ", "))
    miss <- setdiff(c(reference, groups), sample_type)
    if (length(miss)) add("Sample groups", "problem",
                          sprintf("not in sample_type: %s. Set reference = and groups = to your group names",
                                  paste(miss, collapse = ", ")))
    else add("Comparisons", "ok", paste(sprintf("%s vs %s", groups, reference), collapse = "; "))
    small <- intersect(c(reference, groups), names(tab)[tab < 2])
    if (length(small)) add("Replicates", "warning", sprintf("fewer than 2 samples in: %s", paste(small, collapse = ", ")))
  }

  # annotation, genes and chromosomes
  ann <- tryCatch(as_reference_annotation(annotation), error = function(e) e)
  if (inherits(ann, "error")) {
    add("Annotation", "problem", conditionMessage(ann))
  } else if (!is.null(rownames(E))) {
    on_chr <- grepl(chrom_regex, ann$chr)
    if (!any(on_chr) && any(grepl("^([0-9]+|X|Y)$", ann$chr)))
      add("Chromosomes", "problem", paste("chromosome names have no 'chr' prefix; add it, e.g.",
                                          "annotation$chr <- paste0(\"chr\", annotation$chr)"))
    ann <- ann[on_chr, ]
    ids <- rownames(E)
    placed <- ids %in% ann$gene_id & !ids %in% artefacts
    pct <- 100 * mean(placed)
    add("Gene IDs", if (!any(placed)) "problem" else if (pct < 50) "warning" else "ok",
        sprintf("%d of %d genes (%.0f%%) have coordinates on kept chromosomes",
                sum(placed), length(ids), pct))
    if (!any(placed)) add("Gene IDs", "problem", sprintf("no match; expr uses e.g. %s, annotation e.g. %s",
                                                        paste(utils::head(ids, 2), collapse = ", "),
                                                        paste(utils::head(ann$gene_id, 2), collapse = ", ")))
    no_cen <- setdiff(unique(ann$chr[ann$gene_id %in% ids]), names(centromeres))
    if (length(no_cen)) add("Centromeres", "warning",
                            sprintf("no centromere position for %s; give them with centromeres =",
                                    paste(no_cen, collapse = ", ")))
    ok_groups <- intersect(groups, sample_type)
    if (any(placed) && reference %in% sample_type && length(ok_groups) && length(sample_type) == ncol(E)) {
      Ep <- E[placed, , drop = FALSE]
      chr <- ann$chr[match(rownames(Ep), ann$gene_id)]
      mid <- with(ann[match(rownames(Ep), ann$gene_id), ], (start + end) / 2)
      ref_mean <- rowMeans(Ep[, sample_type == reference, drop = FALSE])
      half <- window_size / 2
      per_chr <- do.call(rbind, lapply(ok_groups, function(g) {
        keep <- pmax(ref_mean, rowMeans(Ep[, sample_type == g, drop = FALSE])) >= min_mean_expr
        do.call(rbind, lapply(unique(ann$chr[ann$gene_id %in% rownames(Ep)]), function(ch) {
          mids <- sort(mid[chr == ch & keep])
          n_win <- if (length(mids)) {
            centers <- seq(0, max(ann$end[ann$chr == ch & ann$gene_id %in% rownames(Ep)[keep]]), by = step_size)
            sum(findInterval(centers + half, mids, left.open = TRUE) -
                findInterval(centers - half, mids, left.open = TRUE) >= min_genes)
          } else 0L
          data.frame(comparison = paste(g, "vs", reference), chr = ch,
                     genes_annotated = sum(chr == ch), genes_passing = length(mids),
                     windows = n_win, stringsAsFactors = FALSE)
        }))
      }))
      add("Chromosomes", "ok", sprintf("%d chromosomes with genes", length(unique(per_chr$chr))))
      empty <- per_chr[per_chr$genes_passing == 0, ]
      if (nrow(empty)) add("Chromosomes", "problem",
                           sprintf(paste("no gene passes min_mean_expr on %s (%s); remove these",
                                         "chromosomes from annotation or lower min_mean_expr"),
                                   paste(unique(empty$chr), collapse = ", "),
                                   paste(unique(empty$comparison), collapse = "; ")))
      add("Windows", if (all(per_chr$windows == 0)) "problem" else "ok",
          paste(vapply(split(per_chr, per_chr$comparison), function(d)
            sprintf("%s: about %d windows", d$comparison[1], sum(d$windows)), ""), collapse = "; "))
    }
  }

  checks <- do.call(rbind, out)
  structure(list(checks = checks, comparison = paste(groups, "vs", reference),
                 ok = !any(checks$status == "problem"), genes_per_chromosome = per_chr),
            class = "crawl_check")
}

#' Take the reference crawl's inputs from a Bioconductor or limma object
#'
#' Turns a `SummarizedExperiment` holding log-scale expression (for example
#' the output of `DESeq2::vst()`) or a limma `EList` (for example from
#' `voom()`) into the `expr`, `sample_type`, `annotation` and `gene_name`
#' that [genome_crawl_reference()] takes.
#'
#' @param x A `SummarizedExperiment` (including `DESeqTransform`) or an
#'   `EList`.
#' @param group Name of the sample column (in `colData()` or `targets`) that
#'   holds the groups.
#' @param assay For a SummarizedExperiment, which assay to use (the first by
#'   default).
#' @param annotation Optional gene coordinates to use instead of those in `x`.
#' @return A list with `expr`, `sample_type`, `annotation` and `gene_name`
#'   (gene symbols when `x` has a `gene_name`, `symbol` or `SYMBOL` column,
#'   otherwise `NULL`).
#' @export
reference_inputs_from <- function(x, group, assay = 1, annotation = NULL) {
  if (inherits(x, "EList")) {
    expr <- as.matrix(x$E)
    cols <- as.data.frame(x$targets)
    genes <- x$genes
  } else if (methods::is(x, "SummarizedExperiment")) {
    if (!requireNamespace("SummarizedExperiment", quietly = TRUE))
      stop("This needs the SummarizedExperiment package")
    expr <- as.matrix(SummarizedExperiment::assay(x, assay))
    cols <- as.data.frame(SummarizedExperiment::colData(x))
    genes <- as.data.frame(SummarizedExperiment::rowData(x))
    if (is.null(annotation)) {
      rr <- tryCatch(SummarizedExperiment::rowRanges(x), error = function(e) NULL)
      if (methods::is(rr, "GRangesList")) rr <- unlist(range(rr))
      if (methods::is(rr, "GRanges") && length(rr) == nrow(x)) {
        chr <- as.character(GenomicRanges::seqnames(rr))
        if (length(chr) && !all(chr %in% c("", "*", NA)))
          annotation <- data.frame(gene_id = rownames(x), chr = chr, start = GenomicRanges::start(rr),
                                   end = GenomicRanges::end(rr), stringsAsFactors = FALSE)
      }
    }
  } else {
    stop("x must be a SummarizedExperiment or a limma EList")
  }
  if (!group %in% names(cols)) stop("No sample column '", group, "'; columns: ", paste(names(cols), collapse = ", "))
  if (is.null(annotation)) annotation <- genes_to_annotation(genes, rownames(expr))
  if (is.null(annotation)) stop("No gene coordinates found in x: give them with annotation =")
  gene_name <- NULL
  if (!is.null(genes) && NROW(genes)) {
    gn <- find_col(as.data.frame(genes), c("gene_name", "symbol", "gene_symbol", "hgnc_symbol", "external_gene_name"))
    if (!is.na(gn)) gene_name <- as.character(as.data.frame(genes)[[gn]])
  }
  list(expr = expr, sample_type = as.character(cols[[group]]), annotation = annotation,
       gene_name = gene_name)
}

#' The reference crawl's settings, explained
#'
#' A table of the arguments of [genome_crawl_reference()] with their defaults,
#' what they do and when to change them.
#'
#' @return A data frame with columns `parameter`, `default`, `meaning` and
#'   `when_to_change`.
#' @examples
#' reference_parameters()
#' @export
reference_parameters <- function() {
  info <- list(
    reference = c("The reference group every other group is compared with.", "Always: the name of your reference group."),
    groups = c("Groups to compare with the reference (vector or comma-separated).", "Always: your group names."),
    artefacts = c("Gene IDs to leave out.", "To remove known artefact genes."),
    gene_name = c("Gene symbols, in the row order of expr, for the top genes of regions.", "To see symbols instead of IDs."),
    centromeres = c("Centromere positions (Mb) that split chromosomes into arms; hg38 by default.", "For another genome build."),
    min_mean_expr = c("Keep genes with mean >= this in either group of a comparison.", "Set for your scale: 6 suits VST; try 1-2 for logCPM."),
    window_size = c("Width of each window, in bp.", "Smaller (5e6) for focal changes, larger (20e6) for arm-level changes."),
    step_size = c("Distance between window centres, in bp.", "Rarely."),
    center_mode = c("'grid': windows every step_size; 'gene': a window centred on every gene.", "'gene' to follow gene density."),
    sg_degree = c("Degree of the Savitzky-Golay polynomial.", "0 for noisy data; 3 for sharper changes."),
    kernel = c("'uniform' or 'tricube' weighting within the window.", "'tricube' for smoother curves."),
    precision_weights = c("Weight genes by 1 / SE^2 of their log2FC.", "FALSE to weight all genes equally."),
    min_genes = c("Windows and arms with fewer genes are skipped.", "Higher for noisy data."),
    chrom_regex = c("Chromosomes to keep; names need the 'chr' prefix.", "To include chrY or other names."),
    fdr_cutoff = c("fry FDR cut-off for significant windows.", "Stricter (0.01) for surer regions."),
    min_abs_sg_lfc = c("Minimum smoothed |log2FC| of a significant window.", "Lower to catch changes in part of the samples."),
    score_sd = c("Reference SDs beyond which a sample's arm score is called High or Low.", "Lower (2) for more sensitive calls."),
    run_sensitivity = c("Used by the command-line script: also run crawl_sensitivity().", "FALSE to skip the reruns there; in R, call crawl_sensitivity() yourself."),
    circos_step = c("Spacing of the per-sample circos profiles, in bp.", "Rarely."),
    sample_sg_degree = c("Polynomial degree of the per-sample profiles.", "Rarely."))
  f <- formals(genome_crawl_reference)
  data.frame(parameter = names(info),
             default = vapply(names(info), function(n) paste(deparse(f[[n]]), collapse = ""), ""),
             meaning = vapply(info, `[`, "", 1), when_to_change = vapply(info, `[`, "", 2),
             row.names = NULL, stringsAsFactors = FALSE)
}
