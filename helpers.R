# Optional helper tools. They prepare inputs, check them before a run, and
# help read the results; none of them changes what the crawl computes.

# ---- Checking inputs ------------------------------------------------------------

#' Check the inputs of a genome crawl before running it
#'
#' Runs the same matching steps as [genome_crawl()] (samples, design, gene IDs,
#' chromosomes, windows) without fitting anything, and reports what it finds:
#' which samples and genes will be used, which comparison will be tested, and
#' anything that would stop the run or give few windows. It takes seconds, so
#' run it first on new data.
#'
#' @inheritParams genome_crawl
#' @return An object of class `crawl_check`: a list with `checks` (a data frame
#'   with columns `item`, `status` (`"ok"`, `"note"`, `"warning"`, `"problem"`)
#'   and `detail`), `comparison` (the comparison that will be tested), `ok`
#'   (`TRUE` when there is no problem) and `genes_per_chromosome`. Printing it
#'   gives a short report.
#' @seealso [set_comparison()], [genome_crawl()]
#' @examples
#' demo <- simulate_crawl_data()
#' check_crawl_inputs(demo$counts, demo$samples, demo$annot,
#'                    chrom_sizes = demo$chrom_sizes, design_formula = "~ 0 + group")
#' @export
check_crawl_inputs <- function(counts, samples, annotation, chrom_sizes = NULL,
                               sample_col = "sample",
                               design_formula = "~ 0 + sample_type",
                               window_size = 10e6, step_size = 1e6,
                               min_genes = 5,
                               chrom_regex = "^(chr)?([0-9]+|X|Y)$",
                               strip_gene_version = TRUE) {
  out <- list()
  add <- function(item, status, detail) {
    out[[length(out) + 1]] <<- data.frame(item = item, status = status, detail = detail,
                                          stringsAsFactors = FALSE)
  }
  comparison <- NA_character_
  per_chr <- NULL

  # counts
  counts <- as.matrix(counts)
  if (!is.numeric(counts)) {
    add("Counts", "problem", "counts are not numeric")
  } else {
    n_na <- sum(is.na(counts))
    add("Counts", "ok", sprintf("%d genes x %d samples", nrow(counts), ncol(counts)))
    if (is.null(rownames(counts))) add("Gene IDs", "problem", "counts have no row names (gene IDs)")
    if (n_na) add("Counts", "problem", sprintf("%d missing values", n_na))
    if (any(counts < 0, na.rm = TRUE)) add("Counts", "problem", "negative values: raw counts are needed")
    else if (any(abs(counts - round(counts)) > 1e-8, na.rm = TRUE))
      add("Counts", "warning", paste("non-integer values: genome_crawl() expects raw counts, not",
                                     "normalized or log values (use genome_crawl_reference() for those)"))
    lib <- colSums(counts, na.rm = TRUE)
    if (any(lib == 0)) add("Library sizes", "problem",
                           paste("samples with no counts:", paste(names(lib)[lib == 0], collapse = ", ")))
    else add("Library sizes", "ok", sprintf("%.2g to %.2g reads", min(lib), max(lib)))
  }

  # samples
  samples <- as.data.frame(samples, stringsAsFactors = FALSE)
  if (!sample_col %in% names(samples)) {
    add("Samples", "problem", sprintf("the sample sheet has no column '%s' (sample_col); columns: %s",
                                      sample_col, paste(names(samples), collapse = ", ")))
  } else {
    ids <- as.character(samples[[sample_col]])
    cn  <- if (is.null(colnames(counts))) character() else colnames(counts)
    if (!all(ids %in% cn)) cn <- sub("\\.(bam|sam|cram)$", "", basename(cn))
    missing <- setdiff(ids, cn)
    if (anyDuplicated(ids)) add("Samples", "problem", "duplicated sample names in the sample sheet")
    if (length(missing)) {
      add("Samples", "problem", sprintf("%d of %d samples not found in the count columns: %s",
                                        length(missing), length(ids), paste(utils::head(missing, 5), collapse = ", ")))
    } else {
      unused <- setdiff(cn, ids)
      add("Samples", "ok", sprintf("all %d samples found in counts", length(ids)))
      if (length(unused)) add("Samples", "note", sprintf("%d count columns not in the sample sheet are left out: %s",
                                                         length(unused), paste(utils::head(unused, 5), collapse = ", ")))
    }
  }

  # design and comparison
  design <- tryCatch(stats::model.matrix(stats::as.formula(design_formula), data = samples),
                     error = function(e) e)
  if (inherits(design, "error")) {
    add("Design", "problem", paste("design_formula does not fit the sample sheet:", conditionMessage(design)))
  } else {
    if (attr(stats::terms(stats::as.formula(design_formula)), "intercept") == 1)
      add("Design", "warning", sprintf(paste("'%s' has an intercept; write it as '~ 0 + <column>' so that",
                                             "each design column is one group"), design_formula))
    cols <- make.names(gsub("[()]", "", colnames(design)))
    cols <- make.names(gsub("sample_type", "", cols))
    cols <- unique(cols)
    sizes <- colSums(design)
    add("Design", "ok", sprintf("design columns: %s", paste(sprintf("%s (%g samples)", cols, sizes[seq_along(cols)]),
                                                          collapse = ", ")))
    if (length(cols) < 2) {
      add("Comparison", "problem", "fewer than two design columns: nothing to compare")
    } else {
      comparison <- paste(cols[1], "-", cols[2])
      add("Comparison", "ok", sprintf("%s: positive log2FC = higher in %s", comparison, cols[1]))
      if (length(cols) > 2)
        add("Comparison", "note", sprintf(paste("%d design columns; the crawl compares the first two (%s).",
                                                "To compare other groups, run on a subset with those two."),
                                          length(cols), comparison))
      small <- cols[seq_along(cols) <= 2 & sizes[seq_along(cols)] < 2]
      if (length(small)) add("Replicates", "warning", sprintf("fewer than 2 samples in: %s",
                                                              paste(small, collapse = ", ")))
    }
  }

  # genes and chromosomes
  need <- c("gene_id", "chr", "start", "end")
  annotation <- as.data.frame(annotation, stringsAsFactors = FALSE)
  if (!all(need %in% names(annotation))) {
    add("Annotation", "problem", sprintf("annotation needs columns %s; it has %s",
                                         paste(need, collapse = ", "), paste(names(annotation), collapse = ", ")))
  } else if (!is.null(rownames(counts))) {
    clean <- function(x) if (strip_gene_version) sub("^(ENS[A-Z]*[0-9]+)\\.[0-9]+", "\\1", x) else x
    a <- annotation
    a$gene_id <- clean(as.character(a$gene_id))
    a <- a[!duplicated(a$gene_id), ]
    on_chr <- grepl(chrom_regex, a$chr)
    ids    <- clean(rownames(counts))
    found  <- ids %in% a$gene_id
    placed <- ids %in% a$gene_id[on_chr]
    pct <- 100 * mean(placed)
    st  <- if (!any(placed)) "problem" else if (pct < 50) "warning" else "ok"
    add("Gene IDs", st, sprintf("%d of %d count genes (%.0f%%) have coordinates on kept chromosomes",
                                sum(placed), length(ids), pct))
    if (!any(found)) {
      add("Gene IDs", "problem", sprintf("no gene ID matches; counts use e.g. %s, annotation e.g. %s",
                                         paste(utils::head(ids, 2), collapse = ", "),
                                         paste(utils::head(a$gene_id, 2), collapse = ", ")))
    }
    dropped <- setdiff(unique(as.character(a$chr[!on_chr & a$gene_id %in% ids])), "")
    if (length(dropped)) add("Chromosomes", if (all(!on_chr)) "problem" else "note",
                             sprintf("%d chromosome names do not match chrom_regex and are left out: %s%s",
                                     length(dropped), paste(utils::head(dropped, 6), collapse = ", "),
                                     if (length(dropped) > 6) ", ..." else ""))
    if (any(placed)) {
      g <- a[on_chr & a$gene_id %in% ids, ]
      g$mid <- (g$start + g$end) / 2
      half <- window_size / 2
      per_chr <- do.call(rbind, lapply(chrom_levels(g$chr), function(ch) {
        mids <- sort(g$mid[g$chr == ch])
        L <- if (!is.null(chrom_sizes) && !is.na(chrom_sizes[ch])) chrom_sizes[[ch]] else max(g$end[g$chr == ch])
        centers <- seq(0, L, by = step_size)
        n <- pmax(findInterval(centers + half, mids, left.open = TRUE) -
                  findInterval(centers - half, mids, left.open = TRUE), 0)
        data.frame(chr = ch, genes = length(mids), windows = sum(n >= min_genes),
                   median_genes_per_window = stats::median(n), stringsAsFactors = FALSE)
      }))
      add("Chromosomes", "ok", sprintf("%d chromosomes: %s", nrow(per_chr),
                                       paste(utils::head(per_chr$chr, 25), collapse = " ")))
      add("Windows", if (sum(per_chr$windows) == 0) "problem" else "ok",
          sprintf("about %d windows with >= %d genes (before expression filtering; usually fewer after)",
                  sum(per_chr$windows), min_genes))
      thin <- per_chr$chr[per_chr$windows == 0]
      if (length(thin)) add("Windows", "note", sprintf("no window reaches %d genes on: %s",
                                                       min_genes, paste(thin, collapse = ", ")))
      if (!is.null(chrom_sizes)) {
        miss <- setdiff(per_chr$chr, names(chrom_sizes))
        if (length(miss)) add("Chromosome sizes", "note",
                              sprintf("no size for %s; the last gene end is used", paste(miss, collapse = ", ")))
      }
    }
  }

  checks <- do.call(rbind, out)
  structure(list(checks = checks, comparison = comparison, ok = !any(checks$status == "problem"),
                 genes_per_chromosome = per_chr),
            class = "crawl_check")
}

#' @export
print.crawl_check <- function(x, ...) {
  s <- x$checks$status
  cat(sprintf("Genome crawl input check: %d problem%s, %d warning%s\n\n",
              sum(s == "problem"), if (sum(s == "problem") == 1) "" else "s",
              sum(s == "warning"), if (sum(s == "warning") == 1) "" else "s"))
  tag <- c(ok = "[ok]     ", note = "[note]   ", warning = "[warning]", problem = "[PROBLEM]")
  for (i in seq_len(nrow(x$checks)))
    cat(tag[[x$checks$status[i]]], " ", x$checks$item[i], ": ", x$checks$detail[i], "\n", sep = "")
  cat(if (x$ok) "\nReady to run.\n" else "\nFix the problems above before running.\n")
  invisible(x)
}

# ---- Choosing the comparison ---------------------------------------------------

#' Choose which group is compared against which
#'
#' [genome_crawl()] tests the first design column minus the second. With a
#' design such as `~ 0 + condition`, the design columns follow the factor
#' levels of `condition`, so putting the group of interest first makes
#' positive log2 fold changes mean "higher in that group". This function sets
#' those levels.
#'
#' @param samples The sample sheet.
#' @param column The column holding the groups, as used in the design formula.
#' @param numerator The group of interest (positive log2FC = higher here).
#' @param denominator The group it is compared with. By default the first
#'   other group in the current level order.
#' @return `samples`, with `column` as a factor whose first two levels are
#'   `numerator` and `denominator`.
#' @examples
#' demo <- simulate_crawl_data()
#' samples <- set_comparison(demo$samples, "group", numerator = "B", denominator = "A")
#' levels(samples$group)
#' @export
set_comparison <- function(samples, column, numerator, denominator = NULL) {
  if (!column %in% names(samples)) stop("The sample sheet has no column '", column, "'")
  x <- samples[[column]]
  lev <- if (is.factor(x)) levels(x) else sort(unique(as.character(x)))
  if (!numerator %in% lev) stop("'", numerator, "' is not a value of ", column, ": ", paste(lev, collapse = ", "))
  if (is.null(denominator)) denominator <- setdiff(lev, numerator)[1]
  if (!denominator %in% lev) stop("'", denominator, "' is not a value of ", column, ": ", paste(lev, collapse = ", "))
  samples[[column]] <- factor(as.character(x), levels = unique(c(numerator, denominator, lev)))
  message(sprintf("Comparison with design '~ 0 + %s': %s - %s (positive log2FC = higher in %s)",
                  column, numerator, denominator, numerator))
  samples
}

# ---- Getting inputs from R objects ---------------------------------------------

#' Take the crawl's inputs from an edgeR or Bioconductor object
#'
#' Turns an edgeR `DGEList` or a `SummarizedExperiment` (including a DESeq2
#' `DESeqDataSet`) into the `counts`, `samples`, `annotation` and
#' `chrom_sizes` that [genome_crawl()] takes, as [read_crawl_inputs()] does
#' for files.
#'
#' Gene coordinates come from `annotation` when given; otherwise from the
#' object's row ranges (SummarizedExperiment), or from its gene table
#' (`DGEList$genes`, `rowData()`), with columns such as `chr` / `seqnames` /
#' `chromosome_name`, `start` / `start_position` and `end` / `end_position`.
#'
#' @param x A `DGEList` or `SummarizedExperiment`.
#' @param assay For a SummarizedExperiment, the assay with the raw counts
#'   (`"counts"` when present, otherwise the first).
#' @param annotation Optional gene coordinates (`gene_id`, `chr`, `start`,
#'   `end`) to use instead of those in `x`.
#' @return A list with `counts`, `samples` (with a `sample` column),
#'   `annotation` and `chrom_sizes` (or `NULL`).
#' @examples
#' demo <- simulate_crawl_data()
#' y <- edgeR::DGEList(demo$counts, group = demo$samples$group,
#'                     genes = demo$annot)
#' inp <- crawl_inputs_from(y)
#' str(inp, max.level = 1)
#' @export
crawl_inputs_from <- function(x, assay = NULL, annotation = NULL) {
  chrom_sizes <- NULL
  if (inherits(x, "DGEList")) {
    counts  <- as.matrix(x$counts)
    samples <- data.frame(sample = colnames(counts), x$samples, check.names = FALSE,
                          stringsAsFactors = FALSE)
    genes   <- x$genes
  } else if (methods::is(x, "SummarizedExperiment")) {
    if (!requireNamespace("SummarizedExperiment", quietly = TRUE))
      stop("This needs the SummarizedExperiment package")
    an <- SummarizedExperiment::assayNames(x)
    if (is.null(assay)) assay <- if ("counts" %in% an) "counts" else 1
    counts  <- as.matrix(SummarizedExperiment::assay(x, assay))
    samples <- data.frame(sample = colnames(counts),
                          as.data.frame(SummarizedExperiment::colData(x)),
                          check.names = FALSE, stringsAsFactors = FALSE)
    genes <- as.data.frame(SummarizedExperiment::rowData(x))
    if (is.null(annotation) && methods::is(x, "RangedSummarizedExperiment")) {
      rr <- SummarizedExperiment::rowRanges(x)
      if (methods::is(rr, "GRangesList")) rr <- unlist(range(rr))
      if (length(rr) == nrow(x) && methods::is(rr, "GRanges")) {
        chr <- as.character(GenomicRanges::seqnames(rr))
        if (length(chr) && !all(chr %in% c("", "*", NA))) {
          annotation <- data.frame(gene_id = rownames(x), chr = chr,
                                   start = BiocGenerics::start(rr), end = BiocGenerics::end(rr),
                                   stringsAsFactors = FALSE)
          si <- as.data.frame(GenomicRanges::seqinfo(rr))
          sl <- stats::setNames(as.numeric(si$seqlengths), rownames(si))
          if (length(sl) && !anyNA(sl)) chrom_sizes <- sl
        }
      }
    }
  } else {
    stop("x must be a DGEList or a SummarizedExperiment")
  }
  rownames(samples) <- NULL
  if (is.null(annotation)) annotation <- genes_to_annotation(genes, rownames(counts))
  if (is.null(annotation)) stop("No gene coordinates found in x: give them with annotation =")
  list(counts = counts, samples = samples, annotation = annotation, chrom_sizes = chrom_sizes)
}

# Find gene_id / chr / start / end in a gene table, with the usual aliases
genes_to_annotation <- function(genes, ids) {
  if (is.null(genes) || !nrow(genes)) return(NULL)
  genes <- as.data.frame(genes, stringsAsFactors = FALSE)
  cg <- find_col(genes, c("gene_id", "geneid", "gene", "id", "ensembl_gene_id"))
  cc <- find_col(genes, c("chr", "chrom", "chromosome", "seqnames", "seqname", "chromosome_name"))
  cs <- find_col(genes, c("start", "start_position", "txstart", "gene_start"))
  ce <- find_col(genes, c("end", "end_position", "txend", "gene_end"))
  if (anyNA(c(cc, cs, ce))) return(NULL)
  data.frame(gene_id = if (is.na(cg)) ids else as.character(genes[[cg]]),
             chr = as.character(genes[[cc]]), start = as.numeric(genes[[cs]]),
             end = as.numeric(genes[[ce]]), stringsAsFactors = FALSE)
}

# ---- Example files -------------------------------------------------------------

#' Write example input files
#'
#' Writes the simulated demo data ([simulate_crawl_data()]) as the files
#' [read_crawl_inputs()] reads, to use as templates for your own data:
#' `counts.tsv` (gene IDs in the first column, one column per sample),
#' `samples.tsv` (columns `sample` and `group`), `genes.tsv` (`gene_id`,
#' `chr`, `start`, `end`) and `chrom_sizes.txt` (chromosome and length, no
#' header).
#'
#' @param dir Folder to write to; created if missing.
#' @param seed Random seed for the simulation.
#' @return The file paths, invisibly.
#' @examples
#' files <- write_example_inputs(file.path(tempdir(), "crawl_example"))
#' inp <- read_crawl_inputs(files[["counts"]], files[["samples"]],
#'                          annotation_file = files[["genes"]])
#' @export
write_example_inputs <- function(dir = "genome_crawl_example", seed = 1) {
  old <- options(scipen = 999)
  on.exit(options(old), add = TRUE)
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  d <- simulate_crawl_data(seed)
  f <- c(counts = file.path(dir, "counts.tsv"), samples = file.path(dir, "samples.tsv"),
         genes = file.path(dir, "genes.tsv"), chrom_sizes = file.path(dir, "chrom_sizes.txt"))
  utils::write.table(data.frame(gene_id = rownames(d$counts), d$counts, check.names = FALSE),
                     f[["counts"]], sep = "\t", quote = FALSE, row.names = FALSE)
  utils::write.table(d$samples, f[["samples"]], sep = "\t", quote = FALSE, row.names = FALSE)
  utils::write.table(d$annot[, c("gene_id", "chr", "start", "end")], f[["genes"]],
                     sep = "\t", quote = FALSE, row.names = FALSE)
  utils::write.table(data.frame(names(d$chrom_sizes), d$chrom_sizes), f[["chrom_sizes"]],
                     sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  message("Example files written to ", normalizePath(dir), ". Read them with:\n",
          sprintf('  inp <- read_crawl_inputs("%s", "%s",\n                           annotation_file = "%s", chrom_sizes_file = "%s")',
                  f[["counts"]], f[["samples"]], f[["genes"]], f[["chrom_sizes"]]))
  invisible(f)
}

# ---- Reading results -----------------------------------------------------------

#' Genes inside a region
#'
#' Lists the genes whose midpoint lies inside a merged region, with their
#' gene-level results, in genome order.
#'
#' @param result A `genome_crawl` result (or, in genomecrawlPlus, a
#'   `genome_crawl_reference` result).
#' @param region Row number in `result$regions`, or a one-row data frame with
#'   `chr`, `start` and `end` (any region of interest).
#' @param comparison For a reference crawl: which comparison's gene results to
#'   show (a group name such as `"Tumour"`, or `"Tumour vs Normal"`); by
#'   default the comparison the region came from.
#' @return A data frame of genes.
#' @examples
#' \donttest{
#' demo <- simulate_crawl_data()
#' res <- genome_crawl(demo$counts, demo$samples, demo$annot,
#'                     chrom_sizes = demo$chrom_sizes, design_formula = "~ 0 + group")
#' head(region_genes(res, 1))
#' }
#' @export
region_genes <- function(result, region = 1, comparison = NULL) {
  reg <- if (is.data.frame(region)) region[1, ] else {
    if (!nrow(result$regions)) stop("The result has no regions")
    if (region < 1 || region > nrow(result$regions)) stop("region must be between 1 and ", nrow(result$regions))
    result$regions[region, ]
  }
  if (inherits(result, "genome_crawl_reference")) {
    if (is.null(comparison)) comparison <- if (!is.null(reg$comparison)) as.character(reg$comparison) else result$groups[1]
    if (!comparison %in% names(result$comparisons))      # "Primary vs Reference" -> "Primary"
      comparison <- sub(paste0(" vs ", result$params$reference, "$"), "", comparison)
    g <- result$comparisons[[comparison]]$genes
    if (is.null(g)) stop("No comparison '", comparison, "'; comparisons: ", paste(result$groups, collapse = ", "))
    cols <- c("gene_id", "gene_name", "chr", "start", "end", "arm", "logFC", "AveExpr",
              "P.Value", "adj.P.Val", "sg_logFC_at_gene")
  } else if (inherits(result, "genome_crawl")) {
    g <- result$genes
    cols <- c("gene_id", "chr", "start", "end", "logFC", "logCPM", "PValue", "FDR", "sg_logFC_at_gene")
  } else stop("result must come from genome_crawl() or genome_crawl_reference()")
  mid  <- (g$start + g$end) / 2
  keep <- !is.na(g$chr) & as.character(g$chr) == as.character(reg$chr) & mid >= reg$start & mid <= reg$end
  out  <- g[keep, intersect(cols, names(g)), drop = FALSE]
  out$chr <- as.character(out$chr)
  out <- out[order(out$start), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' The crawl's settings, explained
#'
#' A table of the arguments of [genome_crawl()] with their defaults, what they
#' do and when to change them.
#'
#' @return A data frame with columns `parameter`, `default`, `meaning` and
#'   `when_to_change`.
#' @examples
#' crawl_parameters()
#' @export
crawl_parameters <- function() {
  info <- list(
    sample_col = c("Column of the sample sheet that matches the count column names.", "When your sample column has another name."),
    design_formula = c("Design formula; the first design column minus the second is tested.", "Always: e.g. '~ 0 + condition'."),
    contrast = c("Kept from the original script; the comparison is set by the design.", "Not needed: use set_comparison()."),
    window_size = c("Width of each window, in bp.", "Smaller (5e6) for focal changes, larger (20e6) for arm-level changes or few genes."),
    step_size = c("Distance between window centres, in bp.", "Rarely; smaller gives a smoother curve and more windows."),
    center_mode = c("'grid': windows every step_size; 'gene': a window centred on every gene.", "'gene' to follow gene density."),
    sg_degree = c("Degree of the Savitzky-Golay polynomial (0 = weighted moving average).", "0 for noisy data; 3 to follow sharper changes."),
    kernel = c("'uniform' (classic SG) or 'tricube' (down-weights genes far from the centre).", "'tricube' for smoother curves."),
    precision_weights = c("Weight genes by 1 / SE^2 of their log2FC.", "FALSE to weight all genes equally."),
    min_genes = c("Windows with fewer genes are skipped; must exceed sg_degree.", "Higher for noisy data; lower for gene-poor genomes."),
    chrom_regex = c("Chromosomes to keep (regular expression).", "When your chromosome names differ (e.g. NC_ accessions)."),
    strip_gene_version = c("Match ENSG...15 in the counts to ENSG... in the annotation.", "FALSE if your IDs need their suffix."),
    run_fry = c("Test each window's genes as a set with fry (the inferential test).", "FALSE merges regions on the SG test instead."),
    run_aggregate = c("Test each window's summed counts as one meta-gene.", "FALSE to save time."),
    fdr_cutoff = c("FDR cut-off for genes, windows and regions.", "Stricter (0.01) for fewer, surer regions."),
    seed = c("Random seed set before the analysis (fry uses random rotations).", "Change to check stability."))
  f <- formals(genome_crawl)
  data.frame(parameter = names(info),
             default = vapply(names(info), function(n) paste(deparse(f[[n]]), collapse = ""), ""),
             meaning = vapply(info, `[`, "", 1), when_to_change = vapply(info, `[`, "", 2),
             row.names = NULL, stringsAsFactors = FALSE)
}

#' Write an HTML report of a crawl
#'
#' One self-contained HTML page with the run's settings, the comparison, the
#' summary counts, the regions, the genes in the top regions and the plots.
#' Needs the rmarkdown package and pandoc (which comes with RStudio).
#'
#' @param result A `genome_crawl` result (or, in genomecrawlPlus, a
#'   `genome_crawl_reference` result).
#' @param file Output HTML file.
#' @param scores For a reference crawl: optional [arm_scores()] output; computed
#'   when not given.
#' @param title Report title.
#' @param open Open the report in a browser when done.
#' @return The path of the report, invisibly.
#' @examples
#' \donttest{
#' if (rmarkdown::pandoc_available()) {
#'   demo <- simulate_crawl_data()
#'   res <- genome_crawl(demo$counts, demo$samples, demo$annot,
#'                       chrom_sizes = demo$chrom_sizes, design_formula = "~ 0 + group")
#'   crawl_report(res, file.path(tempdir(), "crawl_report.html"), open = FALSE)
#' }
#' }
#' @export
crawl_report <- function(result, file = "genome_crawl_report.html", scores = NULL,
                         title = "Genome crawl report", open = interactive()) {
  if (!requireNamespace("rmarkdown", quietly = TRUE)) stop("crawl_report() needs the rmarkdown package")
  if (!rmarkdown::pandoc_available()) stop("crawl_report() needs pandoc (it comes with RStudio)")
  template <- if (inherits(result, "genome_crawl_reference")) "reference_report.Rmd" else
    if (inherits(result, "genome_crawl")) "crawl_report.Rmd" else
      stop("result must come from genome_crawl() or genome_crawl_reference()")
  pkg <- utils::packageName()
  src <- system.file("rmarkdown", template, package = pkg)
  if (!nzchar(src)) stop("Report template not found in ", pkg)
  work <- tempfile("crawl_report_")
  dir.create(work)
  on.exit(unlink(work, recursive = TRUE), add = TRUE)
  file.copy(src, file.path(work, template))
  out_dir <- dirname(file)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  env <- new.env(parent = globalenv())
  env$result <- result
  env$scores <- scores
  env$report_title <- title
  env$pkg <- pkg
  out <- rmarkdown::render(file.path(work, template), output_file = basename(file),
                           output_dir = normalizePath(out_dir), intermediates_dir = work,
                           envir = env, quiet = TRUE)
  message("Report written to ", out)
  if (open) utils::browseURL(out)
  invisible(out)
}

# ---- Finding help and scripts --------------------------------------------------

#' Open the user guide
#'
#' Opens the package's user guide (the `guide` vignette): which function to
#' use, preparing inputs, running, choosing settings, reading the results and
#' troubleshooting.
#'
#' @return The vignette, invisibly.
#' @examples
#' \dontrun{
#' crawl_guide()
#' }
#' @export
crawl_guide <- function() {
  v <- utils::vignette("guide", package = utils::packageName())
  print(v)
  invisible(v)
}

#' Command-line scripts
#'
#' The paths of the command-line scripts that come with the package, and how
#' to run them from a terminal.
#'
#' @return A named vector of script paths, invisibly; the usage is printed.
#' @examples
#' crawl_scripts()
#' @export
crawl_scripts <- function() {
  dir <- system.file("scripts", package = utils::packageName())
  f <- list.files(dir, pattern = "[.]R$", full.names = TRUE)
  f <- stats::setNames(f, sub("[.]R$", "", basename(f)))
  cat("Command-line scripts (run with Rscript, arguments as key=value):\n\n")
  for (n in names(f)) cat(sprintf("  %s\n    Rscript \"%s\" key=value ...\n\n", n, f[[n]]))
  cat("Example:\n  Rscript \"", f[["genome_crawl"]],
      "\" counts_file=counts.tsv sample_sheet=samples.tsv annotation_file=genes.tsv",
      " design_formula=\"~ 0 + condition\" outdir=crawl_results\n", sep = "")
  invisible(f)
}
