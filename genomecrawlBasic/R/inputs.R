# Input reading, as in the "Load inputs" section of genome_crawl_edgeR.R.
# The helpers below are the script's own, unchanged.

read_table_auto <- function(f) {
  sep <- if (grepl("\\.csv(\\.gz)?$", f, ignore.case = TRUE)) "," else "\t"
  utils::read.delim(f, sep = sep, check.names = FALSE, stringsAsFactors = FALSE,
                    comment.char = "#")
}

find_col <- function(df, choices) {
  hit <- match(tolower(choices), tolower(names(df)))
  hit <- hit[!is.na(hit)]
  if (length(hit)) names(df)[hit[1]] else NA_character_
}

# Collapse featureCounts-style "a;b;c" fields
first_field <- function(x) sub(";.*", "", as.character(x))
min_field   <- function(x) vapply(strsplit(as.character(x), ";"), function(v) min(as.numeric(v)), 0)
max_field   <- function(x) vapply(strsplit(as.character(x), ";"), function(v) max(as.numeric(v)), 0)

#' Read the genome crawl's input files
#'
#' Reads a counts table, a sample sheet and gene coordinates the way
#' `genome_crawl_edgeR.R` does. Files ending in `.csv` (or `.csv.gz`) are read
#' as comma-separated, anything else as tab-separated; lines starting with `#`
#' are skipped.
#'
#' Gene coordinates come from, in this order: `annotation_file` (columns
#' `gene_id`, `chr`, `start`, `end`, or aliases such as `seqnames`, `chrom`,
#' `start_position`), `gtf_file` (needs the rtracklayer package; `gene`
#' records, or the span of each gene's exons when there are none), or the
#' `Chr`/`Start`/`End` columns of featureCounts output.
#'
#' @param counts_file Genes x samples raw counts. The first column holds gene
#'   IDs. featureCounts output is accepted.
#' @param sample_sheet One row per sample.
#' @param annotation_file Gene coordinates table, or `""`.
#' @param gtf_file GTF file, or `""`.
#' @param chrom_sizes_file Optional two-column file, chromosome and length,
#'   no header; `""` for none.
#' @return A list with `counts` (numeric matrix, genes x samples), `samples`
#'   (data frame), `annotation` (data frame: `gene_id`, `chr`, `start`, `end`)
#'   and `chrom_sizes` (named numeric vector, or `NULL`), ready for
#'   [genome_crawl()].
#' @export
read_crawl_inputs <- function(counts_file, sample_sheet, annotation_file = "",
                              gtf_file = "", chrom_sizes_file = "") {
  raw <- read_table_auto(counts_file)
  fc_cols <- c("Chr", "Start", "End", "Strand", "Length")
  annot <- NULL
  if (all(fc_cols %in% names(raw))) {             # featureCounts output
    annot <- data.frame(gene_id = raw[[1]], chr = first_field(raw$Chr),
                        start = min_field(raw$Start), end = max_field(raw$End))
    raw <- raw[, setdiff(names(raw), fc_cols), drop = FALSE]
  }
  counts <- as.matrix(raw[, -1, drop = FALSE])
  rownames(counts) <- raw[[1]]
  mode(counts) <- "numeric"

  samples <- read_table_auto(sample_sheet)

  if (annotation_file != "") {
    a  <- read_table_auto(annotation_file)
    cg <- find_col(a, c("gene_id", "geneid", "gene", "id", "ensembl_gene_id"))
    cc <- find_col(a, c("chr", "chrom", "chromosome", "seqnames", "seqname", "chromosome_name"))
    cs <- find_col(a, c("start", "start_position", "txstart", "gene_start"))
    ce <- find_col(a, c("end", "end_position", "txend", "gene_end"))
    if (anyNA(c(cg, cc, cs, ce))) stop("annotation_file needs gene_id, chr, start, end columns")
    annot <- data.frame(gene_id = a[[cg]], chr = as.character(a[[cc]]),
                        start = as.numeric(a[[cs]]), end = as.numeric(a[[ce]]))
  } else if (gtf_file != "") {
    if (!requireNamespace("rtracklayer", quietly = TRUE)) stop("gtf_file requires the rtracklayer package")
    gr <- rtracklayer::import(gtf_file)
    g  <- data.frame(gene_id = gr$gene_id, type = as.character(gr$type),
                     chr = as.character(GenomicRanges::seqnames(gr)),
                     start = BiocGenerics::start(gr), end = BiocGenerics::end(gr))
    g  <- g[!is.na(g$gene_id), ]
    if (any(g$type == "gene")) {
      annot <- g[g$type == "gene", c("gene_id", "chr", "start", "end")]
    } else {                                      # no gene records: span of exons
      g <- g[g$type == "exon", ]
      annot <- data.frame(gene_id = unique(g$gene_id))
      annot$chr   <- g$chr[match(annot$gene_id, g$gene_id)]
      annot$start <- tapply(g$start, g$gene_id, min)[annot$gene_id]
      annot$end   <- tapply(g$end,   g$gene_id, max)[annot$gene_id]
    }
  }
  if (is.null(annot)) stop("Provide annotation_file, gtf_file, or featureCounts output with coordinates")

  chrom_sizes <- if (chrom_sizes_file != "") read_chrom_sizes(chrom_sizes_file) else NULL
  list(counts = counts, samples = samples, annotation = annot, chrom_sizes = chrom_sizes)
}

#' Read a chromosome sizes file
#'
#' @param chrom_sizes_file Two columns, chromosome and length, tab-separated,
#'   no header (for example a UCSC `.chrom.sizes` file).
#' @return Named numeric vector of chromosome lengths.
#' @export
read_chrom_sizes <- function(chrom_sizes_file) {
  cs <- utils::read.delim(chrom_sizes_file, header = FALSE, stringsAsFactors = FALSE)
  stats::setNames(as.numeric(cs[[2]]), cs[[1]])
}
