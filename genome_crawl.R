#!/usr/bin/env Rscript
# =============================================================================
# genome_crawl.R: command-line interface of genomecrawlBasic.
#
# The key=value interface of genome_crawl_edgeR.R, with the same parameters and
# defaults, running the packaged code.
#
# Usage
#   Rscript genome_crawl.R counts_file= design_formula="~ 0 + group"   # demo
#   Rscript genome_crawl.R \
#       counts_file=counts.tsv sample_sheet=samples.tsv \
#       annotation_file=genes.tsv design_formula="~ 0 + sample_type"
#
#   Find this file with system.file("scripts", "genome_crawl.R",
#   package = "genomecrawlBasic"). Any parameter below can be set as key=value.
#   As in the script, the default counts_file is "countsMatrix.csv"; set
#   counts_file= (empty) to run the demo on simulated data.
# =============================================================================
suppressPackageStartupMessages(library(genomecrawlBasic))

params <- list(
  counts_file        = "countsMatrix.csv",
  sample_sheet       = "metaData.csv",
  annotation_file    = "annotationFile.csv",
  gtf_file           = "",
  chrom_sizes_file   = "",            # optional: chr <tab> length; else max gene end
  sample_col         = "sample",
  design_formula     = "~ 0 + sample_type",
  contrast           = "groupB - groupA",
  window_size        = 10e6,          # 10 Mb crawling window
  step_size          = 1e6,           # crawl step in "grid" mode
  center_mode        = "grid",        # "grid" | "gene" (window centred on every gene)
  sg_degree          = 2,             # 0 = weighted moving average; 2-3 = classic SG
  kernel             = "uniform",     # "uniform" (true SG) | "tricube" (LOESS-like taper)
  precision_weights  = TRUE,          # weight genes by 1 / SE(log2FC)^2
  min_genes          = 5,             # windows with fewer genes are skipped
  chrom_regex        = "^(chr)?([0-9]+|X|Y)$",
  strip_gene_version = TRUE,          # ENSG0000.12 -> ENSG0000 when matching annotation
  run_fry            = TRUE,
  run_aggregate      = TRUE,
  fdr_cutoff         = 0.05,
  outdir             = "genome_crawl_results",
  seed               = 1
)

args <- commandArgs(trailingOnly = TRUE)
for (a in args) {
  kv <- regmatches(a, regexpr("=", a), invert = TRUE)[[1]]
  if (length(kv) != 2 || !kv[1] %in% names(params)) stop("Unrecognised argument: ", a)
  old <- params[[kv[1]]]
  params[[kv[1]]] <- if (is.logical(old)) as.logical(kv[2])
                     else if (is.numeric(old)) as.numeric(kv[2]) else kv[2]
}
p <- params
stopifnot(p$center_mode %in% c("grid", "gene"),
          p$kernel %in% c("uniform", "tricube"),
          p$sg_degree >= 0, p$min_genes > p$sg_degree,
          p$window_size > 0, p$step_size > 0)
dir.create(p$outdir, showWarnings = FALSE, recursive = TRUE)
set.seed(p$seed)
options(scipen = 999)

chrom_sizes <- NULL
if (p$counts_file == "") {
  message("No counts_file given: running demo on simulated data.")
  demo        <- simulate_crawl_data(seed = NULL)   # seed already set above, as in the script
  counts      <- demo$counts
  samples     <- demo$samples
  annot       <- demo$annot
  chrom_sizes <- demo$chrom_sizes
} else {
  inp     <- read_crawl_inputs(p$counts_file, p$sample_sheet, p$annotation_file, p$gtf_file)
  counts  <- inp$counts
  samples <- inp$samples
  annot   <- inp$annotation
}
if (p$chrom_sizes_file != "") chrom_sizes <- read_chrom_sizes(p$chrom_sizes_file)

crawl_args <- setdiff(names(formals(genome_crawl)), c("counts", "samples", "annotation", "chrom_sizes"))
res <- do.call(genome_crawl, c(list(counts = counts, samples = samples, annotation = annot,
                                    chrom_sizes = chrom_sizes), p[crawl_args]))

# run_info.txt lists every parameter of this run, as the script's does
p$contrast <- res$params$contrast
res$params <- p
write_crawl(res, p$outdir, plots = TRUE)
print(res)
cat(sprintf("\nResults written to %s/\n", normalizePath(p$outdir)))
