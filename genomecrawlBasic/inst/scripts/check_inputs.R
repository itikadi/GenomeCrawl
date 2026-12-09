#!/usr/bin/env Rscript
# =============================================================================
# check_inputs.R: check the input files of genome_crawl.R before running it.
#
# Reads the files as genome_crawl.R does and reports which samples, genes,
# chromosomes and comparison the crawl will use, and anything that would stop
# it. Nothing is fitted, so it takes seconds. Exits with status 1 when there
# is a problem.
#
# Usage
#   Rscript check_inputs.R counts_file=counts.tsv sample_sheet=samples.tsv \
#       annotation_file=genes.tsv design_formula="~ 0 + condition"
#
#   Takes the same file and matching arguments as genome_crawl.R.
# =============================================================================
suppressPackageStartupMessages(library(genomecrawlBasic))

params <- list(
  counts_file        = "countsMatrix.csv",
  sample_sheet       = "metaData.csv",
  annotation_file    = "annotationFile.csv",
  gtf_file           = "",
  chrom_sizes_file   = "",
  sample_col         = "sample",
  design_formula     = "~ 0 + sample_type",
  window_size        = 10e6,
  step_size          = 1e6,
  min_genes          = 5,
  chrom_regex        = "^(chr)?([0-9]+|X|Y)$",
  strip_gene_version = TRUE
)

args <- commandArgs(trailingOnly = TRUE)
for (a in args) {
  kv <- regmatches(a, regexpr("=", a), invert = TRUE)[[1]]
  if (length(kv) != 2) stop("Unrecognised argument: ", a)
  if (!kv[1] %in% names(params)) next        # genome_crawl.R settings not needed here
  old <- params[[kv[1]]]
  params[[kv[1]]] <- if (is.logical(old)) as.logical(kv[2])
                     else if (is.numeric(old)) as.numeric(kv[2]) else kv[2]
}
p <- params

for (f in c(p$counts_file, p$sample_sheet, p$annotation_file, p$gtf_file, p$chrom_sizes_file))
  if (nzchar(f) && !file.exists(f)) stop("File not found: ", f)
inp <- read_crawl_inputs(p$counts_file, p$sample_sheet, p$annotation_file, p$gtf_file,
                         chrom_sizes_file = p$chrom_sizes_file)
chk <- check_crawl_inputs(inp$counts, inp$samples, inp$annotation, chrom_sizes = inp$chrom_sizes,
                          sample_col = p$sample_col, design_formula = p$design_formula,
                          window_size = p$window_size, step_size = p$step_size,
                          min_genes = p$min_genes, chrom_regex = p$chrom_regex,
                          strip_gene_version = p$strip_gene_version)
print(chk)
if (!chk$ok) quit(status = 1)
