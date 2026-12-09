#!/usr/bin/env Rscript
# =============================================================================
# genome_crawl_reference.R: command-line interface of genomecrawlPlus's
# reference crawl.
#
# The key=value interface of 06_genome_crawl_Reference.R, with its parameters
# and defaults, running the packaged code. Inputs are files in the script's
# layout:
#   expression_file  .rds list with `after` (genes x samples, log scale),
#                    `sample_type`, and optionally `gene_name` and `batch`
#   annotation_file  .rds list (e.g. a DGEList) whose `genes` table has gene
#                    IDs as row names and seqnames, start, end; or a
#                    CSV/TSV with gene_id, chr, start, end
#   artefact_file    CSV with a gene_id column of genes to drop ("" for none)
# The script's correlation of arm scores with tumour composition (its
# deconvolution_file, Wilms-specific) is not part of the package.
#
# Usage
#   Rscript genome_crawl_reference.R expression_file=expr.rds \
#       annotation_file=genes.csv artefact_file= groups=Tumour reference=Normal
#   Find this file with system.file("scripts", "genome_crawl_reference.R",
#   package = "genomecrawlPlus").
# =============================================================================
suppressPackageStartupMessages(library(genomecrawlPlus))

params <- list(
  expression_file   = "results/bulk_fetal_reference/expression_batch_correction.rds",
  annotation_file   = "TCGA_GTEx_Analysis/combinedWTData.RDS",   # DGEList; $genes has coordinates
  artefact_file     = "results/bulk_fetal_reference/DE_dropout_genes_removed.csv",
  reference         = "Reference",
  groups            = "Primary,Recurrent,Metastatic,Normal",
  min_mean_expr     = 6,               # keep genes with mean VST >= this in either group
  window_size       = 10e6,            # crawling window (bp)
  step_size         = 1e6,             # crawl step in "grid" mode
  center_mode       = "grid",          # "grid" | "gene" (window centred on every gene)
  sg_degree         = 2,               # 0 = weighted moving average; 2-3 = classic SG
  kernel            = "uniform",       # "uniform" (true SG) | "tricube" (LOESS-like taper)
  precision_weights = TRUE,            # weight genes by 1 / SE(log2FC)^2
  min_genes         = 10,              # windows with fewer genes are skipped
  chrom_regex       = "^chr([0-9]+|X)$",
  fdr_cutoff        = 0.05,
  min_abs_sg_lfc    = 0.25,            # minimum |SG log2FC| for a significant window
  score_sd          = 3,               # per-sample arm call: beyond reference mean +- this many SD
  run_sensitivity   = TRUE,            # rerun the crawl with other window settings
  outdir            = "results/genome_crawl/genome_wide",
  circos_step       = 2e6,             # bin width of the per-sample circos
  sample_sg_degree  = 0,               # per-sample smoothing degree (0 = weighted moving mean)
  report_dir        = "reports/figures" # report figures genome_crawl_fig1-5; "" = do not write
)
args <- commandArgs(trailingOnly = TRUE)
for (a in args) {
  kv <- regmatches(a, regexpr("=", a), invert = TRUE)[[1]]
  if (length(kv) != 2 || !kv[1] %in% names(params)) stop("Unrecognised argument: ", a)
  old <- params[[kv[1]]]
  params[[kv[1]]] <- if (is.logical(old)) as.logical(kv[2]) else if (is.numeric(old)) as.numeric(kv[2]) else kv[2]
}
p <- params

ex  <- readRDS(p$expression_file)
ann <- if (grepl("\\.rds$", p$annotation_file, ignore.case = TRUE)) readRDS(p$annotation_file)$genes else
  read.delim(p$annotation_file, sep = if (grepl("\\.csv$", p$annotation_file)) "," else "\t", stringsAsFactors = FALSE)
artefacts <- if (p$artefact_file != "") read.csv(p$artefact_file, stringsAsFactors = FALSE)$gene_id else NULL

crawl_args <- intersect(names(p), names(formals(genome_crawl_reference)))
res <- do.call(genome_crawl_reference,
               c(list(expr = ex$after, sample_type = ex$sample_type, annotation = ann,
                      artefacts = artefacts, gene_name = ex$gene_name), p[crawl_args]))
sc   <- arm_scores(res, batch = ex$batch)
sens <- if (p$run_sensitivity) crawl_sensitivity(res) else NULL
prof <- sample_profiles(res, sc)
write_crawl_reference(res, p$outdir, scores = sc, sensitivity = sens, profiles = prof,
                      plots = TRUE, report_dir = p$report_dir)
print(res)
cat(sprintf("\nResults written to %s/\n", normalizePath(p$outdir)))
