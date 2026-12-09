#' genomecrawlBasic: the genome crawl for raw RNA-seq counts
#'
#' Finds regional shifts in gene expression along the genome, such as those
#' caused by copy-number gains and losses, by comparing two groups of samples.
#' A window (10 Mb by default) slides along each chromosome; in each window a
#' Savitzky-Golay local polynomial smooths the genes' log2 fold changes
#' against position, and `fry` tests the window's genes together. Significant
#' neighbouring windows are merged into regions.
#'
#' The genome crawl was developed by Tobias K. Karakach,
#' PhD, Professor in the Department of Pharmacology, Dalhousie University.
#' The package computes exactly what
#' the original script `genome_crawl_edgeR.R` computes.
#'
#' @section Getting started:
#' \enumerate{
#'   \item Read your files with [read_crawl_inputs()], or take them from an
#'     edgeR or Bioconductor object with [crawl_inputs_from()]. To see the
#'     file formats, write example files with [write_example_inputs()].
#'   \item Choose the comparison with [set_comparison()] (the first group is
#'     the numerator).
#'   \item Check the inputs with [check_crawl_inputs()].
#'   \item Run [genome_crawl()].
#'   \item Look at the results: print the result, [plot_crawl()],
#'     [region_genes()], [crawl_report()] for an HTML report, and
#'     [write_crawl()] to save the tables.
#' }
#' The user guide, `crawl_guide()` or `vignette("guide", package =
#' "genomecrawlBasic")`, covers each step; [crawl_parameters()] explains the
#' settings; [crawl_scripts()] gives the command-line scripts.
#'
#' @section Main functions:
#' \describe{
#'   \item{Run}{[genome_crawl()]}
#'   \item{Inputs}{[read_crawl_inputs()], [read_chrom_sizes()],
#'     [crawl_inputs_from()], [write_example_inputs()],
#'     [simulate_crawl_data()]}
#'   \item{Before running}{[check_crawl_inputs()], [set_comparison()],
#'     [crawl_parameters()]}
#'   \item{Results}{[plot_crawl()], [region_genes()], [crawl_report()],
#'     [write_crawl()]}
#'   \item{Help}{[crawl_guide()], [crawl_scripts()]}
#' }
#'
#' @seealso `citation("genomecrawlBasic")`
#' @keywords internal
"_PACKAGE"
