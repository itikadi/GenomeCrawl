#' genomecrawlPlus: the genome crawl, plus a reference-group crawl
#'
#' Finds regional shifts in gene expression along the genome, such as those
#' caused by copy-number gains and losses. A window (10 Mb by default) slides
#' along each chromosome; in each window a Savitzky-Golay local polynomial
#' smooths the genes' log2 fold changes against position, and `fry` tests the
#' window's genes together. Significant neighbouring windows are merged into
#' regions.
#'
#' The package has two crawls:
#' \describe{
#'   \item{[genome_crawl()]}{raw counts, two groups (edgeR), as in
#'     genomecrawlBasic.}
#'   \item{[genome_crawl_reference()]}{normalized log-scale expression (e.g.
#'     VST), each group against a reference group (limma), with
#'     chromosome-arm tests, per-sample arm scores, sensitivity reruns and
#'     circos figures.}
#' }
#'
#' The genome crawl was developed by Tobias K. Karakach,
#' PhD, Professor in the Department of Pharmacology, Dalhousie University.
#' The package computes exactly what
#' the original scripts `genome_crawl_edgeR.R` and
#' `06_genome_crawl_Reference.R` compute.
#'
#' @section Getting started with the reference crawl:
#' \enumerate{
#'   \item Prepare log-scale expression, e.g. `DESeq2::vst()`; take the inputs
#'     from it with [reference_inputs_from()].
#'   \item Check them with [check_reference_inputs()].
#'   \item Run [genome_crawl_reference()], setting `reference`, `groups` and
#'     `min_mean_expr` for your data ([reference_parameters()] explains each
#'     setting).
#'   \item Score samples with [arm_scores()]; check robustness with
#'     [crawl_sensitivity()].
#'   \item Look at the results: [crawl_report()] for an HTML report,
#'     [region_genes()], [plot_crawl_reference()], [plot_crawl_circos()], and
#'     [write_crawl_reference()] to save everything.
#' }
#' For the count crawl, see the steps in `?genome_crawl` and the guide. The
#' user guide, `crawl_guide()` or `vignette("guide", package =
#' "genomecrawlPlus")`, covers both crawls step by step.
#'
#' @section Main functions:
#' \describe{
#'   \item{Run}{[genome_crawl()], [genome_crawl_reference()]}
#'   \item{Inputs}{[read_crawl_inputs()], [crawl_inputs_from()],
#'     [reference_inputs_from()], [write_example_inputs()],
#'     [simulate_crawl_data()], [hg38_centromeres()]}
#'   \item{Before running}{[check_crawl_inputs()], [check_reference_inputs()],
#'     [set_comparison()], [crawl_parameters()], [reference_parameters()]}
#'   \item{Results}{[plot_crawl()], [plot_crawl_reference()],
#'     [plot_crawl_circos()], [region_genes()], [arm_scores()],
#'     [crawl_sensitivity()], [sample_profiles()], [crawl_report()],
#'     [write_crawl()], [write_crawl_reference()]}
#'   \item{Help}{[crawl_guide()], [crawl_scripts()]}
#' }
#'
#' @seealso `citation("genomecrawlPlus")`
#' @keywords internal
"_PACKAGE"
