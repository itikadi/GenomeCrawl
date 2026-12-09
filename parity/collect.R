# Sourced after a run, in the same R session: saves the run's results and the
# data behind its plots. Usage (from run_parity.sh):
#   Rscript -e 'source(script); source("collect.R"); collect(kind, out)' key=value ...
built <- function(pl) { set.seed(42); lapply(ggplot2::ggplot_build(pl)$data, as.data.frame) }
collect <- function(kind, out) {
  e <- globalenv()
  x <- switch(kind,
    basic_orig = list(genes = e$gt, windows = e$win, regions = e$regions,
                      plots = lapply(e$plots, built)),
    basic_pkg  = list(genes = e$res$genes, windows = e$res$windows, regions = e$res$regions,
                      plots = lapply(plot_crawl(e$res), built)),
    ref_orig = list(comparisons = e$res, regions = e$regions, arms = e$arms, scores = e$scores,
                    score_z = e$score_z, calls = e$calls, call_summary = e$call_summary, sens = e$sens,
                    profiles = list(windows = e$circ_win, sg = e$sample_sg),
                    plots = lapply(list(s1 = e$s1, s2 = e$s2, zoom = e$zoom_plot, a1 = e$a1, a2 = e$a2), built)),
    ref_pkg = {
      pl <- genomecrawlPlus::plot_crawl_reference(e$res, e$sc)
      list(comparisons = e$res$comparisons, regions = e$res$regions, arms = e$res$arms, scores = e$sc$scores,
           score_z = e$sc$score_z, calls = e$sc$calls, call_summary = e$sc$call_summary, sens = e$sens,
           profiles = e$prof[c("windows", "sg")],
           plots = lapply(list(s1 = pl$summary[[1]], s2 = pl$summary[[2]], zoom = pl$zoom,
                               a1 = pl$arm_scores[[1]], a2 = pl$arm_scores[[2]]), built))
    })
  saveRDS(x, out)
}
