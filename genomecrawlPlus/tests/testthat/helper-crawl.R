# The demo run, as genome_crawl_edgeR.R runs it with counts_file= (empty)
# and design_formula="~ 0 + group". Computed once per test session.
demo_run <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      d <- simulate_crawl_data()
      cache <<- suppressMessages(genome_crawl(d$counts, d$samples, d$annot, chrom_sizes = d$chrom_sizes,
                                              design_formula = "~ 0 + group"))
    }
    cache
  }
})
read_fixture <- function(f) utils::read.delim(test_path("fixtures", f), check.names = FALSE, stringsAsFactors = FALSE)
