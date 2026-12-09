test_that("write_crawl() writes the script's files", {
  r <- demo_run(); d <- withr_tempdir()
  write_crawl(r, d)
  expect_setequal(list.files(d), c("gene_level_results.tsv", "window_results.tsv", "significant_regions.tsv",
                                   "run_info.txt", "genome_crawl_plots.pdf"))
  w <- utils::read.delim(file.path(d, "window_results.tsv"))
  expect_equal(nrow(w), nrow(r$windows))
  expect_false(any(grepl("e-", readLines(file.path(d, "window_results.tsv"))[2:20])))  # scipen = 999
  expect_true(any(grepl("^window_size = ", readLines(file.path(d, "run_info.txt")))))
  d2 <- withr_tempdir(); write_crawl(r, d2, plots = FALSE)
  expect_false(file.exists(file.path(d2, "genome_crawl_plots.pdf")))
})

test_that("plot_crawl() returns one plot per track", {
  r <- demo_run()
  pl <- plot_crawl(r)
  expect_length(pl, 3)
  for (x in pl) expect_s3_class(x, "ggplot")
})
