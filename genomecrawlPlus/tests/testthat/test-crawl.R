test_that("simulate_crawl_data() gives the script's demo data", {
  d <- simulate_crawl_data()
  expect_equal(dim(d$counts), c(12150L, 6L))
  expect_equal(d$samples$group, rep(c("A", "B"), each = 3))
  expect_named(d$chrom_sizes, c("chr1", "chr2", "chr3", "chr4", "chr5", "chrX"))
  expect_identical(simulate_crawl_data(seed = 1), d)
})

test_that("the demo run reproduces genome_crawl_edgeR.R's tables", {
  r <- demo_run()
  # expected values: the script's own output on the same data (parity/run_parity.sh)
  exp_win <- read_fixture("demo_window_results.tsv.gz")
  exp_reg <- read_fixture("demo_significant_regions.tsv")
  expect_equal(names(r$windows), names(exp_win))
  expect_equal(r$windows$window_id, exp_win$window_id)
  num <- vapply(exp_win, is.numeric, TRUE)
  expect_equal(as.list(r$windows[num]), as.list(exp_win[num]), tolerance = 1e-10)
  expect_equal(r$windows$fry_Direction, exp_win$fry_Direction)
  rownames(exp_reg) <- NULL; reg <- r$regions; rownames(reg) <- NULL
  expect_equal(reg, exp_reg, tolerance = 1e-10)
})

test_that("the first design column minus the second (A - B) is tested", {
  r <- demo_run()
  expect_equal(r$params$contrast, "groupA - groupB")
  # the chr3 60-75 Mb gain planted in group B is reported as "Down"
  chr3 <- r$regions[r$regions$chr == "chr3", ]
  expect_equal(nrow(chr3), 1L)
  expect_equal(chr3$direction, "Down")
  expect_true(chr3$start <= 60e6 && chr3$end >= 75e6)
  chr5 <- r$regions[r$regions$chr == "chr5", ]
  expect_equal(chr5$direction, "Up")

  d <- simulate_crawl_data()
  r2 <- suppressMessages(genome_crawl(d$counts, d$samples, d$annot, chrom_sizes = d$chrom_sizes,
                                      design_formula = "~ 0 + group", contrast = "groupB - groupA"))
  expect_identical(r2$windows, r$windows)
})

test_that("design column names drop the text 'sample_type'", {
  d <- simulate_crawl_data()
  s <- data.frame(sample = d$samples$sample, sample_type = d$samples$group)
  expect_message(genome_crawl(d$counts, s, d$annot, run_aggregate = FALSE),
                 "Design columns: A, B")
  s2 <- data.frame(sample = d$samples$sample, condition = d$samples$group)
  expect_message(genome_crawl(d$counts, s2, d$annot, design_formula = "~ 0 + condition", run_aggregate = FALSE),
                 "Design columns: conditionA, conditionB")
})

test_that("with three groups the first pair is tested", {
  d <- simulate_crawl_data()
  s <- data.frame(sample = d$samples$sample, sample_type = c("A", "A", "B", "B", "C", "C"))
  expect_message(r <- genome_crawl(d$counts, s, d$annot, run_aggregate = FALSE),
                 "Tested contrasts: A_vs_B, A_vs_C, B_vs_C")
  expect_equal(r$params$contrast, c("A - B", "A - C", "B - C"))
  out <- withr_tempdir()
  expect_error(write_crawl(r, out), "values must be length 1")
  expect_true(all(file.exists(file.path(out, c("gene_level_results.tsv", "window_results.tsv",
                                               "significant_regions.tsv")))))
  expect_false(file.exists(file.path(out, "genome_crawl_plots.pdf")))
})

test_that("run_fry = FALSE merges regions on the SG test", {
  d <- simulate_crawl_data()
  r <- suppressMessages(genome_crawl(d$counts, d$samples, d$annot, design_formula = "~ 0 + group",
                                     run_fry = FALSE, run_aggregate = FALSE))
  expect_equal(r$region_basis, "sg")
  expect_false(any(grepl("^fry_|^agg_", names(r$windows))))
  expect_equal(r$significant, r$windows$sg_FDR < 0.05)
})

test_that("gene-centred windows are named by their centre", {
  d <- simulate_crawl_data()
  keep <- d$annot$chr %in% c("chr3", "chr5")
  r <- suppressMessages(genome_crawl(d$counts[keep, ], d$samples, d$annot[keep, ], design_formula = "~ 0 + group",
                                     center_mode = "gene", run_fry = FALSE, run_aggregate = FALSE))
  expect_true(all(grepl("@[0-9]+$", r$windows$window_id)))
  expect_equal(nrow(r$windows), sum(r$windows$n_genes >= 5))
})

test_that("arguments are checked as in the script", {
  d <- simulate_crawl_data()
  expect_error(genome_crawl(d$counts, d$samples, d$annot, sg_degree = 5, min_genes = 5))
  expect_error(genome_crawl(d$counts, d$samples, d$annot, center_mode = "other"))
  expect_error(genome_crawl(d$counts, d$samples, d$annot, kernel = "gaussian"))
  s <- d$samples; s$sample[1] <- "X1"
  expect_error(suppressMessages(genome_crawl(d$counts, s, d$annot, design_formula = "~ 0 + group")),
               "Samples not found in counts: X1")
  a <- d$annot; a$chr <- "scaffold_1"
  expect_error(suppressMessages(genome_crawl(d$counts, d$samples, a, design_formula = "~ 0 + group")),
               "No genes could be matched")
})

test_that("genome_crawl() writes nothing and draws nothing", {
  before <- list.files(tempdir(), recursive = TRUE)
  r <- demo_run()
  expect_identical(list.files(tempdir(), recursive = TRUE), before)
  expect_s3_class(r, "genome_crawl")
  expect_output(print(r), "Genome crawl summary")
})
