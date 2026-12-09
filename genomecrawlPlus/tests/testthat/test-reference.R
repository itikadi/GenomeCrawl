ref_run <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      x <- make_reference_input()
      res <- suppressMessages(genome_crawl_reference(x$expression$after, x$expression$sample_type,
                                                     x$annotation$genes, groups = "Primary,Normal",
                                                     artefacts = x$artefacts, gene_name = x$expression$gene_name))
      cache <<- list(input = x, res = res)
    }
    cache
  }
})
read_csv_fixture <- function(f) utils::read.csv(test_path("fixtures", f), stringsAsFactors = FALSE)
same_table <- function(obj, f) {
  e <- read_csv_fixture(f); obj <- as.data.frame(obj); rownames(obj) <- NULL
  for (j in names(obj)) if (is.factor(obj[[j]])) obj[[j]] <- as.character(obj[[j]])
  expect_equal(names(obj), names(e))
  expect_equal(obj, e, tolerance = 1e-10, ignore_attr = TRUE)
}

test_that("the reference crawl reproduces 06_genome_crawl_Reference.R's tables", {
  r <- ref_run()$res
  # expected values: the script's own output on the same data (parity/run_parity.sh)
  same_table(r$regions, "ref_regions_Reference.csv")
  same_table(r$arms, "ref_arms_Reference.csv")
  expect_s3_class(r, "genome_crawl_reference")
  expect_named(r$comparisons, c("Primary", "Normal"))
  expect_output(print(r), "Genome crawl vs fetal kidney")
})

test_that("the planted shifts are found where the script finds them", {
  r <- ref_run()$res
  # chr7 40-70 Mb +0.3 in all Normal samples: a merged region
  n7 <- r$regions[r$regions$comparison == "Normal vs Reference", ]
  expect_equal(nrow(n7), 1L)
  expect_equal(n7$chr, "chr7"); expect_equal(n7$direction, "Up")
  # 1q +0.6 in 6 of 12 Primary samples: an arm-level shift, no window region
  a <- r$arms
  w1q <- a$weighted_logFC[a$group == "Primary" & a$arm == "1q"]
  expect_gt(w1q, 0.25)
  expect_lt(abs(a$weighted_logFC[a$group == "Normal" & a$arm == "1q"]), 0.05)
  expect_false(any(r$regions$chr == "chr1"))
})

test_that("arm scores and calls match the script", {
  x <- ref_run(); sc <- arm_scores(x$res, batch = x$input$expression$batch)
  same_table(sc$call_summary, "ref_arm_score_calls_summary.csv")
  expect_equal(names(sc$per_sample)[1:3], c("sample", "sample_type", "batch"))
  expect_false("batch" %in% names(arm_scores(x$res)$per_sample))
  # the six 1q-gained Primary samples (columns 9-14) score above the reference range
  expect_equal(unname(sc$calls[9:20, "1q"]), rep(c("High", ""), each = 6))
})

test_that("sensitivity reruns match the script", {
  s <- suppressMessages(crawl_sensitivity(ref_run()$res))
  same_table(s, "ref_sensitivity.csv")
  expect_equal(s$r_SG[s$variant == "main run"], c(1, 1))
  s2 <- suppressMessages(crawl_sensitivity(ref_run()$res, variants = list(w = list(window_size = 5e6)), target_arm = "16q"))
  expect_true("frac_16q_up" %in% names(s2))
})

test_that("per-sample profiles have one row per window and one column per sample", {
  x <- ref_run(); sc <- arm_scores(x$res); pr <- sample_profiles(x$res, sc)
  expect_equal(ncol(pr$sg), ncol(x$input$expression$after))
  expect_equal(nrow(pr$sg), nrow(pr$windows))
  expect_true(all(abs(pr$sg) <= 2 + 1e-12))
})

test_that("annotation as gene_id/chr columns or as the script's DGEList genes table", {
  x <- ref_run()$input; a <- x$annotation$genes
  b <- data.frame(gene_id = rownames(a), chr = a$seqnames, start = a$start, end = a$end)
  r2 <- suppressMessages(genome_crawl_reference(x$expression$after, x$expression$sample_type, b,
                                                groups = c("Primary", "Normal"), artefacts = x$artefacts,
                                                gene_name = x$expression$gene_name))
  expect_identical(r2$regions, ref_run()$res$regions)
  expect_error(genome_crawl_reference(x$expression$after, x$expression$sample_type, b),
               "Sample types not in expression file: Recurrent, Metastatic")
})

test_that("plots and files", {
  x <- ref_run(); sc <- arm_scores(x$res)
  pl <- plot_crawl_reference(x$res, sc)
  expect_named(pl, c("tracks", "summary", "zoom", "arm_scores"))
  expect_named(pl$tracks, c("Primary", "Normal"))
  expect_named(plot_crawl_reference(x$res), c("tracks", "summary", "zoom"))
  d <- withr_tempdir()
  write_crawl_reference(x$res, d, scores = sc, plots = FALSE)
  expect_setequal(list.files(d), c("genes_Reference_vs_Primary.csv", "genes_Reference_vs_Normal.csv",
                                   "windows_Reference_vs_Primary.csv", "windows_Reference_vs_Normal.csv",
                                   "regions_Reference.csv", "arms_Reference.csv", "run_info.txt",
                                   "arm_scores_per_sample.csv", "arm_score_calls_summary.csv"))
  skip_if_not_installed("circlize"); skip_if_not_installed("ComplexHeatmap")
  pr <- sample_profiles(x$res, sc); d2 <- withr_tempdir()
  write_crawl_reference(x$res, d2, scores = sc, profiles = pr)
  expect_true(all(file.exists(file.path(d2, c("genome_crawl_Reference_tracks.pdf", "genome_crawl_Reference_summary.png",
                                              "genome_crawl_Reference_circos.png", "genome_crawl_Reference_circos_samples.png",
                                              "per_sample_SG.rds")))))
})
