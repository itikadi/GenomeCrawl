test_that("check_crawl_inputs passes the demo and names the comparison", {
  d <- simulate_crawl_data()
  chk <- check_crawl_inputs(d$counts, d$samples, d$annot, chrom_sizes = d$chrom_sizes,
                            design_formula = "~ 0 + group")
  expect_s3_class(chk, "crawl_check")
  expect_true(chk$ok)
  expect_equal(chk$comparison, "groupA - groupB")
  expect_equal(nrow(chk$genes_per_chromosome), 6)
  expect_output(print(chk), "Ready to run")
})

test_that("check_crawl_inputs finds the usual input problems", {
  d <- simulate_crawl_data()
  status <- function(chk, item) chk$checks$status[chk$checks$item == item]
  s2 <- d$samples; s2$sample[1] <- "X1"
  chk <- check_crawl_inputs(d$counts, s2, d$annot, design_formula = "~ 0 + group")
  expect_false(chk$ok); expect_true("problem" %in% status(chk, "Samples"))
  a2 <- d$annot; a2$chr <- sub("chr", "NC_0000", a2$chr)
  chk <- check_crawl_inputs(d$counts, d$samples, a2, design_formula = "~ 0 + group")
  expect_false(chk$ok); expect_true("problem" %in% status(chk, "Gene IDs"))
  a3 <- d$annot; a3$gene_id <- paste0("X", a3$gene_id)
  expect_false(check_crawl_inputs(d$counts, d$samples, a3, design_formula = "~ 0 + group")$ok)
  chk <- check_crawl_inputs(d$counts / 3, d$samples, d$annot, design_formula = "~ 0 + group")
  expect_true("warning" %in% status(chk, "Counts"))
  chk <- check_crawl_inputs(d$counts, d$samples, d$annot, design_formula = "~ group")
  expect_true("warning" %in% status(chk, "Design"))
  chk <- check_crawl_inputs(d$counts, d$samples, d$annot, design_formula = "~ 0 + nothere")
  expect_false(chk$ok)
  s3 <- d$samples; s3$group <- c("A", "B", "C", "A", "B", "C")
  chk <- check_crawl_inputs(d$counts, s3, d$annot, design_formula = "~ 0 + group")
  expect_true("note" %in% status(chk, "Comparison"))
})

test_that("set_comparison puts the numerator first and genome_crawl follows it", {
  d <- simulate_crawl_data()
  expect_message(set_comparison(d$samples, "group", "B"), "B - A")
  s <- suppressMessages(set_comparison(d$samples, "group", "B"))
  expect_equal(levels(s$group), c("B", "A"))
  expect_equal(check_crawl_inputs(d$counts, s, d$annot, design_formula = "~ 0 + group")$comparison,
               "groupB - groupA")
  expect_error(set_comparison(d$samples, "group", "Z"), "not a value")
  expect_error(set_comparison(d$samples, "nothere", "B"), "no column")
  res <- suppressMessages(genome_crawl(d$counts, s, d$annot, chrom_sizes = d$chrom_sizes,
                                       design_formula = "~ 0 + group"))
  r3 <- res$regions[res$regions$chr == "chr3", ]
  expect_equal(r3$direction[which.max(r3$n_windows)], "Up")      # gain planted in B
  g <- region_genes(res, which(res$regions$chr == "chr3")[1])
  expect_true(all(g$chr == "chr3"))
  expect_true(all(c("gene_id", "logFC", "FDR") %in% names(g)))
  expect_equal(nrow(region_genes(res, data.frame(chr = "chr9", start = 0, end = 1e6))), 0)
  expect_error(region_genes(res, 99), "between")
})

test_that("write_example_inputs writes files read_crawl_inputs reads back", {
  f <- suppressMessages(write_example_inputs(file.path(tempdir(), "ex_inputs")))
  expect_true(all(file.exists(f)))
  inp <- read_crawl_inputs(f[["counts"]], f[["samples"]], annotation_file = f[["genes"]],
                           chrom_sizes_file = f[["chrom_sizes"]])
  d <- simulate_crawl_data()
  expect_equal(unname(inp$counts), unname(d$counts * 1))
  expect_equal(inp$chrom_sizes, d$chrom_sizes)
  expect_equal(inp$annotation$start, d$annot$start)
})

test_that("crawl_inputs_from takes inputs from a DGEList", {
  d <- simulate_crawl_data()
  y <- edgeR::DGEList(d$counts, group = d$samples$group, genes = d$annot)
  inp <- crawl_inputs_from(y)
  expect_equal(inp$counts, d$counts)
  expect_equal(inp$samples$sample, d$samples$sample)
  expect_equal(inp$annotation$chr, d$annot$chr)
  expect_error(crawl_inputs_from(edgeR::DGEList(d$counts)), "No gene coordinates")
  expect_error(crawl_inputs_from(list()), "DGEList")
})

test_that("crawl_inputs_from takes inputs from a SummarizedExperiment", {
  skip_if_not_installed("SummarizedExperiment")
  d <- simulate_crawl_data()
  se <- suppressWarnings(SummarizedExperiment::SummarizedExperiment(
    list(counts = d$counts),
    rowRanges = GenomicRanges::GRanges(d$annot$chr, IRanges::IRanges(d$annot$start, d$annot$end)),
    colData = data.frame(group = d$samples$group, row.names = d$samples$sample)))
  inp <- crawl_inputs_from(se)
  expect_equal(inp$counts, d$counts)
  expect_equal(inp$samples$group, d$samples$group)
  expect_equal(inp$annotation$start, d$annot$start)
})

test_that("crawl_parameters covers genome_crawl's settings with their defaults", {
  p <- crawl_parameters()
  expect_setequal(p$parameter, setdiff(names(formals(genome_crawl)), c("counts", "samples", "annotation", "chrom_sizes")))
  expect_equal(p$default[p$parameter == "window_size"], "1e+07")
})

test_that("crawl_report writes an HTML report", {
  skip_if_not_installed("rmarkdown")
  skip_if_not(rmarkdown::pandoc_available())
  d <- simulate_crawl_data()
  res <- suppressMessages(genome_crawl(d$counts, d$samples, d$annot, chrom_sizes = d$chrom_sizes,
                                       design_formula = "~ 0 + group"))
  out <- suppressMessages(crawl_report(res, file.path(tempdir(), "rep", "report.html"), open = FALSE))
  expect_true(file.exists(out))
  html <- paste(readLines(out, warn = FALSE), collapse = "\n")
  expect_match(html, "Comparison: groupA - groupB")
  expect_match(html, "Tobias K. Karakach")
})

test_that("crawl_scripts lists the command-line scripts", {
  expect_output(crawl_scripts(), "genome_crawl")
  f <- NULL
  utils::capture.output(f <- crawl_scripts())
  expect_true(all(c("genome_crawl", "check_inputs") %in% names(f)))
  expect_true(all(file.exists(f)))
})
