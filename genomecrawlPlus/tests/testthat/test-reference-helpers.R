test_that("check_reference_inputs passes good input and finds problems", {
  ri <- make_reference_input(); ex <- ri$expression; ann <- ri$annotation$genes
  chk <- check_reference_inputs(ex$after, ex$sample_type, ann, reference = "Reference",
                                groups = c("Primary", "Normal"), artefacts = ri$artefacts)
  expect_true(chk$ok)
  expect_equal(chk$comparison, c("Primary vs Reference", "Normal vs Reference"))
  expect_true(all(c("comparison", "chr", "genes_passing", "windows") %in% names(chk$genes_per_chromosome)))
  status <- function(chk, item) chk$checks$status[chk$checks$item == item]
  # default groups are not in this data
  expect_false(check_reference_inputs(ex$after, ex$sample_type, ann)$ok)
  # chromosome names without "chr"
  a2 <- ann; a2$seqnames <- sub("chr", "", a2$seqnames)
  expect_false(check_reference_inputs(ex$after, ex$sample_type, a2, reference = "Reference", groups = "Primary")$ok)
  # raw counts
  chk <- check_reference_inputs(round(2^ex$after * 10), ex$sample_type, ann, reference = "Reference", groups = "Primary")
  expect_true("warning" %in% status(chk, "Expression"))
  # a chromosome with no gene above min_mean_expr
  E <- ex$after; E[ann$seqnames == "chr18", ] <- 1
  chk <- check_reference_inputs(E, ex$sample_type, ann, reference = "Reference", groups = "Primary")
  expect_false(chk$ok)
  expect_match(paste(chk$checks$detail, collapse = " "), "chr18")
})

test_that("reference_inputs_from and region_genes work with a reference crawl", {
  skip_if_not_installed("SummarizedExperiment")
  ri <- make_reference_input(); ex <- ri$expression; ann <- ri$annotation$genes
  se <- suppressWarnings(SummarizedExperiment::SummarizedExperiment(
    list(vst = ex$after),
    rowRanges = GenomicRanges::GRanges(ann$seqnames, IRanges::IRanges(ann$start, ann$end),
                                       gene_name = ex$gene_name),
    colData = data.frame(type = ex$sample_type, row.names = colnames(ex$after))))
  rownames(se) <- rownames(ex$after)
  inp <- reference_inputs_from(se, "type")
  expect_equal(inp$expr, ex$after)
  expect_equal(inp$sample_type, ex$sample_type)
  expect_equal(inp$gene_name, ex$gene_name)
  expect_equal(inp$annotation$chr, ann$seqnames)
  expect_error(reference_inputs_from(se, "nothere"), "No sample column")

  res <- suppressMessages(genome_crawl_reference(inp$expr, inp$sample_type, inp$annotation,
           reference = "Reference", groups = c("Primary", "Normal"), artefacts = ri$artefacts,
           gene_name = inp$gene_name))
  i <- which(res$regions$comparison == "Normal vs Reference")[1]
  g <- region_genes(res, i)
  expect_true(all(g$chr == "chr7"))
  expect_true(all(c("gene_name", "logFC", "adj.P.Val") %in% names(g)))
  expect_equal(nrow(region_genes(res, i, comparison = "Primary")), nrow(region_genes(res, i, comparison = "Primary vs Reference")))
})

test_that("reference_parameters covers genome_crawl_reference's settings", {
  p <- reference_parameters()
  expect_setequal(p$parameter, setdiff(names(formals(genome_crawl_reference)), c("expr", "sample_type", "annotation")))
})

test_that("crawl_report writes a reference report", {
  skip_if_not_installed("rmarkdown")
  skip_if_not(rmarkdown::pandoc_available())
  ri <- make_reference_input(); ex <- ri$expression
  res <- suppressMessages(genome_crawl_reference(ex$after, ex$sample_type, ri$annotation$genes,
           reference = "Reference", groups = c("Primary", "Normal"), artefacts = ri$artefacts))
  out <- suppressMessages(crawl_report(res, file.path(tempdir(), "ref_report.html"), open = FALSE))
  html <- paste(readLines(out, warn = FALSE), collapse = "\n")
  expect_match(html, "Primary vs Reference")
  expect_match(html, "Per-sample arm scores")
})
