write_tsv <- function(x, f) utils::write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE)
small <- function() {
  set.seed(3)
  counts <- matrix(rpois(40, 50), 10, 4, dimnames = list(sprintf("ENSG%011d.%d", 1:10, 2), paste0("S", 1:4)))
  list(counts = counts,
       annot = data.frame(gene_id = sprintf("ENSG%011d", 1:10), chr = "chr1", start = 1:10 * 1e5, end = 1:10 * 1e5 + 5e3))
}

test_that("CSV and TSV inputs are read alike", {
  x <- small(); d <- withr_tempdir()
  cnt <- data.frame(gene_id = rownames(x$counts), x$counts, check.names = FALSE)
  utils::write.csv(cnt, file.path(d, "counts.csv"), row.names = FALSE)
  write_tsv(cnt, file.path(d, "counts.tsv"))
  utils::write.csv(data.frame(sample = paste0("S", 1:4), g = c("a", "a", "b", "b")), file.path(d, "s.csv"), row.names = FALSE)
  names(x$annot) <- c("ensembl_gene_id", "chromosome_name", "start_position", "end_position")
  write_tsv(x$annot, file.path(d, "a.txt"))
  a <- read_crawl_inputs(file.path(d, "counts.csv"), file.path(d, "s.csv"), annotation_file = file.path(d, "a.txt"))
  b <- read_crawl_inputs(file.path(d, "counts.tsv"), file.path(d, "s.csv"), annotation_file = file.path(d, "a.txt"))
  expect_identical(a, b)
  expect_equal(a$counts, x$counts)
  expect_named(a$annotation, c("gene_id", "chr", "start", "end"))
  expect_null(a$chrom_sizes)
})

test_that("featureCounts output provides coordinates (first chr, min start, max end)", {
  d <- withr_tempdir()
  fc <- data.frame(Geneid = c("g1", "g2"), Chr = c("chr2;chr2", "chr5"), Start = c("100;50", "7"),
                   End = c("200;300", "9"), Strand = c("+;+", "-"), Length = c(250, 3),
                   `/x/S1.bam` = c(1, 2), `/x/S2.bam` = c(3, 4), check.names = FALSE)
  writeLines("# Program:featureCounts", file.path(d, "fc.txt"))
  suppressWarnings(utils::write.table(fc, file.path(d, "fc.txt"), sep = "\t", quote = FALSE, row.names = FALSE, append = TRUE))
  write_tsv(data.frame(sample = "S1"), file.path(d, "s.tsv"))
  r <- read_crawl_inputs(file.path(d, "fc.txt"), file.path(d, "s.tsv"))
  expect_equal(r$annotation, data.frame(gene_id = c("g1", "g2"), chr = c("chr2", "chr5"), start = c(50, 7), end = c(300, 9)))
  expect_equal(colnames(r$counts), c("/x/S1.bam", "/x/S2.bam"))
})

test_that("missing coordinates are an error", {
  x <- small(); d <- withr_tempdir()
  write_tsv(data.frame(gene_id = rownames(x$counts), x$counts, check.names = FALSE), file.path(d, "c.tsv"))
  write_tsv(data.frame(sample = "S1"), file.path(d, "s.tsv"))
  expect_error(read_crawl_inputs(file.path(d, "c.tsv"), file.path(d, "s.tsv")), "Provide annotation_file")
  write_tsv(data.frame(id = 1, chromosome = 1), file.path(d, "a.tsv"))
  expect_error(read_crawl_inputs(file.path(d, "c.tsv"), file.path(d, "s.tsv"), file.path(d, "a.tsv")),
               "needs gene_id, chr, start, end")
})

test_that("a GTF gives gene coordinates, or exon spans when there are no gene records", {
  skip_if_not_installed("rtracklayer")
  x <- small(); d <- withr_tempdir()
  write_tsv(data.frame(gene_id = rownames(x$counts), x$counts, check.names = FALSE), file.path(d, "c.tsv"))
  write_tsv(data.frame(sample = "S1"), file.path(d, "s.tsv"))
  gtf <- c('chr1\tt\tgene\t100\t900\t.\t+\t.\tgene_id "g1";',
           'chr1\tt\texon\t100\t200\t.\t+\t.\tgene_id "g1"; transcript_id "t1";',
           'chr2\tt\tgene\t50\t60\t.\t-\t.\tgene_id "g2";')
  writeLines(gtf, file.path(d, "a.gtf"))
  r <- read_crawl_inputs(file.path(d, "c.tsv"), file.path(d, "s.tsv"), gtf_file = file.path(d, "a.gtf"))
  expect_equal(r$annotation$gene_id, c("g1", "g2"))
  expect_equal(r$annotation$start, c(100, 50)); expect_equal(r$annotation$end, c(900, 60))
  writeLines(c('chr1\tt\texon\t100\t200\t.\t+\t.\tgene_id "g1";', 'chr1\tt\texon\t500\t700\t.\t+\t.\tgene_id "g1";'),
             file.path(d, "b.gtf"))
  r <- read_crawl_inputs(file.path(d, "c.tsv"), file.path(d, "s.tsv"), gtf_file = file.path(d, "b.gtf"))
  expect_equal(unname(unlist(r$annotation[1, c("start", "end")])), c(100, 700))
})

test_that("chromosome sizes files are read", {
  d <- withr_tempdir()
  writeLines(c("chr1\t1000", "chr2\t500"), file.path(d, "g.sizes"))
  expect_equal(read_chrom_sizes(file.path(d, "g.sizes")), c(chr1 = 1000, chr2 = 500))
})

test_that("Ensembl versions are stripped when matching, and BAM paths matched to samples", {
  d <- simulate_crawl_data()
  ids <- sprintf("ENSG%011d", seq_len(nrow(d$counts)))
  cnt <- d$counts; rownames(cnt) <- paste0(ids, ".3"); colnames(cnt) <- paste0("/bam/", colnames(cnt), ".bam")
  an <- d$annot; an$gene_id <- ids
  r <- suppressMessages(genome_crawl(cnt, d$samples, an, design_formula = "~ 0 + group", run_fry = FALSE, run_aggregate = FALSE))
  expect_equal(nrow(r$placed), nrow(r$genes))
  expect_error(suppressMessages(genome_crawl(cnt, d$samples, an, design_formula = "~ 0 + group",
                                             strip_gene_version = FALSE)), "No genes could be matched")
})
