#' Simulated example data
#'
#' The demo data of `genome_crawl_edgeR.R` (its `simulate_demo()`), unchanged:
#' about 12,000 genes on 6 chromosomes, 3 vs 3 samples (groups `A` and `B`),
#' about 4% of genes with single-gene changes, and two planted regional
#' effects in group B: chr3 60-75 Mb up by 0.8 log2 and chr5 100-110 Mb down
#' by 0.7 log2.
#'
#' The script calls `set.seed(seed)` (seed 1) just before simulating; this
#' function does the same, so `simulate_crawl_data()` gives the script's demo
#' data exactly.
#'
#' @param seed Random seed, set with [set.seed()] before simulating. `NULL`
#'   leaves the random number generator as it is.
#' @return A list with `counts` (matrix), `samples` (data frame with columns
#'   `sample` and `group`), `annot` (data frame: `chr`, `start`, `end`,
#'   `gene_id`) and `chrom_sizes` (named numeric vector).
#' @examples
#' demo <- simulate_crawl_data()
#' dim(demo$counts)
#' @export
simulate_crawl_data <- function(seed = 1) {
  if (!is.null(seed)) set.seed(seed)
  simulate_demo()
}

# ---- Demo data (the script's simulate_demo(), unchanged) ----------------------
# ~12k genes on 6 chromosomes, 3 vs 3 samples. Two planted regional effects
# (chr3 60-75 Mb up, chr5 100-110 Mb down) plus scattered single-gene DE.
simulate_demo <- function() {
  chr_len <- c(chr1 = 248e6, chr2 = 242e6, chr3 = 198e6,
               chr4 = 190e6, chr5 = 181e6, chrX = 156e6)
  annot <- do.call(rbind, lapply(names(chr_len), function(ch) {
    n <- round(chr_len[[ch]] / 1e5)
    s <- sort(stats::runif(n, 0, chr_len[[ch]] - 2e5))
    data.frame(chr = ch, start = round(s), end = round(s + stats::rlnorm(n, log(2e4), 1)))
  }))
  annot$end <- pmin(annot$end, chr_len[annot$chr])
  annot$gene_id <- sprintf("GENE%05d", seq_len(nrow(annot)))
  mid <- (annot$start + annot$end) / 2

  lfc <- numeric(nrow(annot))
  de  <- sample(nrow(annot), round(0.04 * nrow(annot)))
  lfc[de] <- stats::rnorm(length(de), 0, 1.5)
  lfc[annot$chr == "chr3" & mid > 60e6  & mid < 75e6]  <- lfc[annot$chr == "chr3" & mid > 60e6  & mid < 75e6]  + 0.8
  lfc[annot$chr == "chr5" & mid > 100e6 & mid < 110e6] <- lfc[annot$chr == "chr5" & mid > 100e6 & mid < 110e6] - 0.7

  samples <- data.frame(sample = paste0("S", 1:6), group = rep(c("A", "B"), each = 3))
  base <- stats::rlnorm(nrow(annot), log(100), 1.8)
  libf <- stats::runif(6, 0.7, 1.3)
  counts <- sapply(1:6, function(j) {
    mu <- base * 2^(lfc * (samples$group[j] == "B")) * libf[j]
    stats::rnbinom(length(mu), mu = mu, size = 1 / 0.05)
  })
  dimnames(counts) <- list(annot$gene_id, samples$sample)
  list(counts = counts, samples = samples, annot = annot,
       chrom_sizes = chr_len)
}
