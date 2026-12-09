# Simulated input in the layout of 06_genome_crawl_Reference.R, shared with
# parity/make_inputs.R: ~2,400 genes on 8 chromosomes (plus chrY and an
# unplaced contig), 8 Reference, 12 Primary (half with a 1q gain, a third with
# 16q loss), 6 Normal (a chr7 shift); log-scale values like VST.
make_reference_input <- function(seed = 7) {
  set.seed(seed)
  len <- c(chr1 = 248.9e6, chr6 = 170.8e6, chr7 = 159.3e6, chr11 = 135.1e6, chr12 = 133.3e6,
           chr16 = 90.3e6, chr18 = 80.4e6, chrX = 156.0e6)
  ann <- do.call(rbind, lapply(names(len), function(ch) {
    n <- round(len[[ch]] / 5e5); s <- sort(runif(n, 1e5, len[[ch]] - 2e5))
    data.frame(seqnames = ch, start = round(s), end = round(s + rlnorm(n, log(3e4), 1)))
  }))
  ann <- rbind(ann, data.frame(seqnames = c(rep("chrY", 10), rep("chrUn_KI270742v1", 5)),
                               start = 1e6 * (1:15), end = 1e6 * (1:15) + 2e4))
  ann$end <- pmin(ann$end, c(len, chrY = 57e6, chrUn_KI270742v1 = 2e7)[ann$seqnames])
  rownames(ann) <- sprintf("ENSG%011d", seq_len(nrow(ann)))
  mid <- (ann$start + ann$end) / 2
  st <- c(rep("Reference", 8), rep("Primary", 12), rep("Normal", 6))
  base <- rnorm(nrow(ann), 8, 2)
  E <- base + matrix(rnorm(nrow(ann) * length(st), 0, 0.35), nrow(ann))
  de <- sample(nrow(ann), round(0.04 * nrow(ann)))
  E[de, st == "Primary"] <- E[de, st == "Primary"] + rnorm(length(de), 0, 1)
  q1 <- ann$seqnames == "chr1" & mid > 123.4e6; q16 <- ann$seqnames == "chr16" & mid > 36.8e6
  r7 <- ann$seqnames == "chr7" & mid > 40e6 & mid < 70e6
  E[q1, which(st == "Primary")[1:6]]  <- E[q1, which(st == "Primary")[1:6]] + 0.6
  E[q16, which(st == "Primary")[1:4]] <- E[q16, which(st == "Primary")[1:4]] - 0.5
  E[r7, st == "Normal"] <- E[r7, st == "Normal"] + 0.3
  dimnames(E) <- list(rownames(ann), sprintf("S%02d", seq_along(st)))
  artefacts <- c(sample(rownames(E), 25), "ENSG99999999999")
  list(expression = list(after = E, sample_type = st, gene_name = sprintf("SYM%04d", seq_len(nrow(E))),
                         batch = rep(c("b1", "b2"), length.out = length(st))),
       annotation = list(genes = ann), artefacts = artefacts)
}
