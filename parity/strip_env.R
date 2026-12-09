# Makes runnable copies of Tobias K. Karakach's scripts with only their environment
# set-up removed, and records exactly which lines were removed or added.
# Usage: Rscript strip_env.R <WilmTumorBenchmark dir> <out dir>
args <- commandArgs(trailingOnly = TRUE); src <- args[1]; out <- args[2]
dir.create(out, showWarnings = FALSE)

strip <- function(file, from, to, first, last, add) {
  x <- readLines(file.path(src, "scripts", file))
  stopifnot(x[from] == first, startsWith(x[to], last))
  writeLines(c(sprintf("# %s: removed lines %d-%d:", file, from, to), paste0("#   ", x[from:to]),
               "# added in their place:", paste0("#   ", add)),
             file.path(out, sub("[.]R$", "_removed_lines.txt", file)))
  writeLines(c(x[seq_len(from - 1)], add, x[-seq_len(to)]), file.path(out, file))
}

# genome_crawl_edgeR.R: graphics.off/rm/set.seed, the pacman block, theme_set,
# cat("\014"), here::set_here(). The pacman block attached edgeR, limma and
# Matrix (used by the script) among ~80 packages; those three are attached.
strip("genome_crawl_edgeR.R", 57, 85, "graphics.off()", "here::set_here()",
      "suppressPackageStartupMessages({library(edgeR); library(limma); library(Matrix)})")

# 06_genome_crawl_Reference.R: rm/graphics.off/set.seed, source(R/setup.R) and
# load_packages(), cat("\014"). setup.R defined parse_args() (copied verbatim)
# and attached the packages the script uses.
setup <- readLines(file.path(src, "R", "setup.R"))
pa <- grep("^parse_args <- function", setup); pa_end <- pa + which(setup[pa:length(setup)] == "}")[1] - 1
strip("06_genome_crawl_Reference.R", 93, 100, "rm(list = ls())", "cat(",
      c("suppressPackageStartupMessages({library(edgeR); library(limma); library(ggplot2); library(patchwork)",
        "  library(scales); library(circlize); library(ComplexHeatmap); library(GenomicRanges); library(Matrix)})",
        setup[pa:pa_end]))
