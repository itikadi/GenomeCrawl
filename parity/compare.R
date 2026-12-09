# Compares a package run with the original script's run.
# Usage: Rscript compare.R <orig.rds> <pkg.rds> <orig outdir> <pkg outdir> <label>
a <- commandArgs(trailingOnly = TRUE)
o <- readRDS(a[1]); p <- readRDS(a[2]); od <- a[3]; pd <- a[4]; label <- a[5]
ok <- TRUE
report <- function(what, res) {
  good <- isTRUE(res)
  cat(sprintf("  %-4s %s%s\n", if (good) "OK" else "FAIL", what, if (good) "" else paste0(": ", paste(head(res, 3), collapse = "; "))))
  if (!good) ok <<- FALSE
}
cat(sprintf("\n== %s ==\n", label))
for (nm in setdiff(names(o), "plots")) {
  report(sprintf("%s identical", nm), identical(o[[nm]], p[[nm]]) || all.equal(o[[nm]], p[[nm]], tolerance = 1e-8, check.attributes = TRUE))
}
report("same number of plots", identical(length(o$plots), length(p$plots)))
for (i in seq_along(o$plots)) report(sprintf("plot data %s (all layers)", if (is.null(names(o$plots))) paste("#", i) else names(o$plots)[i]),
                                     all.equal(o$plots[[i]], p$plots[[i]], tolerance = 1e-8))
# files written: byte-identical, except run_info.txt (session info and file
# paths), PDFs (creation dates stripped first) and plots with jitter
skip <- "run_info.txt|genome_crawl_fig3_arm_scores"
fo <- sort(list.files(od, recursive = TRUE)); fp <- sort(list.files(pd, recursive = TRUE))
report("same set of output files", identical(fo, fp) || paste("only orig:", paste(setdiff(fo, fp), collapse = ","),
                                                        "only pkg:", paste(setdiff(fp, fo), collapse = ",")))
for (f in intersect(fo, fp)) {
  if (grepl(skip, f)) next
  read <- function(d) {
    x <- readBin(file.path(d, f), "raw", file.size(file.path(d, f)))
    if (grepl("\\.pdf$", f)) { s <- rawToChar(x[x != 0]); x <- gsub("/(CreationDate|ModDate) \\(D:[^)]*\\)", "", s, useBytes = TRUE) }
    if (grepl("\\.rds$", f)) x <- readRDS(file.path(d, f))
    x
  }
  report(sprintf("file %s", f), identical(read(od), read(pd)))
}
cat(if (ok) "  => PARITY\n" else "  => DIFFERENCES\n")
if (!ok) quit(status = 1)
