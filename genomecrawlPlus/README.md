# genomecrawlPlus

All functions of [genomecrawlBasic](../genomecrawlBasic) (the count-based
genome crawl with edgeR, with identical results), plus a second entry point
for normalized log-scale expression (VST, logCPM, batch-corrected values) in
which each group is compared with a reference group:

- limma-trend per gene, Savitzky-Golay smoothing along each chromosome
  (dropping to a weighted mean where the window centre has fewer than 2
  genes on one side), and `fry` per window;
- a window is significant when fry FDR < 0.05, |SG log2FC| >= 0.25 and the
  two directions agree; significant windows are merged into regions;
- chromosome-arm tests (p/q from hg38 centromeres);
- per-sample arm scores and High/Low calls, which indicate whether a shift is
  carried by a subset of samples, as expected for a copy-number change;
- sensitivity analyses with alternative window settings;
- circos figures of the crawl and of per-sample profiles.

The genome crawl was developed by Tobias K. Karakach. This package contains
his scripts `genome_crawl_edgeR.R` and `06_genome_crawl_Reference.R`
([itikadi/WilmTumorBenchmark](https://github.com/itikadi/WilmTumorBenchmark))
without changes to their computations: on the same input it produces identical
tables, figures and output files (see [Parity](#parity)).

A step-by-step user guide is provided in [GUIDE.md](../GUIDE.md). Within R,
`?genomecrawlPlus` gives an overview and `crawl_guide()` opens the guide. Optional
[helper functions](../README.md#helper-tools) check inputs before a run
(`check_crawl_inputs()`), set the comparison (`set_comparison()`) and produce
an HTML report (`crawl_report()`).

## Install

```r
install.packages("BiocManager")
BiocManager::install(c("edgeR", "limma", "GenomicRanges", "IRanges"))
install.packages(c("ggplot2", "patchwork"))
# optional: circos figures, GTF input
install.packages("circlize"); BiocManager::install(c("ComplexHeatmap", "rtracklayer"))
# from a local copy of this repository
install.packages("genomecrawlPlus", repos = NULL, type = "source")
# or from GitHub (private repository: needs a GITHUB_PAT with access)
remotes::install_github("itikadi/GenomeCrawl", subdir = "genomecrawlPlus")
```

## Quick start: groups against a reference

```r
library(genomecrawlPlus)

# expr: genes x samples on a log scale (e.g. DESeq2::vst()), gene IDs as row names
# sample_type: group of each sample; annotation: gene_id, chr, start, end
res <- genome_crawl_reference(expr, sample_type, annotation,
                              reference = "Normal", groups = c("Tumour"),
                              min_mean_expr = 6)      # 6 suits VST values
res                                    # per comparison: genes, windows, regions
res$regions; res$arms

sc   <- arm_scores(res)                # per-sample arm scores and calls
sens <- crawl_sensitivity(res)         # 5/20 Mb, degree 0/3, tricube, gene-centred
prof <- sample_profiles(res, sc)       # per-sample smoothed profiles
pl   <- plot_crawl_reference(res, sc)  # tracks, summary, zoom, arm scores
write_crawl_reference(res, "crawl_results", scores = sc,
                      sensitivity = sens, profiles = prof)
```

log2FC = group - reference, so a gained arm in the group reads as positive.
Chromosome names must look like `chr1`, ..., `chrX` (`chrom_regex`, and the
names of `centromeres`, default `hg38_centromeres()`; pass your own table for
another assembly or organism).

The count-based crawl is used exactly as in genomecrawlBasic:
`genome_crawl()`, `read_crawl_inputs()`, `write_crawl()`, `plot_crawl()`,
`simulate_crawl_data()`.

Command lines: `system.file("scripts", "genome_crawl.R", package =
"genomecrawlPlus")` (the edgeR crawl) and `"genome_crawl_reference.R"` (the
reference crawl, `key=value` with the parameters of
`06_genome_crawl_Reference.R`, inputs as `.rds` files in that script's layout
or a gene coordinate table).

## Usage notes

- **Count crawl direction**: as in genomecrawlBasic, the log2 fold change is
  the first design column minus the second; order the factor levels so the
  numerator group comes first.
- **Reference crawl settings**: always set `reference` and `groups` (the
  defaults are the original study's, `"Reference"` and
  `"Primary,Recurrent,Metastatic,Normal"`), and set `min_mean_expr` for your
  scale (6 suits VST values).
- **Which test to trust**: fry is the inferential test; the SG p-value is a
  screening statistic.
- The figures were made for the original study (fetal kidney as the
  reference); `plot_crawl_reference()` takes `zoom_chr`, `score_arms` and
  `group_colours` to fit your data.

Differences from the scripts (inputs and outputs only; no computation is changed):

- The scripts' sample matching (BAM paths in count column names) runs inside
  `genome_crawl()`, so in-memory inputs get it too.
- `arm_scores(batch = NULL)`: the batch column is optional.
- `genome_crawl_reference()` accepts an edgeR `DGEList` `genes` table or a
  `gene_id`/`chr`/`start`/`end` table, and `groups` as a vector or a
  comma-separated string.
- `crawl_sensitivity(target_arm = "1q")` names its column `frac_<arm>_up`.
- The command line `genome_crawl_reference.R` takes script 06's parameters;
  the study-specific composition correlation is not included.

## Parity

`parity/run_parity.sh` runs both original scripts (with only their
environment set-up removed, listed line by line in `parity/*_removed_lines.txt`)
and the package on the same simulated inputs, including the reference crawl
with its defaults and with gene-centred windows, degree 3, a tricube kernel
and other thresholds. All tables (genes, windows, regions, arms, arm scores,
calls, call summaries, sensitivity, per-sample profiles), the data behind every
ggplot figure, and every written file (CSVs, RDS, PDFs, PNGs including the
circos figures) are identical.

## Credit and citation

- **Genome crawl method and code:** Tobias K. Karakach, PhD, Professor,
  Department of Pharmacology, Dalhousie University
  ([itikadi/WilmTumorBenchmark](https://github.com/itikadi/WilmTumorBenchmark)).
- **R package:** Shivam Shah, Research Assistant and Software Engineer,
  Department of Pharmacology, Dalhousie University.

For citation details, run `citation("genomecrawlPlus")` in R. The original scripts are
not released under a licence; all rights are reserved by Tobias K. Karakach.
Please obtain his permission before redistributing the code.
