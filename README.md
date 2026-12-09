# genomecrawl: R packages for the genome crawl

The genome crawl was developed by Tobias K. Karakach, PhD, Professor in the
Department of Pharmacology, Dalhousie University, for his Wilms tumour study
([itikadi/WilmTumorBenchmark](https://github.com/itikadi/WilmTumorBenchmark)).
These R packages make the method available for bulk RNA-seq data from any
study. They do not modify the method: they produce the same results as
the original scripts.

## What it does

The genome crawl identifies regional shifts in gene expression along the
genome, such as those caused by copy-number gains and losses. Rather than
testing genes one at a time, it slides a window (10 Mb by default) along each
chromosome and, at each position:

1. smooths the genes' log2 fold changes against their position with a
   Savitzky-Golay local polynomial (a smoothed fold change and slope);
2. tests the window's genes together as a gene set with `fry`.

Neighbouring significant windows in the same direction are merged into
regions.

## Two packages

| | [`genomecrawlBasic`](genomecrawlBasic) | [`genomecrawlPlus`](genomecrawlPlus) |
|---|---|---|
| Source script | `genome_crawl_edgeR.R` | `genome_crawl_edgeR.R` and `06_genome_crawl_Reference.R` |
| Input | raw counts | raw counts, or normalized log-scale expression (VST, logCPM, batch-corrected) |
| Comparison | two groups (edgeR quasi-likelihood) | the same, or each group against a reference group (limma) |
| Additional output | summed-count "meta-gene" test per window | chromosome-arm tests, per-sample arm scores and calls, sensitivity analyses, circos figures |
| Main function | `genome_crawl()` | `genome_crawl()` and `genome_crawl_reference()` |

The two packages are independent and can be installed together.
genomecrawlPlus contains the code of genomecrawlBasic unchanged.

## Get started

See [GUIDE.md](GUIDE.md) for installation, input preparation, running both
crawls, choosing settings, interpreting the results and troubleshooting.

Inside R, `?genomecrawlBasic` (or `?genomecrawlPlus`) gives an overview and
`crawl_guide()` opens the user guide.

Example with the simulated data included in the packages:

```r
# install (see GUIDE.md for dependencies)
install.packages("genomecrawlBasic", repos = NULL, type = "source")   # from a clone of this repo

library(genomecrawlBasic)
demo <- simulate_crawl_data()
res  <- genome_crawl(demo$counts, demo$samples, demo$annot,
                     chrom_sizes = demo$chrom_sizes, design_formula = "~ 0 + group")
res                 # summary and the merged regions
plot_crawl(res)[[1]]
crawl_report(res, "crawl_report.html")   # HTML report of the run
```

### Helper tools

Optional functions for preparing and checking inputs and for reviewing
results. They do not affect the results of the crawl.

| Tool | What it does |
|---|---|
| `check_crawl_inputs()` | checks counts, sample sheet and coordinates before a run, in seconds: which samples, genes, chromosomes and comparison will be used, and what would stop the run |
| `set_comparison()` | chooses which group is the numerator (positive log2FC = higher in it) |
| `crawl_inputs_from()` | takes the inputs from an edgeR `DGEList` or a `SummarizedExperiment` / DESeq2 object |
| `write_example_inputs()` | writes example input files to copy the format from |
| `region_genes()` | lists the genes in a region, with their results |
| `crawl_report()` | writes one HTML report: summary, regions, plots, top genes, settings |
| `crawl_parameters()` | every setting, its default, what it does, when to change it |
| `crawl_guide()` | opens the user guide inside R |
| `crawl_scripts()` | paths of the command-line scripts, including `check_inputs.R` |
| `check_reference_inputs()`, `reference_inputs_from()`, `reference_parameters()` | the same for the reference crawl (genomecrawlPlus) |

## Repository layout

| Folder | Content |
|---|---|
| `genomecrawlBasic/`, `genomecrawlPlus/` | the packages (each with README, help pages, vignette, tests) |
| `GUIDE.md` | the user guide |
| `parity/` | the check that the packages reproduce the original scripts |
| `docker/` | the R environment the packages were checked in |

## How the packages were checked

- **Agreement with the original scripts.** `parity/run_parity.sh` runs the
  original scripts (with only their environment set-up removed, the exact
  lines listed in `parity/*_removed_lines.txt`) and the packages on the same
  inputs: 13 runs over the demo, CSV and featureCounts inputs, Ensembl
  versions, grid and gene-centred windows, degrees 0 to 3, both kernels, and
  the reference crawl with several settings. Every results table,
  the data behind every plot, and every written file (TSV, CSV, RDS, PDF, PNG)
  are identical: 174 checks, 0 failures (`parity/last_run.txt`).
- **`R CMD check`:** Status OK for both packages (`parity/R_CMD_check_*.log`).

Checked with R 4.5.2 and Bioconductor 3.22 (edgeR 4.8.2, limma 3.66.0).

## About the author

Tobias K. Karakach, PhD, developed the genome crawl and wrote the code
contained in these packages.

- Professor, Department of Pharmacology, Dalhousie University, Halifax, Nova
  Scotia, Canada
- GitHub: [itikadi](https://github.com/itikadi)

## Credit and citation

- **Genome crawl method and code:** Tobias K. Karakach, PhD, Professor,
  Department of Pharmacology, Dalhousie University
  ([itikadi/WilmTumorBenchmark](https://github.com/itikadi/WilmTumorBenchmark)).
- **R packages:** Shivam Shah, Research Assistant and Software Engineer,
  Department of Pharmacology, Dalhousie University.

For citation details, run `citation("genomecrawlBasic")` or
`citation("genomecrawlPlus")` in R. The original scripts are not released
under a licence; all rights are reserved by Tobias K. Karakach. Please obtain
his permission before redistributing the code.
