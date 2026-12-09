# genomecrawlBasic

Finds regional shifts in gene expression along the genome, such as those
produced by copy-number gains and losses, in bulk RNA-seq **counts** from any
organism or disease.

A window (10 Mb by default) slides along each chromosome. In each window:

- a **Savitzky-Golay** local polynomial smooths gene log2 fold changes against
  position, giving a smoothed fold change and a slope at the window centre;
- **`fry`** tests the window's genes as a gene set (the main inferential test);
- the window's **summed counts** are tested as one "meta-gene" with edgeR.

Adjacent significant windows in the same direction are merged into regions.

The genome crawl was developed by Tobias K. Karakach. This package contains
his script `genome_crawl_edgeR.R`
([itikadi/WilmTumorBenchmark](https://github.com/itikadi/WilmTumorBenchmark))
without changes to its computations: on the same input it produces identical
tables, figures and output files (see [Parity](#parity)).

A step-by-step user guide is provided in [GUIDE.md](../GUIDE.md). Within R,
`?genomecrawlBasic` gives an overview and `crawl_guide()` opens the guide. Optional
[helper functions](../README.md#helper-tools) check inputs before a run
(`check_crawl_inputs()`), set the comparison (`set_comparison()`) and produce
an HTML report (`crawl_report()`).

## Install

R >= 4.1 with Bioconductor's edgeR and limma:

```r
install.packages("BiocManager")
BiocManager::install(c("edgeR", "limma"))
# from a local copy of this repository
install.packages("genomecrawlBasic", repos = NULL, type = "source")
# or from GitHub (private repository: needs a GITHUB_PAT with access)
remotes::install_github("Shivam7137/genomecrawl", subdir = "genomecrawlBasic")
```

GTF input also needs `BiocManager::install("rtracklayer")`.

## Quick start

```r
library(genomecrawlBasic)

# simulated example: 3 vs 3 samples, a planted gain on chr3, a loss on chr5
demo <- simulate_crawl_data()
res <- genome_crawl(demo$counts, demo$samples, demo$annot,
                    chrom_sizes = demo$chrom_sizes,
                    design_formula = "~ 0 + group")
res                 # summary and top regions
head(res$windows)   # one row per window
res$regions         # merged significant regions
write_crawl(res, "crawl_results")   # the script's TSVs and PDF
```

Your own data:

```r
inp <- read_crawl_inputs("counts.tsv", "samples.tsv",
                         annotation_file = "genes.tsv")  # or gtf_file = "genes.gtf"
res <- genome_crawl(inp$counts, inp$samples, inp$annotation,
                    design_formula = "~ 0 + sample_type")
```

- **Counts**: genes x samples raw counts, gene IDs in the first column;
  featureCounts output is accepted directly (its coordinates are used, and BAM
  paths in column names are matched to sample names).
- **Sample sheet**: one row per sample; column `sample` (or `sample_col`)
  matches the count columns.
- **Gene coordinates**: `gene_id`, `chr`, `start`, `end` (aliases such as
  `seqnames`, `chromosome_name`, `start_position` work), or a GTF.
  Ensembl version suffixes (`ENSG...12`) are ignored when matching.

Command line, with the script's `key=value` interface:

```sh
Rscript "$(Rscript -e 'cat(system.file("scripts","genome_crawl.R",package="genomecrawlBasic"))')" \
  counts_file=counts.tsv sample_sheet=samples.tsv annotation_file=genes.tsv \
  design_formula="~ 0 + sample_type" outdir=crawl_results
```

## Outputs

| Object / file | Content |
|---|---|
| `res$genes` / `gene_level_results.tsv` | edgeR QL results per gene, SE of log2FC, coordinates, SG curve at the gene |
| `res$windows` / `window_results.tsv` | per window: genes, SG log2FC / SE / slope / P / FDR, fry, meta-gene test, DE gene counts |
| `res$regions` / `significant_regions.tsv` | merged significant regions |
| `run_info.txt` | parameters and session info |
| `plot_crawl(res)` / `genome_crawl_plots.pdf` | SG track, signed fry track, meta-gene track |

## Usage notes

- **Direction.** The log2 fold change is the first design column minus the
  second. Order the factor levels so the group you want as the numerator comes
  first: `factor(condition, levels = c("Tumour", "Normal"))` with
  `~ 0 + condition` gives Tumour - Normal (positive = higher in Tumour). In the
  demo (`~ 0 + group`, levels A, B) it is A - B, so the chr3 gain planted in B
  reads "Down".
- **Command line demo.** Run it with `counts_file=` (empty) and
  `design_formula="~ 0 + group"`.
- **Which test to trust.** `fry` is the inferential test; the SG p-value
  treats genes as independent (apart from a dispersion factor) and is for
  screening, as the script's comments say.

## Parity

`parity/run_parity.sh` in this repository runs the original script (with only
its environment set-up removed: the pacman block, `rm(list = ls())`,
`here::set_here()` and similar, listed line by line in
`parity/genome_crawl_edgeR_removed_lines.txt`) and the package on the same
inputs: the demo, CSV files with Ensembl versions, featureCounts output with
gene-centred windows and other settings. Tables,
plot data and written files (TSVs, PDF) are identical.

## Credit and citation

- **Genome crawl method and code:** Tobias K. Karakach, PhD, Professor,
  Department of Pharmacology, Dalhousie University
  ([itikadi/WilmTumorBenchmark](https://github.com/itikadi/WilmTumorBenchmark)).
- **R package:** Shivam Shah, Research Assistant and Software Engineer,
  Department of Pharmacology, Dalhousie University.

For citation details, run `citation("genomecrawlBasic")` in R. The original scripts are
not released under a licence; all rights are reserved by Tobias K. Karakach.
Please obtain his permission before redistributing the code.
