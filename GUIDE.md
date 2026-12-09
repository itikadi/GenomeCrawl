# Genome crawl user guide

This guide describes how to run the genome crawl, developed by Tobias K. Karakach,
on bulk RNA-seq data with the R
packages `genomecrawlBasic` and `genomecrawlPlus`.

1. [Choosing a package and function](#1-choosing-a-package-and-function)
2. [Install](#2-install)
3. [Example with the demo data](#3-example-with-the-demo-data)
4. [Count-based crawl: `genome_crawl()`](#4-count-based-crawl-genome_crawl)
5. [Reference crawl: `genome_crawl_reference()`](#5-reference-crawl-genome_crawl_reference-genomecrawlplus)
6. [Choosing the settings](#6-choosing-the-settings)
7. [Reading the results](#7-reading-the-results)
8. [Helper tools](#8-helper-tools)
9. [Troubleshooting](#9-troubleshooting)
10. [Credit and citation](#10-credit-and-citation)

The same guide is available in R as a vignette: run `crawl_guide()`.

---

## 1. Choosing a package and function

The genome crawl looks for **runs of neighbouring genes whose expression
shifts together**, as a copy-number gain or loss, or a co-regulated gene
cluster, would cause. A window slides along each chromosome; in each window a
Savitzky-Golay (SG) local polynomial smooths the gene log2 fold changes against
position, and `fry` tests the window's genes as a gene set.

| Your data and question | Use |
|---|---|
| Raw counts, two groups (e.g. tumour vs normal, treated vs control) | `genome_crawl()` from **genomecrawlBasic** (or Plus, same function) |
| Normalized log-scale expression (VST, logCPM, batch-corrected), one or more groups each compared with a reference group | `genome_crawl_reference()` from **genomecrawlPlus** |
| You also want arm-level tests, per-sample arm scores (which samples carry a shift), sensitivity to window settings, circos figures | **genomecrawlPlus** |

Both packages can be installed together. Plus contains Basic's code
unchanged, so `genome_crawl()` gives the same results in either.

## 2. Install

You need R 4.1 or later. Then, in R:

```r
install.packages("BiocManager")
BiocManager::install(c("edgeR", "limma"))                     # both packages
BiocManager::install(c("GenomicRanges", "IRanges"))           # genomecrawlPlus
install.packages(c("ggplot2", "patchwork"))

# optional
BiocManager::install("rtracklayer")                           # reading GTF files
install.packages("circlize"); BiocManager::install("ComplexHeatmap")   # circos figures (Plus)
```

Install the packages from a clone of this repository (run R in the
repository folder):

```r
install.packages("genomecrawlBasic", repos = NULL, type = "source")
install.packages("genomecrawlPlus",  repos = NULL, type = "source")
```

or straight from GitHub. The repository is private, so you need access to it
and a GitHub token in the `GITHUB_PAT` environment variable:

```r
install.packages("remotes")
remotes::install_github("Shivam7137/genomecrawl", subdir = "genomecrawlBasic")
remotes::install_github("Shivam7137/genomecrawl", subdir = "genomecrawlPlus")
```

Check it worked: `library(genomecrawlBasic); ?genome_crawl`.

## 3. Example with the demo data

Both packages include the simulated data of the original script: about 12,000
genes on six chromosomes, 3 samples in group A and 3 in group B, with two
planted regional effects in group B (chr3 60-75 Mb up, chr5 100-110 Mb down).

```r
library(genomecrawlBasic)
demo <- simulate_crawl_data()
res  <- genome_crawl(demo$counts, demo$samples, demo$annot,
                     chrom_sizes = demo$chrom_sizes,
                     design_formula = "~ 0 + group")
res
```

You should see five merged regions, the strongest on chr3 (about 52-83 Mb)
and chr5 (about 94-116 Mb). **chr3 is reported "Down" and chr5 "Up"**, the
opposite of what was planted in group B, because the log2 fold change is the
first group minus the second, here A - B (see section 4.2 to choose the order).

```r
plot_crawl(res)[[1]]                 # SG track
write_crawl(res, "demo_results")     # tables, run info and PDF in demo_results/
```

## 4. Count-based crawl: `genome_crawl()`

### 4.1 Prepare three inputs

**Counts**: raw (not normalized) counts, one row per gene, one column per
sample, gene IDs in the first column. featureCounts output is accepted directly.

```
gene_id             S1    S2    S3    S4    S5    S6
ENSG00000000003.15  512   488   601   230   198   255
ENSG00000000005.6   0     2     1     0     0     3
```

**Sample sheet**: one row per sample. The `sample` column must match the count
column names (BAM paths such as `/data/S1.bam` are matched to `S1`
automatically). Add a column for the groups.

```
sample  condition
S1      Tumour
S2      Tumour
S3      Tumour
S4      Normal
S5      Normal
S6      Normal
```

**Gene coordinates**: `gene_id`, `chr`, `start`, `end` for each gene, from the
same genome build as your counts. Column names such as `seqnames`,
`chromosome_name`, `start_position`, `end_position` (Ensembl BioMart) are
recognized. You can give a GTF file instead, or nothing if your counts are
featureCounts output (its `Chr`, `Start`, `End` are used). Ensembl version
suffixes (`ENSG...15` vs `ENSG...`) are ignored when matching.

Chromosomes must be named `1`..`22`, `X`, `Y` or `chr1`.. `chrX`, `chrY` by
default (`chrom_regex`); others (mitochondria, scaffolds) are dropped.

### 4.2 Read and run

```r
library(genomecrawlBasic)
inp <- read_crawl_inputs("counts.tsv", "samples.tsv",
                         annotation_file = "genes.tsv")     # or gtf_file = "genes.gtf"

# The log2 fold change is the FIRST design column minus the SECOND.
# Put the numerator group first, so that a positive value means higher in that group:
inp$samples <- set_comparison(inp$samples, "condition", numerator = "Tumour",
                              denominator = "Normal")

# Check the inputs before running:
check_crawl_inputs(inp$counts, inp$samples, inp$annotation,
                   design_formula = "~ 0 + condition")

res <- genome_crawl(inp$counts, inp$samples, inp$annotation,
                    design_formula = "~ 0 + condition")
res
```

Files ending in `.csv` are read as comma-separated, anything else as
tab-separated. Check the messages: they list the design columns and the
contrast actually tested (`Contrast: conditionTumour - conditionNormal`).

Optionally give chromosome lengths (`chrom_sizes`, a named vector, or
`read_chrom_sizes("hg38.chrom.sizes")`) so windows reach the chromosome ends;
otherwise the last gene end is used.

### 4.3 Save and plot

```r
crawl_report(res, "crawl_report.html")   # one HTML page with everything
region_genes(res, 1)                      # genes in region 1
write_crawl(res, "crawl_results")         # see section 7 for the files
pl <- plot_crawl(res)                     # list of ggplot objects
pl[[1]]                                   # SG track
pl[[2]]                                   # fry track
```

### 4.4 From the command line

```sh
Rscript "$(Rscript -e 'cat(system.file("scripts","genome_crawl.R",package="genomecrawlBasic"))')" \
  counts_file=counts.tsv sample_sheet=samples.tsv annotation_file=genes.tsv \
  design_formula="~ 0 + condition" outdir=crawl_results
```

Every argument of `genome_crawl()` can be set as `key=value`, as in the
original script. Note: the command line cannot reorder factor levels, so the
groups are tested in alphabetical order (first minus second); rename them in
the sample sheet if needed (e.g. `1_Tumour`, `2_Normal`).

## 5. Reference crawl: `genome_crawl_reference()` (genomecrawlPlus)

This crawl compares each of one or more groups with a reference group, on
expression that is already normalized and on a log scale. It reports regions,
chromosome-arm shifts, and per-sample arm scores.

### 5.1 Prepare the inputs

- `expr`: a genes x samples matrix of log-scale expression with gene IDs as
  row names, e.g. from DESeq2:

  ```r
  vsd  <- DESeq2::vst(dds, blind = TRUE)
  expr <- SummarizedExperiment::assay(vsd)
  ```

  If samples come from different batches, correct the batches first (the
  original study used batch-corrected VST values).
- `sample_type`: the group of each column of `expr`.
- `annotation`: gene coordinates, a data frame with `gene_id`, `chr`, `start`,
  `end` (or gene IDs as row names and `seqnames`, as in an edgeR `DGEList`'s
  `genes`). Chromosomes must be named `chr1` ... `chr22`, `chrX`.
- Optional: `artefacts` (gene IDs to leave out), `gene_name` (symbols, in the
  row order of `expr`, used to list the top genes of each region).

### 5.2 Run

```r
library(genomecrawlPlus)
inp <- reference_inputs_from(vsd, group = "condition")   # optional: from a vst() object
check_reference_inputs(expr, sample_type, annotation,
                       reference = "Normal", groups = "Tumour")
res <- genome_crawl_reference(expr, sample_type, annotation,
                              reference = "Normal",          # always set: default is "Reference"
                              groups    = c("Tumour"),       # always set: default is the Wilms groups
                              gene_name = symbols,
                              min_mean_expr = 6)             # 6 suits VST; see section 6
res              # per comparison: genes tested, windows, significant windows, regions
res$regions      # merged regions, all comparisons
res$arms         # arm-level results
```

Here log2FC = group - reference: positive means higher in the group, so a
gained arm reads positive. A window is **significant** when fry FDR < 0.05,
|SG log2FC| >= 0.25 and the fry and SG directions agree.

### 5.3 Per-sample arm scores

```r
sc <- arm_scores(res)
sc$scores          # samples x arms: mean expression vs the reference, per arm
sc$calls           # "High" / "Low" / "" per sample and arm
sc$call_summary    # per group and arm: % of samples above / below the reference range
```

A sample is called High (Low) for an arm when its score is more than
`score_sd` (default 3) reference SDs above (below) the reference mean. This
shows whether an arm shift is carried by a subset of samples, as a copy-number
change would be, or by all of them. Expression-based calls are consistent
with, but not proof of, copy-number changes.

### 5.4 Sensitivity, profiles, figures, files

```r
sens <- crawl_sensitivity(res)          # reruns: 5 / 20 Mb, degree 0 / 3, tricube, gene-centred
prof <- sample_profiles(res, sc)        # each sample's smoothed profile along the genome
pl   <- plot_crawl_reference(res, sc, group_colours = c(Tumour = "#2a78d6"))
pl$tracks$Tumour; pl$summary; pl$zoom; pl$arm_scores

plot_crawl_circos(res, "crawl")                               # draws on the current device
plot_crawl_circos(res, "samples", scores = sc, profiles = prof)

write_crawl_reference(res, "crawl_results", scores = sc,
                      sensitivity = sens, profiles = prof)    # all tables and figures
```

`crawl_sensitivity()` reports how well each rerun agrees with the main run:
correlation of the SG curve (`r_SG`), overlap of the regions (`jaccard_up`,
`jaccard_down`) and how much of an arm (`target_arm`, default 1q) is covered
by regions higher in the group. Regions that hold across settings are the
ones to trust.

`zoom_chr` (default chromosomes 1, 11, 16) and `score_arms` (default 1q, 6p,
12q, 18q, 11p, 16q) of `plot_crawl_reference()` choose what the close-up and
the arm-score figures show; the defaults come from the Wilms tumour study.

### 5.5 From the command line

`system.file("scripts", "genome_crawl_reference.R", package =
"genomecrawlPlus")` takes the original script's parameters as `key=value`,
with `expression_file` an `.rds` list holding `after` (the matrix),
`sample_type`, and optionally `gene_name` and `batch`; `annotation_file` an
`.rds` with a `genes` table, or a CSV/TSV with `gene_id`, `chr`, `start`,
`end`; and `artefact_file` a CSV with a `gene_id` column, or empty.

## 6. Choosing the settings

| Setting | Default | What it does | When to change |
|---|---|---|---|
| `window_size` | 10 Mb | width of each window | smaller (5 Mb) for focal changes, larger (20 Mb) for arm-level changes or sparse data |
| `step_size` | 1 Mb | distance between window centres | rarely; smaller = smoother curve, more windows |
| `center_mode` | `"grid"` | `"gene"` centres a window on every gene (classic SG) | to follow gene density instead of a fixed grid |
| `sg_degree` | 2 | 0 = weighted moving average, 2-3 = SG | 0 for noisy data; 3 to follow sharper changes |
| `kernel` | `"uniform"` | `"tricube"` down-weights genes far from the centre | for smoother, LOESS-like curves |
| `precision_weights` | `TRUE` | weights genes by 1 / SE^2 | `FALSE` to treat all genes equally |
| `min_genes` | 5 (count crawl), 10 (reference crawl) | windows with fewer genes are skipped | raise for gene-poor genomes or noisy data |
| `fdr_cutoff` | 0.05 | significance for windows and regions | |
| `min_abs_sg_lfc` | 0.25 | reference crawl: minimum smoothed log2FC of a significant window | lower to catch subclonal (partial) shifts |
| `min_mean_expr` | 6 | reference crawl: keep genes with mean >= this in either group | **set for your scale**: 6 suits VST; for logCPM try 1-2 |
| `score_sd` | 3 | reference crawl: SDs for a High/Low arm call | lower (2) for more sensitive calls |
| `run_fry`, `run_aggregate` | `TRUE` | count crawl: run fry / the summed-count test | `run_fry = FALSE` merges regions on the SG test instead |

`min_genes` must be larger than `sg_degree`.

## 7. Reading the results

### Count crawl (`genome_crawl()`, `write_crawl()`)

| Table / file | Columns |
|---|---|
| `res$genes` / `gene_level_results.tsv` | `logFC`, `logCPM`, `F`, `PValue`, `FDR` (edgeR QL, per gene), `SE_logFC`, `chr`, `start`, `end`, `sg_logFC_at_gene` (the SG curve at the gene) |
| `res$windows` / `window_results.tsv` | `window_id`, `chr`, `center`, `start`, `end`, `n_genes`; **SG**: `sg_logFC`, `sg_SE`, `sg_slope_per_Mb`, `sg_degree_used`, `sg_phi`, `sg_PValue`, `sg_FDR`; `mean_logFC`, `n_DE_up`, `n_DE_down`; **fry**: `fry_Direction`, `fry_PValue`, `fry_FDR`, `fry_PValue_Mixed`, `fry_FDR_Mixed`; **meta-gene**: `agg_logFC`, `agg_logCPM`, `agg_PValue`, `agg_FDR` |
| `res$regions` / `significant_regions.tsv` | `chr`, `start`, `end`, `direction`, `n_windows`, `n_genes`, `min_FDR`, `peak_sg_logFC`, `mean_gene_logFC` |
| `run_info.txt` | all parameters and the R session |
| `genome_crawl_plots.pdf` | SG track, signed fry track, meta-gene track |

### Reference crawl (`genome_crawl_reference()`, `write_crawl_reference()`)

| Table / file | Columns |
|---|---|
| `res$comparisons[[group]]$genes` / `genes_<reference>_vs_<group>.csv` | limma-trend per gene (`logFC`, `SE_logFC`, `AveExpr`, `t`, `P.Value`, `adj.P.Val`), position, `arm`, `sg_logFC_at_gene` |
| `...$windows` / `windows_<reference>_vs_<group>.csv` | as above plus `arm`, `direction`, `significant` |
| `res$regions` / `regions_Reference.csv` | `comparison`, `chr`, `start`, `end`, `arms`, `direction`, `n_windows`, `n_genes`, `min_fry_FDR`, `peak_sg_logFC`, `mean_gene_logFC`, `top_genes` |
| `res$arms` / `arms_Reference.csv` | `comparison`, `group`, `arm`, `n_genes`, `mean_logFC`, `median_logFC`, `weighted_logFC`, `fry_Direction`, `fry_PValue`, `fry_FDR` |
| `arm_scores_per_sample.csv`, `arm_score_calls_summary.csv` | per-sample arm scores; % of samples per group above / below the reference range |
| `sensitivity.csv` | agreement of each rerun with the main run |
| `per_sample_SG.rds` | each sample's smoothed profile |
| figures | `genome_crawl_Reference_tracks.pdf`, `_summary.pdf/.png`, `_circos.pdf/.png`, `_circos_samples.pdf/.png` |

### How to interpret

- **`fry` is the inferential test.** It tests the window's genes as a set and
  allows for correlation between neighbouring genes. The SG p-value treats
  genes as independent (apart from a dispersion factor): use it to screen and
  to see the shape of the curve, not as the test.
- **`sg_logFC`** is the size of the regional shift at the window centre;
  `peak_sg_logFC` the largest in a region. A one-copy gain (3 copies vs 2) in
  every sample of a group gives at most about +0.58 log2 (log2 3/2), usually
  less because of dosage compensation; a shift carried by part of the samples
  gives less again.
- **The meta-gene test** (count crawl) sums the window's counts, so the most
  highly expressed genes dominate it. Read it next to fry and SG.
- **Regions** are chains of overlapping significant windows: their ends are
  approximate, to within about half a window.
- A region can reflect copy number, but also cell-type composition or a
  co-regulated gene cluster. Per-sample arm scores and the sensitivity runs
  (Plus) help tell these apart.

## 8. Helper tools

Optional tools in both packages. They prepare and check inputs and help read
the results; none of them changes what the crawl computes.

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

### Checking inputs before a run

```r
check_crawl_inputs(inp$counts, inp$samples, inp$annotation,
                   design_formula = "~ 0 + condition")
```

```
Genome crawl input check: 0 problems, 0 warnings

[ok]      Counts: 12150 genes x 6 samples
[ok]      Library sizes: 5.2e+06 to 8.1e+06 reads
[ok]      Samples: all 6 samples found in counts
[ok]      Design: design columns: groupB (3 samples), groupA (3 samples)
[ok]      Comparison: groupB - groupA: positive log2FC = higher in groupB
[ok]      Gene IDs: 12150 of 12150 count genes (100%) have coordinates on kept chromosomes
[ok]      Chromosomes: 6 chromosomes: chr1 chr2 chr3 chr4 chr5 chrX
[ok]      Windows: about 1221 windows with >= 5 genes (before expression filtering; usually fewer after)

Ready to run.
```

From a terminal, `check_inputs.R` does the same for files, with the
arguments of `genome_crawl.R`:

```sh
Rscript "$(Rscript -e 'cat(system.file("scripts","check_inputs.R",package="genomecrawlBasic"))')" \
  counts_file=counts.tsv sample_sheet=samples.tsv annotation_file=genes.tsv \
  design_formula="~ 0 + condition"
```

For the reference crawl, `check_reference_inputs()` also tells you whether
the values look log-scale, how many genes pass `min_mean_expr`, and names any
chromosome with no gene above it.

### Inputs from R objects

```r
inp <- crawl_inputs_from(dds)                       # DESeq2 DESeqDataSet, raw counts
inp <- crawl_inputs_from(y)                         # edgeR DGEList with $genes coordinates
ri  <- reference_inputs_from(DESeq2::vst(dds), group = "condition")   # reference crawl
```

### Reports

`crawl_report(res)` writes one self-contained HTML page: the comparison, the
summary counts, the regions table, the plots, the 10 genes with the largest
fold change in each of the strongest regions, and the settings. For a
reference crawl it adds the arm table, the per-sample arm-score calls and the
figures. It needs pandoc, which comes with RStudio.

## 9. Troubleshooting

| Message | Cause and fix |
|---|---|
| `Samples not found in counts: ...` | The sample sheet's `sample` column (or `sample_col`) does not match the count column names. |
| `No genes could be matched to annotation / chrom_regex` | Gene IDs differ between counts and coordinates (e.g. symbols vs Ensembl IDs), or chromosome names do not match `chrom_regex` (e.g. `NC_000001.11`). |
| `annotation_file needs gene_id, chr, start, end columns` | Rename the coordinate columns. |
| `Provide annotation_file, gtf_file, or featureCounts output with coordinates` | No gene coordinates were given. |
| `gtf_file requires the rtracklayer package` | `BiocManager::install("rtracklayer")`. |
| `Sample types not in expression file: ...` | `reference` or `groups` are not in `sample_type` (the defaults are the Wilms groups). |
| `values must be length 1` from `write_crawl()` | More than two groups in the count crawl: run two groups at a time. |
| Error in `seq(...)` in the reference crawl | A chromosome with no gene above `min_mean_expr`: remove it from `annotation` or lower `min_mean_expr`. |
| `subscript out of bounds` in `plot_crawl_circos(..., "samples")` | The per-sample circos orders samples by the `1q` arm score, so it needs chr1 genes. |
| Very few windows | Not enough genes per window: lower `min_genes` or widen `window_size`. |

## 10. Credit and citation

**Tobias K. Karakach, PhD** (Professor, Department of Pharmacology, Dalhousie
University) developed the genome crawl: the method and the scripts
`genome_crawl_edgeR.R` and `06_genome_crawl_Reference.R`
([itikadi/WilmTumorBenchmark](https://github.com/itikadi/WilmTumorBenchmark)).
The packages compute exactly what the scripts compute.

Cite with `citation("genomecrawlBasic")` or `citation("genomecrawlPlus")`.
The original scripts carry no licence; all rights are reserved by Tobias K. Karakach,
so ask him before redistributing.
