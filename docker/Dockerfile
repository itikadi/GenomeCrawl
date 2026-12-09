# R environment used to check the genome crawl packages:
# R 4.5 and Bioconductor 3.22 (edgeR, limma), with the packages needed for
# the tests, vignettes, circos figures and GTF input.
#
#   docker build -t genomecrawl-dev:local docker
#   docker run --rm -v "$PWD":/work -w /work genomecrawl-dev:local \
#     R CMD check --no-manual genomecrawlBasic_0.1.0.tar.gz
FROM bioconductor/bioconductor_docker:RELEASE_3_22
RUN apt-get update && apt-get install -y --no-install-recommends pandoc qpdf \
    && rm -rf /var/lib/apt/lists/*
RUN Rscript -e 'BiocManager::install(c("edgeR", "limma", "GenomicRanges", "IRanges", "SummarizedExperiment", "ComplexHeatmap", "rtracklayer"), update = FALSE, ask = FALSE)' \
 && Rscript -e 'install.packages(c("ggplot2", "patchwork", "circlize", "testthat", "roxygen2", "knitr", "rmarkdown"))' \
 && Rscript -e 'for (p in c("edgeR", "limma", "GenomicRanges", "IRanges", "SummarizedExperiment", "ComplexHeatmap", "rtracklayer", "ggplot2", "patchwork", "circlize", "testthat", "roxygen2", "knitr", "rmarkdown")) stopifnot(requireNamespace(p, quietly = TRUE))'
WORKDIR /work
