# Writes the parity inputs. Usage: Rscript make_inputs.R <out dir>
out <- commandArgs(trailingOnly = TRUE)[1]; dir.create(out, showWarnings = FALSE)
library(genomecrawlBasic)
d <- simulate_crawl_data(seed = 1)

# (a) CSV, Ensembl-style IDs with versions in the counts and without in the
#     annotation (strip_gene_version), sample_type design, shuffled sample sheet
ens <- sprintf("ENSG%011d", seq_len(nrow(d$counts)))
cnt <- data.frame(gene_id = paste0(ens, ".", 1 + seq_along(ens) %% 7), d$counts, check.names = FALSE)
write.csv(cnt, file.path(out, "counts.csv"), row.names = FALSE)
meta <- data.frame(sample = d$samples$sample, sample_type = d$samples$group)[c(4, 1, 6, 2, 5, 3), ]
write.csv(meta, file.path(out, "meta.csv"), row.names = FALSE)
an <- data.frame(Gene_ID = ens, seqnames = d$annot$chr, start_position = d$annot$start, end_position = d$annot$end)
write.csv(an, file.path(out, "annot.csv"), row.names = FALSE)

# (b) featureCounts output with BAM paths as sample columns and multi-exon fields
fc <- data.frame(Geneid = d$annot$gene_id,
                 Chr = paste(d$annot$chr, d$annot$chr, sep = ";"),
                 Start = paste(d$annot$start, d$annot$start + 100, sep = ";"),
                 End = paste(d$annot$end - 50, d$annot$end, sep = ";"),
                 Strand = "+;+", Length = d$annot$end - d$annot$start, check.names = FALSE)
fc <- cbind(fc, setNames(as.data.frame(d$counts), paste0("/data/bam/", colnames(d$counts), ".bam")))
writeLines("# Program:featureCounts v2.0.6", file.path(out, "fc.tsv"))
suppressWarnings(write.table(fc, file.path(out, "fc.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, append = TRUE))
write.table(data.frame(sample = d$samples$sample, group = d$samples$group), file.path(out, "meta_fc.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(names(d$chrom_sizes), d$chrom_sizes + 5e6), file.path(out, "chrom.sizes"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

# (c) three groups (first pair only is tested; run_info.txt fails)
meta3 <- data.frame(sample = d$samples$sample, sample_type = c("A", "A", "B", "B", "C", "C"))
write.csv(meta3, file.path(out, "meta3.csv"), row.names = FALSE)

# (d) reference crawl input in the layout of script 06 (generator shared with
#     genomecrawlPlus's tests)
source(file.path(commandArgs(trailingOnly = TRUE)[2], "genomecrawlPlus", "tests", "testthat", "helper-reference.R"))
r <- make_reference_input()
saveRDS(r$expression, file.path(out, "expression.rds"))
saveRDS(r$annotation, file.path(out, "annotation.rds"))
write.csv(data.frame(gene_id = r$artefacts), file.path(out, "artefacts.csv"), row.names = FALSE)
