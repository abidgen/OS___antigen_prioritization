#!/usr/bin/env Rscript
# Export the denoised residual matrix and the reference/observation split from a finished
# inferCNV object, so the Python classifier can read them.
#
#   Rscript extract_infercnv_residuals.R <infercnv_out_dir> <patient>
#
# Why this exists: inferCNV writes `infercnv.observations.txt` only as part of its plotting
# step, and the pilot runs with no_plot=TRUE (plots dominate runtime and nothing downstream
# reads them). The matrices are still present inside `run.final.infercnv_obj@expr.data`, so
# they are exported here instead of re-running the inference.
#
# Writes into the same directory:
#   residuals.tsv.gz   genes (rows, genomic order) x cells, the denoised residual values
#   cnv_cells.tsv      cell, group (reference|observation)
#   cnv_genes.tsv      gene, chr   (the genes actually retained by inferCNV)
suppressMessages({library(infercnv); library(Matrix)})
args <- commandArgs(trailingOnly = TRUE)
d <- args[1]; patient <- args[2]

f <- file.path(d, "run.final.infercnv_obj")
if (!file.exists(f)) stop("no run.final.infercnv_obj in ", d)
obj <- readRDS(f)
m <- obj@expr.data
cat(patient, "residual matrix:", paste(dim(m), collapse = " x "), "\n")

ref_idx <- unlist(obj@reference_grouped_cell_indices)
obs_idx <- unlist(obj@observation_grouped_cell_indices)
cells <- data.frame(cell = colnames(m),
                    group = ifelse(seq_len(ncol(m)) %in% ref_idx, "reference", "observation"))
stopifnot(nrow(cells) == ncol(m))
cat("  reference:", sum(cells$group == "reference"),
    "| observation:", sum(cells$group == "observation"), "\n")

gene_order <- obj@gene_order
genes <- data.frame(gene = rownames(m),
                    chr = as.character(gene_order[rownames(m), "chr"]))

gz <- gzfile(file.path(d, "residuals.tsv.gz"), "w")
write.table(m, gz, sep = "\t", quote = FALSE, col.names = NA)
close(gz)
write.table(cells, file.path(d, "cnv_cells.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(genes, file.path(d, "cnv_genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("  wrote residuals.tsv.gz, cnv_cells.tsv, cnv_genes.tsv\n")
cat("  chromosomes:", length(unique(genes$chr)), "| genes:", nrow(genes), "\n")
