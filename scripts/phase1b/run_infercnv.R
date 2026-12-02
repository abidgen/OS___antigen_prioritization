#!/usr/bin/env Rscript
# Step 6: per-patient inferCNV, as specified in docs/malignant_cell_classification_spec.md.
#
#   Rscript run_infercnv.R <counts_mtx_dir> <gene_order.tsv> <out_dir> <patient> [threads]
#
# Input directory (written by export_patient_for_infercnv.py) holds, for ONE patient:
#   counts.mtx  genes.tsv  cells.tsv  annotations.tsv
# annotations.tsv is cell<TAB>group, where group is `reference` for immune/endothelial cells
# and `observation` for everything else.
#
# PER PATIENT, NEVER POOLED. Osteosarcoma genomes are copy-number chaotic and patient-specific;
# pooling would average distinct CNV profiles and blur the signal the classification depends on.
# Each patient's own immune and endothelial cells are its reference, so a batch effect between
# patients cannot masquerade as a copy-number change.
#
# Run in the dedicated env: ~/miniforge3/envs/osarc-infercnv/bin/Rscript
suppressMessages({library(infercnv); library(Matrix)})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("usage: run_infercnv.R <in_dir> <gene_order.tsv> <out_dir> <patient> [threads]")
in_dir <- args[1]; gene_order_tsv <- args[2]; out_dir <- args[3]; patient <- args[4]
threads <- if (length(args) >= 5) as.integer(args[5]) else 4L

set.seed(0)
cat("patient:", patient, "| infercnv", as.character(packageVersion("infercnv")),
    "| threads", threads, "\n")

counts <- Matrix::readMM(file.path(in_dir, "counts.mtx"))
genes <- read.delim(file.path(in_dir, "genes.tsv"), header = FALSE)[[1]]
cells <- read.delim(file.path(in_dir, "cells.tsv"), header = FALSE)[[1]]
rownames(counts) <- genes; colnames(counts) <- cells
counts <- as(counts, "CsparseMatrix")
cat("counts:", paste(dim(counts), collapse = " x "), "\n")

ann_path <- file.path(in_dir, "annotations.tsv")
ann <- read.delim(ann_path, header = FALSE, row.names = 1)
stopifnot(identical(sort(rownames(ann)), sort(colnames(counts))))
cat("groups:", paste(names(table(ann[[1]])), table(ann[[1]]), sep = "=", collapse = " "), "\n")

# the gene-order file inferCNV wants: gene, chr, start, end -- no header, rownames = gene
go <- read.delim(gene_order_tsv)
go <- go[!duplicated(go$symbol), ]
go <- go[go$symbol %in% rownames(counts), c("symbol", "chr", "start", "end")]
rownames(go) <- go$symbol; go$symbol <- NULL
go_path <- file.path(out_dir, "gene_order_used.tsv")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write.table(go, go_path, sep = "\t", quote = FALSE, col.names = FALSE)
cat("genes with position:", nrow(go), "of", nrow(counts), "\n")

obj <- infercnv::CreateInfercnvObject(
  raw_counts_matrix = counts,
  annotations_file  = ann_path,
  gene_order_file   = go_path,
  ref_group_names   = "reference",
  delim             = "\t")

obj <- infercnv::run(
  obj,
  cutoff            = 0.1,          # 10x default
  out_dir           = out_dir,
  cluster_by_groups = TRUE,
  denoise           = TRUE,
  # HMM is OFF for the pilot. This is a COMPUTE decision, not a method substitution: the
  # classification in src/scoring/malignancy.py reads only the denoised residual matrix
  # (CNV burden + consensus correlation) and never consumes inferCNV's HMM state calls, so
  # HMM = TRUE would add hours per patient of i6/subcluster inference whose output nothing
  # downstream reads. Recorded in docs/malignant_cell_classification_spec.md. If a later stage
  # needs discrete gain/loss states (e.g. an amplification-linked expression feature),
  # it is re-enabled then and the run is redone, not back-filled.
  HMM               = FALSE,
  analysis_mode     = "subclusters",
  num_threads       = threads,
  no_plot           = TRUE,         # plots are generated separately; they dominate runtime
  save_rds          = FALSE,
  save_final_rds    = TRUE,
  resume_mode       = TRUE)

cat("done:", out_dir, "\n")
