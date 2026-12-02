#!/usr/bin/env Rscript
# Item 4b: independent doublet sensitivity with scDblFinder.
#
#   Rscript run_scdblfinder.R <out_dir> [PATIENT ...]
#
# PRESPECIFIED SETTINGS, fixed here before any output was inspected and NOT tuned against
# benchmark or target recovery:
#   * one run per patient, on the QC-passing cells as they stood BEFORE Scrublet removal
#     (patients are never pooled: the artificial-doublet null depends on the library);
#   * clusters = FALSE -> random artificial doublets. Chosen so the call is INDEPENDENT of this
#     project's Leiden clustering and lineage annotation; a cluster-based null would inherit
#     exactly the annotation whose robustness is being tested;
#   * dbr = NULL -> scDblFinder's own cell-count-based expected rate. Scrublet was run at a
#     fixed 0.05; importing that figure would make the two methods share an assumption and stop
#     this from being independent;
#   * set.seed(0), the pipeline seed; all other arguments at package defaults
#     (nfeatures = 1000, dims = 20, k = NULL, propRandom = 0, includePCs = 5).
#
# The primary analysis stays Scrublet-based. This produces a second opinion, nothing more:
# neither method's threshold is adjusted, and no patient is forced toward any rate.
suppressMessages({
  library(Matrix); library(SingleCellExperiment); library(scDblFinder); library(BiocParallel)
})
args <- commandArgs(trailingOnly = TRUE)
out <- args[1]
indir <- file.path(out, "scdbl_input")
dest <- file.path(out, "scdbl_output")
dir.create(dest, showWarnings = FALSE, recursive = TRUE)

pats <- if (length(args) > 1) args[-1] else
  sub("\\.mtx\\.gz$", "", basename(Sys.glob(file.path(indir, "*.mtx.gz"))))

cat("scDblFinder", as.character(packageVersion("scDblFinder")), "| patients:",
    paste(pats, collapse = " "), "\n")

for (p in pats) {
  fo <- file.path(dest, paste0(p, ".tsv.gz"))
  if (file.exists(fo)) { cat(sprintf("  %-6s cached\n", p)); next }
  t0 <- Sys.time()
  m <- readMM(gzfile(file.path(indir, paste0(p, ".mtx.gz"))))
  cells <- readLines(file.path(indir, paste0(p, ".cells.tsv")))
  genes <- readLines(file.path(indir, paste0(p, ".genes.tsv")))
  stopifnot(nrow(m) == length(genes), ncol(m) == length(cells))
  m <- as(m, "CsparseMatrix")
  rownames(m) <- make.unique(genes); colnames(m) <- cells
  sce <- SingleCellExperiment(list(counts = m))
  set.seed(0)
  sce <- scDblFinder(sce, clusters = FALSE, dbr = NULL, BPPARAM = SerialParam())
  d <- data.frame(cell = colnames(sce),
                  scdbl_score = as.numeric(sce$scDblFinder.score),
                  scdbl_class = as.character(sce$scDblFinder.class),
                  scdbl_weighted = as.numeric(sce$scDblFinder.weighted),
                  scdbl_cxds_score = as.numeric(sce$scDblFinder.cxds_score),
                  stringsAsFactors = FALSE)
  gz <- gzfile(fo, "w"); write.table(d, gz, sep = "\t", quote = FALSE, row.names = FALSE)
  close(gz)
  cat(sprintf("  %-6s %6d cells | doublets %5d (%.2f%%) | %.1f min\n", p, nrow(d),
              sum(d$scdbl_class == "doublet"),
              100 * mean(d$scdbl_class == "doublet"),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  rm(m, sce, d); gc(verbose = FALSE)
}
cat("done\n")
