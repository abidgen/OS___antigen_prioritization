#!/usr/bin/env Rscript
# Phase 1b Steps 6 + 2: verify the pediatric atlas COUNT-to-METADATA join explicitly, then
# export per-(gene, donor, compartment, enrichment, assay) count summaries.
#
#   Rscript atlas_counts_export.R <annotated_map.RDS> <candidates.tsv> <out_prefix>
#
# Why the join is verified here and not taken on trust: Phase 0b compared metadata to
# metadata, which cannot detect a counts/metadata misalignment. A silent column-order mismatch
# between the count matrix and meta.data would attribute every cell's expression to the wrong
# donor and cell type, and every liability decision downstream would be wrong while looking
# perfectly well-formed. So: identical(colnames(counts), rownames(meta.data)) is asserted for
# EVERY assay, and the script stops if it fails.
#
# FEATURE PRESENCE is exported separately from expression: a candidate absent from the assay's
# feature space is MISSING, never a zero. The RNA feature list is written out so the Python
# side sets gene_measured from the assay's own universe rather than from an observed zero.
#
# Outputs (<out_prefix>_*.tsv):
#   join_check      per-assay dimensions and the identical() result
#   features        every candidate gene x assay with measured = gene in that assay's features
#   evidence        per (gene, donor, compartment, enrichment, assay): n_cells, n_detected,
#                   mean of the library-size-normalized expression over the group's cells
#   adt_panel       ADT features present, for protein-evidence reporting (never gating here)
suppressMessages({library(SeuratObject); library(Matrix)})

args <- commandArgs(trailingOnly = TRUE)
rds <- args[1]; cand_tsv <- args[2]; prefix <- args[3]

# Tier A/B marrow compartments from config/liability_tiers.yaml (pediatric_atlas_labels)
COMPARTMENTS <- list(marrow_HSC = "HSC",
                     marrow_early_progenitors = c("LMPP", "MEP"),
                     bone_MSC = "MSC")

cat("reading", rds, "\n"); flush.console()
obj <- readRDS(rds)
md <- obj@meta.data
cat("object:", paste(class(obj), collapse = ","), "| meta.data:",
    paste(dim(md), collapse = " x "), "| assays:", paste(names(obj@assays), collapse = ","), "\n")

# The atlas stores Seurat v5 Assay5 objects and only SeuratObject is installed (the full
# Seurat package is not), so GetAssayData's generic dispatch is unavailable. LayerData is the
# v5 API; the fallback reads the layer slot directly and re-attaches dimnames from the assay's
# own feature/cell maps, which is where Assay5 keeps them.
get_counts <- function(o, a) {
  m <- tryCatch(SeuratObject::LayerData(o, assay = a, layer = "counts"),
                error = function(e) NULL)
  if (!is.null(m) && !is.null(rownames(m)) && !is.null(colnames(m))) return(m)
  A <- o@assays[[a]]
  m <- A@layers$counts
  rownames(m) <- rownames(A@features)
  colnames(m) <- rownames(A@cells)
  m
}

# Only MEASURED assays are used. The object also carries, and this script deliberately
# EXCLUDES:
#   SCT                            a normalized derivative of RNA, not an independent
#                                  measurement; counts come from the RNA assay
#   prediction.score.celltype.*    label-transfer scores from the DISCO and Stuart references,
#                                  which is exactly the non-independence the project's reference-independence rule
#                                  warns about: they are predictions, never evidence
#   predicted_ADT_Stuart           IMPUTED protein. It must never be merged with measured ADT
#                                  (protein_evidence imputed_infinityflow vs measured_ADT), so
#                                  it is not read at all here.
ASSAYS_USED <- c("RNA", "ADT")
excluded <- setdiff(names(obj@assays), ASSAYS_USED)
cat("assays used:", paste(ASSAYS_USED, collapse = ","), "| EXCLUDED by rule:",
    paste(excluded, collapse = ","), "\n")
write.table(data.frame(assay = excluded,
                       reason = ifelse(grepl("^prediction.score", excluded), "label_transfer_prediction",
                                ifelse(excluded == "predicted_ADT_Stuart", "imputed_protein_never_merged",
                                ifelse(excluded == "SCT", "normalized_derivative_of_RNA", "not_needed")))),
            paste0(prefix, "_excluded_assays.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---------------------------------------------------------------- 1. the join check
jc <- list()
for (a in ASSAYS_USED) {
  m <- get_counts(obj, a)
  ok <- identical(colnames(m), rownames(md))
  same_set <- setequal(colnames(m), rownames(md))
  jc[[a]] <- data.frame(assay = a, n_features = nrow(m), n_cells = ncol(m),
                        n_meta_cells = nrow(md),
                        colnames_identical_to_meta_rownames = ok,
                        same_cell_set = same_set,
                        n_only_in_counts = length(setdiff(colnames(m), rownames(md))),
                        n_only_in_meta = length(setdiff(rownames(md), colnames(m))))
  cat(sprintf("  %-5s %6d features x %6d cells | identical(colnames, meta rownames): %s\n",
              a, nrow(m), ncol(m), ok))
  if (!ok) {
    if (!same_set) stop("FATAL: ", a, " cell barcodes are not even the same SET as meta.data")
    stop("FATAL: ", a, " counts columns are not in meta.data row order; aborting rather than ",
         "silently mis-attributing cells to donors")
  }
}
jc <- do.call(rbind, jc)
write.table(jc, paste0(prefix, "_join_check.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

stopifnot(all(c("ann_l3", "donor", "enrichment") %in% colnames(md)))
cat("donors:", paste(sort(unique(md$donor)), collapse = ","), "\n")

# ---------------------------------------------------------------- 2. feature presence
cand <- read.delim(cand_tsv, comment.char = "#")
genes <- sort(unique(cand$gene[cand$candidate == "True" | cand$candidate == TRUE]))
cat("candidates:", length(genes), "\n")

# ADT features are ANTIBODY names (Hu.CD101, Hu.CD105-43A3), not HGNC symbols. Testing
# `genes %in% rownames(ADT)` directly therefore matched nothing and produced the false claim
# that the panel measures 0 of the 2,801 candidates (corrected 2026-11-27). The antibody->gene
# map built in Phase 0b is applied instead; isotype controls and non-exact mappings (multi-gene,
# complex, isoform-specific, glycan epitopes) never count as measuring a gene.
adt_map_path <- file.path(dirname(dirname(prefix)), "phase0b", "adt_gene_map.tsv")
adt_gene_for_feature <- function(features) {
  if (!file.exists(adt_map_path)) {
    warning("adt_gene_map.tsv not found; ADT feature presence left empty")
    return(character(0))
  }
  mp <- read.delim(adt_map_path)
  mp <- mp[mp$mapping_status == "exact" & !is.na(mp$hgnc_symbols) & mp$hgnc_symbols != "", ]
  mp <- mp[mp$adt_feature %in% features, ]
  unique(unlist(strsplit(mp$hgnc_symbols, ";")))
}

feat <- do.call(rbind, lapply(ASSAYS_USED, function(a) {
  f <- rownames(get_counts(obj, a))
  measured_names <- if (a == "ADT") adt_gene_for_feature(f) else f
  data.frame(gene = genes, assay = a, measured = genes %in% measured_names)
}))
write.table(feat, paste0(prefix, "_features.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
for (a in unique(feat$assay)) {
  s <- feat[feat$assay == a, ]
  cat(sprintf("  feature presence %-5s: %d of %d candidates measured\n",
              a, sum(s$measured), nrow(s)))
}

# ADT panel, for protein-evidence reporting only (the pilot gate is RNA-only)
adt_assay <- intersect(c("ADT"), ASSAYS_USED)
if (length(adt_assay)) {
  write.table(data.frame(adt_feature = rownames(get_counts(obj, adt_assay[1]))),
              paste0(prefix, "_adt_panel.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}

# ---------------------------------------------------------------- 3. per-group summaries
rna <- get_counts(obj, "RNA")
present <- intersect(genes, rownames(rna))
cat("RNA counts:", paste(dim(rna), collapse = " x "), "| candidates present:", length(present), "\n")

keep_labels <- unlist(COMPARTMENTS, use.names = FALSE)
sel <- which(md$ann_l3 %in% keep_labels)
cat("cells in marrow compartments of interest:", length(sel), "\n")
lib <- Matrix::colSums(rna)                       # library size per cell, ALL genes
sub <- rna[present, sel, drop = FALSE]
md_sub <- md[sel, , drop = FALSE]
lib_sub <- lib[sel]

comp_of <- setNames(rep(names(COMPARTMENTS), lengths(COMPARTMENTS)), unlist(COMPARTMENTS))
grp <- interaction(comp_of[as.character(md_sub$ann_l3)], md_sub$donor, md_sub$enrichment,
                   drop = TRUE, sep = "|")
cat("groups:", length(levels(grp)), "\n")

ind <- sub; ind@x <- rep(1, length(ind@x))        # detection indicator (count >= 1)
cpm <- sub
cpm@x <- cpm@x / rep.int(lib_sub, diff(cpm@p))[cpm@i + 1L] * 1e4   # per-cell normalized
rows <- list()
for (g in levels(grp)) {
  cols <- which(grp == g)
  parts <- strsplit(g, "|", fixed = TRUE)[[1]]
  n_det <- Matrix::rowSums(ind[, cols, drop = FALSE])
  mean_e <- Matrix::rowSums(cpm[, cols, drop = FALSE]) / length(cols)
  rows[[g]] <- data.frame(gene = present, compartment = parts[1], donor = parts[2],
                          enrichment = parts[3], assay = "cite_seq_rna",
                          n_cells = length(cols), n_detected = as.integer(n_det),
                          mean_norm_expression = as.numeric(mean_e))
}
ev <- do.call(rbind, rows)
write.table(ev, paste0(prefix, "_evidence.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("wrote", paste0(prefix, "_evidence.tsv"), "with", nrow(ev), "rows\n")

agg <- aggregate(cbind(n_cells = n_cells) ~ compartment + donor + enrichment,
                 data = unique(ev[, c("compartment", "donor", "enrichment", "n_cells")]),
                 FUN = sum)
print(agg[order(agg$compartment, agg$donor), ], row.names = FALSE)
cat("done\n")
