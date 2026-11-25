suppressMessages(library(SeuratObject))
args <- commandArgs(trailingOnly = TRUE)
obj <- readRDS(args[1])
cat("class:", paste(class(obj), collapse=", "), "\n")
md <- obj@meta.data
cat("meta.data dim:", paste(dim(md), collapse=" x "), "\n")
cat("assays:", paste(names(obj@assays), collapse=", "), "\n")
for (a in names(obj@assays)) {
  d <- tryCatch(dim(obj@assays[[a]]), error=function(e) NA)
  cat("  assay", a, "dim:", paste(d, collapse=" x "), "\n")
}
cat("\ncolnames(meta.data):\n"); print(colnames(md))
cat("\n-- categorical columns (2..300 levels):\n")
for (nm in colnames(md)) {
  v <- md[[nm]]
  if (is.character(v) || is.factor(v)) {
    u <- unique(as.character(v)); u <- u[!is.na(u)]
    if (length(u) >= 2 && length(u) <= 300) {
      cat("\n==", nm, "(", length(u), "levels )\n")
      print(sort(table(as.character(v)), decreasing = TRUE))
    }
  }
}
write.table(data.frame(barcode = rownames(md), md, check.names = FALSE),
            file = args[2], sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nwrote", args[2], "\n")
