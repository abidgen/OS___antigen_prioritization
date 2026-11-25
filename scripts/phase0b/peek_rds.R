args <- commandArgs(trailingOnly = TRUE)
x <- readRDS(args[1])
cat("class:", paste(class(x), collapse=", "), "\n")
cat("is.data.frame:", is.data.frame(x), "\n")
if (is.data.frame(x) || is.matrix(x)) {
  cat("dim:", paste(dim(x), collapse=" x "), "\n")
  cat("colnames:\n"); print(colnames(x))
  cat("\nhead:\n"); print(utils::head(as.data.frame(x), 4))
  cat("\n-- candidate annotation columns (character/factor, 2..200 levels):\n")
  for (nm in colnames(x)) {
    v <- x[[nm]]
    if (is.character(v) || is.factor(v)) {
      u <- unique(as.character(v)); u <- u[!is.na(u)]
      if (length(u) >= 2 && length(u) <= 200) {
        cat("\n==", nm, "(", length(u), "levels )\n")
        print(sort(table(as.character(v)), decreasing=TRUE)[1:min(60, length(u))])
      }
    }
  }
} else if (is.list(x)) {
  cat("list names:\n"); print(names(x))
}
