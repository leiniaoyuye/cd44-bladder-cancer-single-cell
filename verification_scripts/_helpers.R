# Reconstructed Source Data verification helpers.
# These functions audit exported manuscript-linked tables. They are not the
# original object-level Seurat/edgeR execution history.

repo_root <- function() {
  configured_root <- Sys.getenv("CD44_REPO_ROOT", unset = "")
  if (nzchar(configured_root)) return(configured_root)
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- sub("^--file=", "", args[grepl("^--file=", args)])
  if (length(file_arg) == 1L) {
    return(file.path(dirname(file_arg), ".."))
  }
  normalizePath(getwd(), winslash = "/")
}

read_source <- function(filename) {
  path <- file.path(repo_root(), "source_data", filename)
  if (!file.exists(path)) stop("Missing Source Data file: ", path)
  read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
}

assert_true <- function(condition, message) {
  if (!isTRUE(condition)) stop(message, call. = FALSE)
  invisible(TRUE)
}

paired_wilcox <- function(data, id, group, value, group_a, group_b) {
  wide <- reshape(
    data[c(id, group, value)], idvar = id, timevar = group, direction = "wide"
  )
  a <- wide[[paste0(value, ".", group_a)]]
  b <- wide[[paste0(value, ".", group_b)]]
  keep <- is.finite(a) & is.finite(b)
  test <- wilcox.test(a[keep], b[keep], paired = TRUE, exact = FALSE)
  list(n = sum(keep), median_delta = median(a[keep] - b[keep]), p_value = test$p.value)
}
