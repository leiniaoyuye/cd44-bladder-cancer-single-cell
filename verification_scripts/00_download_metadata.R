source(file.path(dirname(sub("^--file=", "", commandArgs(trailingOnly = FALSE)[grepl("^--file=", commandArgs(trailingOnly = FALSE))])), "_helpers.R"))

# Optional metadata downloader. Run with --download to retrieve GEO series
# matrix metadata. Large expression objects are not downloaded automatically.
accessions <- c("GSE135337", "GSE222315", "GSE169379")
prefix <- sub("[0-9]{3}$", "nnn", accessions)
urls <- sprintf(
  "https://ftp.ncbi.nlm.nih.gov/geo/series/%s/%s/matrix/%s_series_matrix.txt.gz",
  prefix, accessions, accessions
)
manifest <- data.frame(accession = accessions, metadata_url = urls)
print(manifest, row.names = FALSE)

if ("--download" %in% commandArgs(trailingOnly = TRUE)) {
  destination <- file.path(repo_root(), "data", "public_metadata")
  dir.create(destination, recursive = TRUE, showWarnings = FALSE)
  for (i in seq_len(nrow(manifest))) {
    target <- file.path(destination, basename(manifest$metadata_url[i]))
    download.file(manifest$metadata_url[i], target, mode = "wb")
  }
}
