options(stringsAsFactors = FALSE)
library(data.table)
source(file.path(dirname(sub("^--file=", "", commandArgs(trailingOnly = FALSE)[grepl("^--file=", commandArgs(trailingOnly = FALSE))])), "_helpers.R"))

# Reconstructed raw-data audit; this is not the original Seurat/scds object history.
raw_dir <- Sys.getenv("CD44_RAW_GSE135337", unset = "")
source_table <- file.path(repo_root(), "source_data", "FigureS1_sample_QC.csv")
results_dir <- file.path(repo_root(), "results")
dir.create(results_dir, showWarnings = FALSE)
if (!nzchar(raw_dir)) stop("Set CD44_RAW_GSE135337 to the local GSE135337/raw directory.")
if (!file.exists(source_table)) stop("Missing Source Data: ", source_table)

source_qc <- fread(source_table)[cohort == "GSE135337"]
files <- sort(list.files(raw_dir, pattern = "\\.gz$", full.names = TRUE))
if (!length(files)) stop("No compressed expression tables found in CD44_RAW_GSE135337: ", raw_dir)
out <- list()
for (path in files) {
  sample_id <- sub("^.*_(BC[0-9]+|BCN)_gene_cell_exprs_table.*$", "\\1", basename(path))
  dat <- fread(path)
  symbol <- dat[[2L]]
  counts <- as.matrix(dat[, -(1:2), with = FALSE])
  storage.mode(counts) <- "numeric"
  detected <- colSums(counts > 0)
  umi <- colSums(counts)
  mt <- grepl("^(MT-|mt-)", symbol)
  mt_umi <- if (any(mt)) colSums(counts[mt, , drop = FALSE]) else rep(0, ncol(counts))
  pct_mt <- 100 * mt_umi / pmax(umi, 1)
  keep <- detected >= 200 & detected <= 7500 & umi >= 500 & pct_mt <= 20
  after_qc <- sum(keep)
  rate <- min(0.10, 0.008 * after_qc / 1000)
  predicted <- round(after_qc * rate)
  out[[sample_id]] <- data.frame(
    sample_id = sample_id,
    cells_input_recomputed = ncol(counts),
    cells_after_qc_recomputed = after_qc,
    predicted_doublets_recomputed = predicted,
    cells_final_recomputed = after_qc - predicted
  )
  rm(dat, counts); gc()
}

recomputed <- rbindlist(out)
merged <- merge(recomputed, source_qc, by = "sample_id")
merged[, input_qc_final_counts_match :=
  cells_input_recomputed == cells_input &
  cells_after_qc_recomputed == cells_after_qc &
  predicted_doublets_recomputed == predicted_doublets &
  cells_final_recomputed == cells_final]
write.csv(merged[, .(sample_id, cells_input_recomputed, cells_after_qc_recomputed,
                     cells_after_qc, predicted_doublets_recomputed,
                     predicted_doublets, cells_final_recomputed, cells_final,
                     input_qc_final_counts_match)],
          file.path(results_dir, "GSE135337_QC_recomputed_from_raw.csv"), row.names = FALSE)
stopifnot(nrow(merged) == nrow(source_qc), setequal(merged$sample_id, source_qc$sample_id))
print(merged[, .(sample_id, input_qc_final_counts_match)])
stopifnot(all(merged$input_qc_final_counts_match))
