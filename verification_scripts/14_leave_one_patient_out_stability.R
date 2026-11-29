# Leave-one-patient-out sensitivity analysis for the discovery-derived programme.
# Usage: Rscript verification_scripts/14_leave_one_patient_out_stability.R <retained-cache> <repo-root> <output-dir>

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: 14_leave_one_patient_out_stability.R <retained-cache> <repo-root> <output-dir>")
}

cache <- normalizePath(args[[1]], winslash = "/")
repo <- normalizePath(args[[2]], winslash = "/")
out <- normalizePath(args[[3]], winslash = "/", mustWork = FALSE)
dir.create(out, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(SeuratObject)
  library(Matrix)
  library(edgeR)
  library(openxlsx)
})

set.seed(20261028)
writeLines(capture.output(sessionInfo()), file.path(out, "loo_sensitivity_sessionInfo.txt"))

source_data <- file.path(repo, "source_data")
locked_programme <- read.csv(
  file.path(source_data, "Figure3B_locked_signature_effects.csv"),
  stringsAsFactors = FALSE
)$gene

excluded_genes <- c(
  "CD44", "TREM2", "APOE", "C1QA", "C1QB", "C1QC", "GPNMB", "SPP1", "LPL",
  "LST1", "TYROBP", "FCER1G", "CTSS", "AIF1", "LYZ", "MSR1"
)

discovery <- readRDS(file.path(cache, "GSE135337", "GSE135337_v4_final_myeloid_state.rds"))
discovery_metadata <- discovery@meta.data
discovery_keep <- discovery_metadata$tissue == "Tumor" &
  discovery_metadata$discovery_state %in% c("State", "Other")
discovery_metadata <- discovery_metadata[discovery_keep, , drop = FALSE]
discovery_metadata$group <- ifelse(discovery_metadata$discovery_state == "State", "Macrophage", "Other")
discovery_counts <- LayerData(discovery[["RNA"]], layer = "counts")[,
  rownames(discovery_metadata), drop = FALSE
]

sample_counts <- as.data.frame(
  table(discovery_metadata$patient_id, discovery_metadata$group),
  stringsAsFactors = FALSE
)
names(sample_counts) <- c("patient_id", "group", "cell_count")
sample_counts <- reshape(
  sample_counts,
  idvar = "patient_id",
  timevar = "group",
  direction = "wide"
)
eligible_patients <- sample_counts$patient_id[
  sample_counts$cell_count.Macrophage >= 5 & sample_counts$cell_count.Other >= 5
]
if (length(eligible_patients) != 5L) {
  stop("Expected five eligible discovery patients, found ", length(eligible_patients))
}

derive_programme <- function(patient_ids) {
  metadata <- discovery_metadata[discovery_metadata$patient_id %in% patient_ids, , drop = FALSE]
  metadata$sample <- paste(metadata$patient_id, metadata$group, sep = "__")
  sample_ids <- unique(metadata$sample)
  incidence <- Matrix::sparse.model.matrix(~ 0 + factor(metadata$sample, levels = sample_ids))
  colnames(incidence) <- sample_ids
  pseudobulk_counts <- as.matrix(discovery_counts[, rownames(metadata), drop = FALSE] %*% incidence)

  sample_info <- unique(metadata[, c("sample", "patient_id", "group")])
  sample_info <- sample_info[match(colnames(pseudobulk_counts), sample_info$sample), , drop = FALSE]
  sample_info$patient_id <- factor(sample_info$patient_id)
  sample_info$group <- relevel(factor(sample_info$group), ref = "Other")
  design <- model.matrix(~ patient_id + group, data = sample_info)

  y <- DGEList(counts = pseudobulk_counts)
  y <- y[filterByExpr(y, design = design), , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  y <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)
  test <- glmQLFTest(fit, coef = "groupMacrophage")
  results <- topTags(test, n = Inf, sort.by = "none")$table
  results$gene <- rownames(results)

  mitochondrial_or_ribosomal <- grepl(
    "^(MT-|RPL|RPS|MRPL|MRPS)", results$gene, ignore.case = TRUE
  )
  eligible <- results$FDR < 0.05 & results$logFC > 0.5 &
    !results$gene %in% excluded_genes & !mitochondrial_or_ribosomal
  candidates <- results[eligible, , drop = FALSE]
  candidates <- candidates[order(
    candidates$FDR,
    -candidates$logFC,
    candidates$gene,
    method = "radix"
  ), , drop = FALSE]

  head(candidates$gene, 30L)
}

full_programme <- derive_programme(eligible_patients)
if (!setequal(full_programme, locked_programme)) {
  stop("Re-derived full-cohort programme does not match the manuscript's locked gene set")
}

loo_programmes <- lapply(eligible_patients, function(patient) {
  derive_programme(setdiff(eligible_patients, patient))
})
names(loo_programmes) <- eligible_patients

replication <- readRDS(file.path(cache, "GSE222315", "GSE222315_v4_final_validated_myeloid_state.rds"))
replication_metadata <- replication@meta.data
replication_cells <- rownames(replication_metadata)[
  replication_metadata$tissue == "Tumor" &
    replication_metadata$validated_state %in% c("State", "Other")
]
replication_metadata <- replication_metadata[replication_cells, , drop = FALSE]
replication_metadata$group <- ifelse(replication_metadata$validated_state == "State", "Macrophage", "Other")
replication_data <- LayerData(replication[["RNA"]], layer = "data")

patient_differences <- function(genes) {
  available_genes <- intersect(genes, rownames(replication_data))
  if (length(available_genes) < 20L) {
    stop("Fewer than 20 genes from a candidate programme are available in the replication cohort")
  }
  cell_scores <- Matrix::colMeans(
    replication_data[available_genes, replication_cells, drop = FALSE]
  )
  patient_summary <- data.frame(
    patient_id = as.character(replication_metadata$patient_id),
    group = replication_metadata$group,
    score = unname(cell_scores[rownames(replication_metadata)]),
    stringsAsFactors = FALSE
  )
  medians <- aggregate(score ~ patient_id + group, patient_summary, median)
  wide <- reshape(medians, idvar = "patient_id", timevar = "group", direction = "wide")
  wide$difference <- wide$score.Macrophage - wide$score.Other
  wide[order(wide$patient_id), c("patient_id", "difference"), drop = FALSE]
}

programme_sets <- c(list(Locked_full_discovery = locked_programme), loo_programmes)
patient_rows <- list()
summary_rows <- list()

for (set_name in names(programme_sets)) {
  genes <- programme_sets[[set_name]]
  differences <- patient_differences(genes)
  values <- differences$difference
  sorted_values <- sort(values)
  exact_ci <- c(NA_real_, NA_real_)
  exact_coverage <- NA_real_
  if (length(values) == 9L) {
    exact_ci <- c(sorted_values[2L], sorted_values[8L])
    exact_coverage <- 0.9609375
  }
  paired_test <- wilcox.test(values, mu = 0, exact = FALSE, correct = TRUE)
  summary_rows[[set_name]] <- data.frame(
    programme = set_name,
    excluded_discovery_patient = if (set_name == "Locked_full_discovery") "None" else sub("^P", "", set_name),
    n_genes_selected = length(genes),
    n_genes_available_in_replication = length(intersect(genes, rownames(replication_data))),
    overlap_with_locked_programme = if (set_name == "Locked_full_discovery") length(genes) else length(intersect(genes, locked_programme)),
    jaccard_with_locked_programme = if (set_name == "Locked_full_discovery") 1 else
      length(intersect(genes, locked_programme)) / length(union(genes, locked_programme)),
    replication_patients_with_positive_difference = sum(values > 0),
    replication_patients = length(values),
    median_paired_difference = median(values),
    exact_distribution_free_CI_lower = exact_ci[1L],
    exact_distribution_free_CI_upper = exact_ci[2L],
    exact_CI_coverage = exact_coverage,
    paired_wilcoxon_P = paired_test$p.value,
    stringsAsFactors = FALSE
  )
  patient_rows[[set_name]] <- data.frame(
    programme = set_name,
    patient_id = differences$patient_id,
    macrophage_minus_other_myeloid_score = values,
    stringsAsFactors = FALSE
  )
}

summary_table <- do.call(rbind, summary_rows)
patient_table <- do.call(rbind, patient_rows)
membership_table <- do.call(rbind, lapply(names(programme_sets), function(set_name) {
  data.frame(programme = set_name, gene = programme_sets[[set_name]], stringsAsFactors = FALSE)
}))

workbook <- createWorkbook()
addWorksheet(workbook, "Sensitivity_summary")
writeData(workbook, "Sensitivity_summary", summary_table)
addWorksheet(workbook, "Patient_differences")
writeData(workbook, "Patient_differences", patient_table)
addWorksheet(workbook, "Gene_membership")
writeData(workbook, "Gene_membership", membership_table)
addWorksheet(workbook, "Notes")
writeData(workbook, "Notes", data.frame(
  item = c("Purpose", "Discovery derivation", "Replication scoring", "Inference", "Confidence interval", "Multiplicity", "Reconstruction boundary"),
  description = c(
    "Post hoc sensitivity analysis of the 30-gene programme to omission of one eligible discovery patient at a time.",
    "For each of the five omissions, the remaining four eligible patients were used to rerun the patient-blocked edgeR comparison. The original FDR, log2 fold-change, exclusion, and top-30 rules were retained.",
    "Each alternative gene list was applied without reselection to the same GSE222315 object. Per-cell scores were mean log-normalized expression across available genes, including zeros, followed by patient-level median comparisons.",
    "Patients are the inferential units. Leave-one-out lists overlap and are not independent validation cohorts. The analysis assesses selection sensitivity only.",
    "The interval for the median paired difference uses the second and eighth order statistics among nine patients. Its exact distribution-free coverage is 96.09375%.",
    "Paired Wilcoxon P values across the five alternative lists are nominal and are not adjusted across these exploratory derivations.",
    "The analysis uses retained final Seurat objects. It does not reconstruct the unavailable historical end-to-end workflow or missing intermediate analysis records."
  ),
  stringsAsFactors = FALSE
))
for (sheet in names(workbook)) {
  freezePane(workbook, sheet, firstRow = TRUE)
  setColWidths(workbook, sheet, cols = seq_len(ncol(readWorkbook(workbook, sheet))), widths = "auto")
}
saveWorkbook(workbook, file.path(out, "Supplementary_Table_S10.xlsx"), overwrite = TRUE)
write.csv(summary_table, file.path(out, "loo_sensitivity_summary.csv"), row.names = FALSE)

cat("Five leave-one-patient-out derivations completed.\n")
print(summary_table)
cat("\nR and package versions are recorded in loo_sensitivity_sessionInfo.txt.\n")
