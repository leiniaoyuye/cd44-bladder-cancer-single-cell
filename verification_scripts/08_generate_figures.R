source(file.path(dirname(sub("^--file=", "", commandArgs(trailingOnly = FALSE)[grepl("^--file=", commandArgs(trailingOnly = FALSE))])), "_helpers.R"))

# Reconstructs compact audit plots from exported Source Data. This file does not
# claim pixel-for-pixel identity with the manuscript figures.
results_dir <- file.path(repo_root(), "results")
dir.create(results_dir, showWarnings = FALSE)
pdf(file.path(results_dir, "reconstructed_source_data_audit.pdf"), width = 10, height = 7)

pairs <- read_source("Figure4B_GSE222315_patient_paired_signature.csv")
wide <- reshape(pairs, idvar = "patient_id", timevar = "state", direction = "wide")
matplot(t(as.matrix(wide[c("signature_score.Other myeloid", "signature_score.Macrophage")])), type = "l", lty = 1, col = "grey60", xaxt = "n", xlab = "", ylab = "Programme score", main = "GSE222315 patient-paired replication")
axis(1, at = 1:2, labels = c("Other myeloid", "Macrophage"))

effects <- read_source("FigureS5_locked_signature_cross_cohort_effects.csv")
plot(effects$discovery_logFC, effects$replication_logFC, pch = 19, col = ifelse(effects$replication_FDR < 0.05, "#D55E00", "#0072B2"), xlab = "GSE135337 log2 fold change", ylab = "GSE222315 log2 fold change", main = "Locked programme gene effects")
abline(h = 0, v = 0, col = "grey70", lty = 2)

dev.off()
