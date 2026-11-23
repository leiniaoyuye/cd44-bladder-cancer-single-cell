args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Usage: 13_reconstruct_core_object_level.R <retained-cache-dir> <repo-root> <output-dir>")
cache <- gsub("\\\\", "/", args[[1]])
repo <- gsub("\\\\", "/", args[[2]])
out <- gsub("\\\\", "/", args[[3]])
dir.create(out, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages(library(SeuratObject))
suppressPackageStartupMessages(library(Matrix))
suppressPackageStartupMessages(library(edgeR))
suppressPackageStartupMessages(library(fgsea))
suppressPackageStartupMessages(library(msigdbr))
source(file.path(repo, "verification_scripts", "_helpers.R"))
Sys.setenv(CD44_REPO_ROOT = repo)
log <- file.path(out, "core_reconstruction_log.txt")
sink(log, split = TRUE)
on.exit(sink(), add = TRUE)
cat("Reconstruction timestamp:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n")
cat("R version:", as.character(getRversion()), "\n")
cat("edgeR:", as.character(packageVersion("edgeR")),
    "fgsea:", as.character(packageVersion("fgsea")),
    "SeuratObject:", as.character(packageVersion("SeuratObject")),
    "Matrix:", as.character(packageVersion("Matrix")),
    "limma:", as.character(packageVersion("limma")), "\n")
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))

axis_genes <- c("TREM2", "APOE", "C1QA", "C1QB", "C1QC", "GPNMB", "SPP1", "LPL")
program <- read_source("Figure3B_locked_signature_effects.csv")$gene
# The manuscript's macrophage annotation panel includes MSR1, and the Methods
# state that annotation-panel genes were excluded from the locked programme.
# The original standalone exclusion vector was not retained; this explicit
# recovered marker is needed to reproduce the 30-gene boundary exactly.
excluded_explicit <- c("CD44", "TREM2", "APOE", "C1QA", "C1QB", "C1QC", "GPNMB", "SPP1", "LPL",
                       "LST1", "TYROBP", "FCER1G", "CTSS", "AIF1", "LYZ", "MSR1")

load_obj <- function(cohort, name) readRDS(file.path(cache, cohort, name))
raw_counts <- function(obj) LayerData(obj[["RNA"]], layer = "counts")
norm_data <- function(obj) LayerData(obj[["RNA"]], layer = "data")

make_pseudobulk <- function(obj, state_col, group_map, min_cells, cohort, tissue_only = TRUE) {
  meta <- obj@meta.data
  state <- as.character(meta[[state_col]])
  group <- unname(group_map[state])
  keep <- !is.na(group)
  if (tissue_only && "tissue" %in% colnames(meta)) keep <- keep & meta$tissue == "Tumor"
  ids <- rownames(meta)[keep]
  md <- data.frame(cell = ids, patient = as.character(meta[ids, "patient_id"]), group = group[keep], stringsAsFactors = FALSE)
  counts <- raw_counts(obj)[, ids, drop = FALSE]
  md$sample <- paste(md$patient, md$group, sep = "__")
  cell_n <- aggregate(cell ~ patient + group + sample, md, length)
  wide_n <- reshape(cell_n[, c("patient", "group", "cell")], idvar = "patient", timevar = "group", direction = "wide")
  eligible <- wide_n$patient[apply(wide_n[, -1, drop = FALSE] >= min_cells, 1, all)]
  md <- md[md$patient %in% eligible, , drop = FALSE]
  counts <- counts[, md$cell, drop = FALSE]
  samples <- unique(md$sample)
  incidence <- Matrix::sparse.model.matrix(~ 0 + factor(md$sample, levels = samples))
  colnames(incidence) <- samples
  pb <- counts %*% incidence
  pb <- as.matrix(pb)
  sample_info <- unique(md[, c("sample", "patient", "group")])
  sample_info <- sample_info[match(colnames(pb), sample_info$sample), , drop = FALSE]
  sample_info$group <- factor(sample_info$group, levels = c("Other myeloid", "Macrophage", "Axis-low", "Axis-high"))
  sample_info$patient <- factor(sample_info$patient)
  cat("\n", cohort, "pseudobulk groups (threshold=", min_cells, ")\n", sep = "")
  print(cell_n)
  cat("Eligible patients:", paste(eligible, collapse = ", "), "\n")
  list(counts = pb, info = sample_info, cells = md)
}

fit_edger <- function(pb, group_ref, group_case, label) {
  sel <- pb$info$group %in% c(group_ref, group_case)
  y <- DGEList(counts = pb$counts[, sel, drop = FALSE])
  info <- droplevels(pb$info[sel, , drop = FALSE])
  info$group <- relevel(factor(info$group), ref = group_ref)
  design <- model.matrix(~ patient + group, data = info)
  keep <- filterByExpr(y, design = design)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  y <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)
  coef_name <- paste0("group", group_case)
  if (!coef_name %in% colnames(design)) stop("Missing coefficient ", coef_name, " in ", label)
  test <- glmQLFTest(fit, coef = which(colnames(design) == coef_name))
  tab <- topTags(test, n = Inf, sort.by = "none")$table
  tab$gene <- rownames(tab)
  tab <- tab[, c("gene", setdiff(colnames(tab), "gene")), drop = FALSE]
  cat("\n", label, "eligible samples:", nrow(info), " retained genes:", nrow(tab), "\n", sep = "")
  print(table(info$group, info$patient))
  write.csv(tab, file.path(out, paste0(label, "_edgeR_recomputed.csv")), row.names = FALSE)
  list(table = tab, fit = fit, y = y, design = design, sample_info = info)
}

run_fgsea <- function(tab, gene_set, label, min_size = 1L) {
  set.seed(20261028)
  stats <- tab$logFC
  names(stats) <- tab$gene
  stats <- stats[is.finite(stats)]
  stats <- sort(stats, decreasing = TRUE)
  res <- fgseaMultilevel(pathways = list(Locked_programme = intersect(gene_set, names(stats))),
                         stats = stats, minSize = min_size, maxSize = length(gene_set),
                         eps = 0, scoreType = "std", nproc = 1L)
  res$leadingEdge <- vapply(res$leadingEdge, paste, collapse = ";", FUN.VALUE = character(1))
  write.csv(as.data.frame(res), file.path(out, paste0(label, "_fgsea_locked_programme.csv")), row.names = FALSE)
  print(res)
  invisible(res)
}

# Discovery: paired tumour-only pseudobulk, macrophage compartment vs other myeloid.
disc <- load_obj("GSE135337", "GSE135337_v4_final_myeloid_state.rds")
cat("Discovery dimensions:", paste(dim(disc), collapse = "x"), "\n")
cat("Discovery annotation:", paste(names(disc@meta.data), collapse = " | "), "\n")
pb_disc <- make_pseudobulk(disc, "discovery_state",
                           c("Other" = "Other myeloid", "State" = "Macrophage"),
                           5L, "GSE135337")
disc_fit <- fit_edger(pb_disc, "Other myeloid", "Macrophage", "GSE135337_discovery")

old_disc <- read_source("Figure3A_GSE135337_pseudobulk_edgeR.csv")
joined_disc <- merge(disc_fit$table, old_disc, by = "gene", suffixes = c("_new", "_source"))
for (nm in c("logFC", "logCPM", "F", "PValue", "FDR")) {
  d <- abs(joined_disc[[paste0(nm, "_new")]] - joined_disc[[paste0(nm, "_source")]])
  cat("Discovery max abs diff", nm, "=", max(d, na.rm = TRUE), "\n")
}
cat("Discovery table row counts recomputed/source:", nrow(disc_fit$table), nrow(old_disc), "\n")

# Independent programme selection from recovered DE and explicit method exclusions.
de <- disc_fit$table
de$mt_or_ribo <- grepl("^(MT-|RPL|RPS|MRPL|MRPS)", de$gene, ignore.case = TRUE)
de$eligible_known <- de$FDR < 0.05 & de$logFC > 0.5 & !de$gene %in% excluded_explicit & !de$mt_or_ribo
candidate <- de[de$eligible_known, , drop = FALSE]
candidate <- candidate[order(candidate$FDR, -candidate$logFC, candidate$gene, method = "radix"), ]
candidate$rank_after_known_exclusions <- seq_len(nrow(candidate))
write.csv(candidate, file.path(out, "GSE135337_programme_candidates_known_exclusions_only.csv"), row.names = FALSE)
candidate30 <- head(candidate$gene, 30L)
cat("Top 30 after only documented broad exclusions:", paste(candidate30, collapse = ", "), "\n")
cat("Matches locked exported membership (set equality):", setequal(candidate30, program), "\n")
cat("Matched programme members:", length(intersect(candidate30, program)), "/30\n")
cat("First differences (candidate/source):\n")
print(list(candidate_only = setdiff(candidate30, program), source_only = setdiff(program, candidate30)))
assert_true(setequal(candidate30, program), "Independent top-30 selection still differs from the locked programme")

# Replication: paired patient pseudobulk using all tumour macrophage and other-myeloid cells.
rep <- load_obj("GSE222315", "GSE222315_v4_final_validated_myeloid_state.rds")
cat("\nReplication dimensions:", paste(dim(rep), collapse = "x"), "\n")
pb_rep <- make_pseudobulk(rep, "validated_state",
                          c("Other" = "Other myeloid", "State" = "Macrophage"),
                          20L, "GSE222315")
rep_fit <- fit_edger(pb_rep, "Other myeloid", "Macrophage", "GSE222315_replication")
prog_present <- intersect(program, rep_fit$table$gene)
rep_prog <- rep_fit$table[match(prog_present, rep_fit$table$gene), , drop = FALSE]
rep_prog$locked_gene <- prog_present
write.csv(rep_prog, file.path(out, "GSE222315_locked_programme_gene_effects_recomputed.csv"), row.names = FALSE)
old_gene_effects <- read_source("FigureS5_locked_signature_cross_cohort_effects.csv")
new_gene_effects <- merge(read_source("Figure3B_locked_signature_effects.csv")[, c("gene", "logFC")],
                          rep_fit$table[, c("gene", "logFC", "FDR")], by = "gene", suffixes = c("_discovery_source", "_replication_new"))
new_gene_effects <- new_gene_effects[new_gene_effects$gene %in% program, ]
compare_gene <- merge(new_gene_effects, old_gene_effects, by = "gene", suffixes = c("_new", "_source"))
cat("Replication locked genes matched:", nrow(compare_gene), "/30; available in counts:", length(prog_present), "/30\n")
for(nm in c("logFC", "FDR")) {
  new_col <- if (nm == "logFC") "logFC_replication_new" else "FDR"
  source_col <- if (nm == "logFC") "replication_logFC" else "replication_FDR"
  a <- compare_gene[[new_col]]
  b <- compare_gene[[source_col]]
  cat("Replication locked max abs diff", nm, "=", max(abs(a-b), na.rm=TRUE), "\n")
}
fg_rep <- run_fgsea(rep_fit$table, program, "GSE222315_replication", min_size = 15L)

# Compare mean-expression and stored-score variants for the replication internal-axis source.
rep_meta <- rep@meta.data
rep_data <- norm_data(rep)
mac_cells <- rownames(rep_meta)[rep_meta$tissue == "Tumor" & rep_meta$validated_state == "State"]
stored_cell_score <- rep_meta[mac_cells, "discovery_signature_score"]
names(stored_cell_score) <- mac_cells
score_from_mean <- Matrix::colMeans(rep_data[intersect(program, rownames(rep_data)), mac_cells, drop = FALSE])
cat("Replicate per-cell mean-expression score max difference vs stored:", max(abs(score_from_mean - stored_cell_score[names(score_from_mean)]), na.rm = TRUE), "\n")

# Internal axis: reconstruct patient-specific z-score and top-quartile groups.
internal_axis <- function(obj, dataset, state_col, eligible_min, id_order = TRUE) {
  meta <- obj@meta.data
  mat <- norm_data(obj)
  cells <- rownames(meta)[meta$tissue == "Tumor" & meta[[state_col]] == "State"]
  md <- meta[cells, , drop = FALSE]
  mat_axis <- as.matrix(mat[axis_genes, cells, drop = FALSE])
  score_prog <- setNames(rep(NA_real_, length(cells)), cells)
  axis_score <- setNames(rep(NA_real_, length(cells)), cells)
  axis_group <- setNames(rep(NA_character_, length(cells)), cells)
  for (pt in unique(md$patient_id)) {
    cc <- rownames(md)[md$patient_id == pt]
    z <- t(scale(t(mat_axis[, cc, drop = FALSE])))
    z[!is.finite(z)] <- 0
    s <- colMeans(z)
    prog_mat <- as.matrix(mat[intersect(program, rownames(mat)), cc, drop = FALSE])
    prog_z <- t(scale(t(prog_mat)))
    prog_z[!is.finite(prog_z)] <- 0
    score_prog[cc] <- colMeans(prog_z)
    axis_score[cc] <- s
    ord <- if (id_order) order(-s, cc, method = "radix") else order(-s, seq_along(s), method = "radix")
    nh <- ceiling(0.25 * length(cc))
    axis_group[cc[ord[seq_len(nh)]]] <- "Axis-high"
    axis_group[cc[setdiff(seq_along(cc), ord[seq_len(nh)])]] <- "Axis-low"
  }
  md$axis_group <- axis_group[rownames(md)]
  md$programme_score <- score_prog[rownames(md)]
  md$axis_score <- axis_score[rownames(md)]
  sizes <- as.data.frame(table(md$patient_id, md$axis_group), stringsAsFactors = FALSE)
  names(sizes) <- c("patient_id", "axis_group", "n")
  eligible <- names(which(tapply(md$axis_group == "Axis-high", md$patient_id, sum) >= eligible_min &
                          tapply(md$axis_group == "Axis-low", md$patient_id, sum) >= eligible_min))
  md <- md[md$patient_id %in% eligible, , drop = FALSE]
  cat("\n", dataset, "internal-axis patients eligible:", paste(eligible, collapse=", "), "\n", sep="")
  print(aggregate(programme_score ~ patient_id + axis_group, md, median))
  print(table(md$patient_id, md$axis_group))
  list(md = md, eligible = eligible)
}

int_disc <- internal_axis(disc, "GSE135337", "discovery_state", 5L)
int_rep <- internal_axis(rep, "GSE222315", "validated_state", 5L)
internal_recalc <- rbind(
  transform(aggregate(programme_score ~ patient_id + axis_group, int_disc$md, median), cohort = "GSE135337"),
  transform(aggregate(programme_score ~ patient_id + axis_group, int_rep$md, median), cohort = "GSE222315")
)
internal_source <- read_source("FigureS6A_internal_programme_patient_pairs.csv")
internal_score_check <- merge(
  internal_recalc,
  internal_source[, c("cohort", "patient_id", "axis_group", "programme_score")],
  by = c("cohort", "patient_id", "axis_group"), suffixes = c("_recomputed", "_source")
)
score_diff <- max(abs(internal_score_check$programme_score_recomputed - internal_score_check$programme_score_source))
cat("Internal-axis patient score rows matched:", nrow(internal_score_check), "/", nrow(internal_source),
    " max abs difference=", format(score_diff, scientific = TRUE), "\n", sep = "")
assert_true(nrow(internal_score_check) == nrow(internal_source), "Internal-axis patient/group table coverage differs")
assert_true(score_diff < 1e-12, "Internal-axis patient programme scores do not reproduce the exported source table")
write.csv(internal_score_check, file.path(out, "internal_axis_patient_scores_recomputed_and_compared.csv"), row.names = FALSE)
continuous_correlations <- function(z, obj, cohort) {
  mat <- norm_data(obj)
  rows <- lapply(unique(z$md$patient_id), function(pt) {
    ids <- rownames(z$md)[z$md$patient_id == pt]
    axis <- z$md[ids, "axis_score"]
    programme <- z$md[ids, "programme_score"]
    cd44 <- as.numeric(mat["CD44", ids])
    data.frame(cohort = cohort, patient_id = pt,
               outcome = c("Locked compartment programme", "Held-out CD44"),
               rho = c(cor(axis, programme, method = "spearman"),
                       cor(axis, cd44, method = "spearman")),
               stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}
cor_recalc <- rbind(continuous_correlations(int_disc, disc, "GSE135337"),
                    continuous_correlations(int_rep, rep, "GSE222315"))
cor_source <- read_source("FigureS6B_internal_continuous_correlations.csv")
cor_check <- merge(cor_recalc, cor_source, by = c("cohort", "patient_id", "outcome"),
                   suffixes = c("_recomputed", "_source"))
cor_diff <- max(abs(cor_check$rho_recomputed - cor_check$rho_source))
cat("Internal-axis continuous correlation rows matched:", nrow(cor_check), "/", nrow(cor_source),
    " max abs rho difference=", format(cor_diff, scientific = TRUE), "\n", sep = "")
assert_true(nrow(cor_check) == nrow(cor_source), "Internal-axis correlation table coverage differs")
assert_true(cor_diff < 1e-12, "Internal-axis continuous correlations do not reproduce the source table")
write.csv(cor_check, file.path(out, "internal_axis_continuous_correlations_recomputed_and_compared.csv"), row.names = FALSE)
threshold_sensitivity <- function(z, obj, cohort) {
  mat <- norm_data(obj)
  fractions <- c(0.20, 0.25, 1 / 3)
  rows <- list()
  for (fraction in fractions) for (pt in unique(z$md$patient_id)) {
    ids <- rownames(z$md)[z$md$patient_id == pt]
    ord <- order(-z$md[ids, "axis_score"], ids, method = "radix")
    n_high <- ceiling(fraction * length(ids))
    high <- ids[ord[seq_len(n_high)]]
    low <- setdiff(ids, high)
    if (min(length(high), length(low)) < 5L) next
    programme_high <- z$md[high, "programme_score"]
    programme_low <- z$md[low, "programme_score"]
    cd44_high <- mean(mat["CD44", high] > 0) * 100
    cd44_low <- mean(mat["CD44", low] > 0) * 100
    rows[[length(rows) + 1L]] <- data.frame(cohort = cohort, patient_id = pt,
      threshold_fraction = fraction,
      programme_high = median(programme_high), programme_low = median(programme_low),
      programme_delta = median(programme_high) - median(programme_low),
      cd44_high = cd44_high, cd44_low = cd44_low, cd44_delta = cd44_high - cd44_low,
      stringsAsFactors = FALSE)
  }
  per_patient <- do.call(rbind, rows)
  summaries <- list()
  for (fraction in fractions) {
    d <- per_patient[per_patient$threshold_fraction == fraction, , drop = FALSE]
    for (outcome in c("Locked compartment programme", "Held-out CD44")) {
      hi <- if (outcome == "Locked compartment programme") d$programme_high else d$cd44_high
      lo <- if (outcome == "Locked compartment programme") d$programme_low else d$cd44_low
      delta <- hi - lo
      test <- wilcox.test(hi, lo, paired = TRUE, exact = FALSE)
      summaries[[length(summaries) + 1L]] <- data.frame(
        cohort = cohort, threshold_fraction = fraction, outcome = outcome,
        n_patients = nrow(d), median_high = median(hi), median_low = median(lo),
        median_paired_delta = median(delta), wilcoxon_V = unname(test$statistic),
        p_value = test$p.value, stringsAsFactors = FALSE)
    }
  }
  list(per_patient = per_patient, summary = do.call(rbind, summaries))
}
sens_disc <- threshold_sensitivity(int_disc, disc, "GSE135337")
sens_rep <- threshold_sensitivity(int_rep, rep, "GSE222315")
sens <- rbind(sens_disc$summary, sens_rep$summary)
sens$p_adj_BH_across_thresholds <- ave(sens$p_value, sens$cohort, sens$outcome,
                                       FUN = function(x) p.adjust(x, method = "BH"))
sens$comparison <- ifelse(sens$outcome == "Locked compartment programme",
                          "Locked compartment-program delta", "Held-out CD44-positive fraction delta")
sens$threshold_label <- paste0("Top ", c("20%", "25%", "33%")[match(sens$threshold_fraction, c(0.20, 0.25, 1 / 3))])
sens$minus_log10_p <- -log10(sens$p_value)
sens_source <- read_source("FigureS6C_internal_threshold_sensitivity.csv")
sens_check <- merge(sens, sens_source,
  by = c("cohort", "threshold_fraction", "outcome"), suffixes = c("_recomputed", "_source"))
numeric_fields <- c("n_patients", "median_paired_delta", "wilcoxon_V", "p_value",
                    "p_adj_BH_across_thresholds")
sens_diff <- vapply(numeric_fields, function(nm) {
  max(abs(sens_check[[paste0(nm, "_recomputed")]] - sens_check[[paste0(nm, "_source")]]), na.rm = TRUE)
}, numeric(1))
cat("Internal-axis threshold sensitivity rows matched:", nrow(sens_check), "/", nrow(sens_source),
    " maximum differences:", paste(names(sens_diff), format(sens_diff, scientific = TRUE), collapse = "; "), "\n")
assert_true(nrow(sens_check) == nrow(sens_source), "Internal-axis sensitivity table coverage differs")
assert_true(all(sens_diff < 1e-10), "Internal-axis threshold sensitivity does not reproduce the source table")
write.csv(sens_check, file.path(out, "internal_axis_threshold_sensitivity_recomputed_and_compared.csv"), row.names = FALSE)
write.csv(rbind(sens_disc$per_patient, sens_rep$per_patient),
          file.path(out, "internal_axis_threshold_patient_values_recomputed.csv"), row.names = FALSE)

internal_pseudobulk <- function(z, min_cells, cohort) {
  md <- z$md
  md <- md[md$patient_id %in% z$eligible, , drop = FALSE]
  md$group <- ifelse(md$axis_group == "Axis-high", "Axis-high", "Axis-low")
  counts <- raw_counts(if (cohort == "GSE135337") disc else rep)[, rownames(md), drop = FALSE]
  md$sample <- paste(md$patient_id, md$group, sep = "__")
  counts_per <- aggregate(cell ~ patient_id + group, data.frame(cell = rownames(md), patient_id = md$patient_id, group = md$group), length)
  keeppt <- names(which(tapply(counts_per$cell, counts_per$patient_id, min) >= min_cells))
  md <- md[md$patient_id %in% keeppt, , drop = FALSE]
  counts <- counts[, rownames(md), drop = FALSE]
  sample_ids <- unique(md$sample)
  design_sum <- Matrix::sparse.model.matrix(~ 0 + factor(md$sample, levels = sample_ids))
  colnames(design_sum) <- sample_ids
  pb <- as.matrix(counts %*% design_sum)
  info <- unique(md[, c("sample", "patient_id", "group")])
  info <- info[match(colnames(pb), info$sample), , drop = FALSE]
  names(info)[names(info) == "patient_id"] <- "patient"
  names(info)[names(info) == "group"] <- "axis_group"
  info$group <- factor(info$axis_group, levels = c("Axis-low", "Axis-high"))
  info$patient <- factor(info$patient)
  y <- DGEList(counts = pb)
  design <- model.matrix(~ patient + group, data = info)
  y <- y[filterByExpr(y, design), , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  y <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)
  test <- glmQLFTest(fit, coef = which(colnames(design) == "groupAxis-high"))
  tab <- topTags(test, n = Inf, sort.by = "none")$table
  tab$gene <- rownames(tab)
  cat("\n", cohort, "internal-axis edgeR: patients=", length(keeppt), " genes=", nrow(tab), " threshold=", min_cells, "\n", sep="")
  print(table(info$group, info$patient))
  write.csv(tab, file.path(out, paste0(cohort, "_internal_axis_edgeR_min", min_cells, ".csv")), row.names = FALSE)
  list(tab = tab, keeppt = keeppt)
}

int_disc_pb <- internal_pseudobulk(int_disc, 5L, "GSE135337")
int_rep_pb <- internal_pseudobulk(int_rep, 20L, "GSE222315")
fg_disc_int <- run_fgsea(int_disc_pb$tab, program, "GSE135337_internal_axis", min_size = 15L)
fg_rep_int <- run_fgsea(int_rep_pb$tab, program, "GSE222315_internal_axis", min_size = 15L)

cat("\nRecomputed enrichment summary (fgseaMultilevel; fixed seed 20261028)\n")
summarise_fgsea <- function(x, label) data.frame(
  analysis = label, NES = x$NES[[1]], p_value = x$pval[[1]],
  adjusted_p_value = x$padj[[1]], genes_in_set = x$size[[1]],
  stringsAsFactors = FALSE
)
fg_summary <- rbind(
  summarise_fgsea(fg_rep, "GSE222315 macrophage vs other-myeloid"),
  summarise_fgsea(fg_disc_int, "GSE135337 internal axis-high vs axis-low"),
  summarise_fgsea(fg_rep_int, "GSE222315 internal axis-high vs axis-low")
)
print(fg_summary, row.names = FALSE)
write.csv(fg_summary, file.path(out, "fgsea_recomputed_summary.csv"), row.names = FALSE)
cat("Outputs:", out, "\n")
