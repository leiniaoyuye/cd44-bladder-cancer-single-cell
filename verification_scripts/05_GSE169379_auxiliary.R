source(file.path(dirname(sub("^--file=", "", commandArgs(trailingOnly = FALSE)[grepl("^--file=", commandArgs(trailingOnly = FALSE))])), "_helpers.R"))

pairs <- read_source("FigureS3_GSE169379_author_subtype_pairs.csv")
assert_true(length(unique(pairs$patient_id)) == 7L, "GSE169379 paired analysis should include seven patients")

metrics <- c("median_signature_score", "pct_CD44_positive", "pct_TREM2_positive", "median_APOE_C1Q_lognorm")
out <- lapply(metrics, function(metric) {
  paired_wilcox(pairs, "patient_id", "subtype", metric, "Inflam_Macrophage", "MHCII_Macrophage")
})
pvals <- vapply(out, function(x) x$p_value, numeric(1))
result <- data.frame(metric = metrics, p_value = pvals, p_adj_BH = p.adjust(pvals, method = "BH"))
print(result, row.names = FALSE)
