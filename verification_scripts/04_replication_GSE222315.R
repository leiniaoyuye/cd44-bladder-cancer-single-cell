source(file.path(dirname(sub("^--file=", "", commandArgs(trailingOnly = FALSE)[grepl("^--file=", commandArgs(trailingOnly = FALSE))])), "_helpers.R"))

pairs <- read_source("Figure4B_GSE222315_patient_paired_signature.csv")
check <- paired_wilcox(pairs, "patient_id", "state", "signature_score", "Macrophage", "Other myeloid")
assert_true(check$n == 9L, "Replication paired test should include nine patients")
assert_true(check$median_delta > 0, "Replication median paired difference is not positive")
assert_true(abs(check$p_value - 0.0092) < 0.002, "Replication paired P value does not reproduce the reported result")

effects <- read_source("FigureS5_locked_signature_cross_cohort_effects.csv")
assert_true(nrow(effects) == 30L, "Cross-cohort locked-gene table should contain 30 rows")
print(check)
