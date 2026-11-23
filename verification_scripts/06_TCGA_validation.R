source(file.path(dirname(sub("^--file=", "", commandArgs(trailingOnly = FALSE)[grepl("^--file=", commandArgs(trailingOnly = FALSE))])), "_helpers.R"))

heldout <- read_source("Figure5A_TCGA_heldout_correlations.csv")
cox <- read_source("FigureS4_TCGA_exploratory_cox.csv")
assert_true(all(heldout$n == 407L), "TCGA held-out correlation table should use 407 tumours")
raw_cd44 <- heldout$rho[heldout$exposure_short == "Raw programme" & heldout$outcome == "CD44"]
adj_cd44 <- heldout$rho[heldout$exposure_short == "Myeloid-adjusted" & heldout$outcome == "CD44"]
assert_true(length(raw_cd44) == 1L && raw_cd44 > 0, "Raw programme-CD44 direction is inconsistent")
assert_true(length(adj_cd44) == 1L && adj_cd44 < 0, "Adjusted programme-CD44 direction is inconsistent")
programme_terms <- cox[grepl("discovery_signature_score", cox$term), ]
assert_true(all(programme_terms$p_value > 0.05), "Programme survival result is unexpectedly significant")
print(heldout, row.names = FALSE)
