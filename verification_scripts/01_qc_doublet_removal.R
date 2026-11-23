source(file.path(dirname(sub("^--file=", "", commandArgs(trailingOnly = FALSE)[grepl("^--file=", commandArgs(trailingOnly = FALSE))])), "_helpers.R"))

qc <- read_source("FigureS1_sample_QC.csv")
sizes <- read_source("Figure1B_cohort_sizes.csv")
required <- c("sample_id", "cohort", "cells_input", "cells_after_qc", "predicted_doublets", "cells_final")
assert_true(all(required %in% names(qc)), "QC table is missing required columns")
assert_true(all(qc$cells_final == qc$cells_after_qc - qc$predicted_doublets), "Final-cell arithmetic failed")

retained <- aggregate(cells_final ~ cohort, qc, sum)
expected <- sizes[sizes$cohort %in% c("GSE135337", "GSE222315"), c("cohort", "analysed_units")]
merged <- merge(retained, expected, by = "cohort")
assert_true(all(merged$cells_final == merged$analysed_units), "Cohort retained-cell totals do not match Figure 1")
print(merged, row.names = FALSE)
