source(file.path(dirname(sub("^--file=", "", commandArgs(trailingOnly = FALSE)[grepl("^--file=", commandArgs(trailingOnly = FALSE))])), "_helpers.R"))
patient <- read_source("FigureS7A_patient_lineage_CD44_summary.csv")
reported <- read_source("FigureS7C_macrophage_vs_lineage_CD44_tests.csv")
stopifnot("tissue" %in% names(patient))
patient <- patient[patient$tissue == "Tumor", ]
checks <- reported
for (i in seq_len(nrow(reported))) {
 r <- reported[i, ]
 sub <- patient[patient$dataset==r$dataset & patient$lineage %in% c("Macrophage",r$comparison) & patient$n_cells>=5, ]
 wide <- reshape(sub[c("patient_id","lineage",r$outcome)],idvar="patient_id",timevar="lineage",direction="wide")
 a <- wide[[paste0(r$outcome,".Macrophage")]]; b <- wide[[paste0(r$outcome,".",r$comparison)]]
 keep <- is.finite(a) & is.finite(b);a <- a[keep];b <- b[keep]
 checks$n_patients[i] <- length(a)
 checks$median_macrophage_minus_comparator[i] <- if(length(a)) median(a-b) else NA_real_
 checks$p[i] <- if(length(a)<2) NA_real_ else if(all(a==b)) 1 else suppressWarnings(wilcox.test(a,b,paired=TRUE,exact=FALSE,correct=TRUE)$p.value)
}
for(ds in unique(checks$dataset)) for(o in unique(checks$outcome)) {
 ix <- which(checks$dataset==ds & checks$outcome==o & is.finite(checks$p))
 checks$BH_FDR_full_lineage_family[ix] <- p.adjust(checks$p[ix],method="BH")
}
for(col in c("n_patients","median_macrophage_minus_comparator","p","BH_FDR_full_lineage_family")) {
 stopifnot(isTRUE(all.equal(checks[[col]],reported[[col]],tolerance=1e-10,check.attributes=FALSE)))
}
cat("Verified",nrow(checks),"tumour-only lineage tests, paired eligibility and BH-FDR in R.")
