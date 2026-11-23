source(file.path(dirname(sub("^--file=", "", commandArgs(trailingOnly = FALSE)[grepl("^--file=", commandArgs(trailingOnly = FALSE))])), "_helpers.R"))

gse135 <- read_source("Figure2A_GSE135337_UMAP.csv")
gse222 <- read_source("Figure4A_GSE222315_UMAP.csv")
assert_true(nrow(gse135) == 652L, "GSE135337 myeloid UMAP row count differs from 652")
assert_true(nrow(gse222) == 6022L, "GSE222315 myeloid UMAP row count differs from 6022")
assert_true(sum(gse135$state == "Macrophage") == 293L, "GSE135337 macrophage count differs from 293")
assert_true(sum(gse222$state == "Macrophage") == 3301L, "GSE222315 macrophage count differs from 3301")
print(rbind(
  data.frame(cohort = "GSE135337", myeloid = nrow(gse135), macrophage = sum(gse135$state == "Macrophage")),
  data.frame(cohort = "GSE222315", myeloid = nrow(gse222), macrophage = sum(gse222$state == "Macrophage"))
), row.names = FALSE)
