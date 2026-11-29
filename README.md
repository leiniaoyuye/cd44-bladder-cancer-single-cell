# CD44 distribution and macrophage programmes in bladder cancer

Code and figure source data for *Cross-cohort replication of a bladder-cancer macrophage programme and CD44 distribution across tumour compartments*.

## Current release\n\nThe current reproducibility snapshot is tagged v1.0.5. It includes the revised Supplementary Table S7 multiplicity note and the post hoc leave-one-patient-out sensitivity analysis in Supplementary Table S10.\n\n## Data sources

- Discovery single-cell cohort: [GSE135337](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE135337)
- Independent single-cell replication cohort: [GSE222315](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE222315)
- Auxiliary single-nucleus cohort: [GSE169379](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE169379)
- Bulk TCGA-BLCA legacy HiSeqV2 expression and clinical data: [UCSC Xena](https://xenabrowser.net/datapages/?cohort=TCGA%20BLCA)

The derived figure inputs include coded cohort and sample summaries and coordinates for the published UMAP panels. Obtain the original expression and clinical data from the source archives. The Seurat objects used for the audit are held in the study archive.

## Files

| Path | Contents |
| --- | --- |
| `source_data/` | CSV inputs for the main and supplementary figures |
| `MANIFEST.csv` | SHA-256 hashes and dimensions for the source-data CSVs |
| `verification_scripts/` | Checks of exported tables and selected reconstruction scripts |
| `config/` | Cohort identifiers and recorded workflow settings |
| `retained_objects.tsv` | Expected filenames and roles for the two local Seurat objects used in the reconstruction |
| `results/` | Table verification results and selected object-level reconstruction outputs |
| `figures/` | Submission figures in PDF and 600 dpi TIFF |
| `supplementary_tables/` | Supplementary Tables S1–S10 |

## Verify the results and regenerate the figures

From the repository root, install the Python requirements and run the table checks:

```sh
python -m pip install -r requirements.txt
python verification_scripts/run_source_data_audit.py
python verification_scripts/10_cross_compartment_correlations.py
Rscript verification_scripts/07_CD44_lineage_analysis.R
```

The Python checks write their verification reports to `results/`. The lineage analysis uses tumour-only records. The adjacent tissue from the discovery patient with both tissue types remains a separate record in the source data. The tests adjust for multiple comparisons within the families specified in the manuscript and supplementary tables.

Install the R packages `ggplot2`, `dplyr`, `tidyr`, `patchwork`, `ggrepel`, `readr`, `scales`, `svglite` and `ragg`, and make Arial available to the plotting devices. The manuscript used R 4.5.1.

```sh
Rscript submission_figures_R.R source_data figures_rebuilt
Rscript discover_oncology_figures.R . figures_rebuilt
```

These commands write PDF, SVG, 600 dpi TIFF and PNG previews. The first script generates Figures 1 and 5 and Figure S7. The second generates Figures 2–4 and 6 and Figures S1–S6. Figure 6 uses source files with the historical `Figure5` prefix. Repelled labels and jittered positions can vary slightly on redraw. On Windows, use an ASCII path for raster output if the R graphics device has difficulty with the output path.

## Reconstruction scope

For the GSE135337 quality-control audit, extract the eight compressed gene-expression tables into a local directory, set `CD44_RAW_GSE135337` to that directory and run `Rscript verification_scripts/09_reconstruct_GSE135337_QC.R` from the repository root. This requires the R packages `data.table` and `R.utils`. On Windows, use an ASCII input and temporary directory if R cannot read a path containing non-ASCII characters.

A post hoc leave-one-patient-out sensitivity analysis re-derives the discovery programme after omitting each of the five eligible discovery patients in turn, then applies each alternative 30-gene list without reselection to GSE222315. It writes patient-level differences, gene memberships and an R session record. The five alternative gene lists are correlated sensitivity analyses, not five independent validation cohorts.

Run the R analysis with the retained-cache directory and write its intermediate tables to a local output folder. Then export the workbook from those CSV files.

    Rscript verification_scripts/14_leave_one_patient_out_stability.R /path/to/retained-cache . results/loo_sensitivity_rebuilt
    python verification_scripts/15_export_supplementary_table_s10.py results/loo_sensitivity_rebuilt

The full locked programme is re-derived before sensitivity runs and must match the exported gene membership. The R analysis requires SeuratObject, Matrix and edgeR. The workbook export uses openpyxl from requirements.txt.

The saved object-level audit uses the retained final Seurat objects in the `GSE135337/` and `GSE222315/` subdirectories of the study cache. It checks the core patient-blocked pseudobulk analyses, internal-axis scores and the three locked-programme enrichment tests. The output snapshot, log and R session information are in `results/object_level_reconstruction_20261028/`. To rerun that audit when the two retained objects are available, install `SeuratObject`, `Matrix`, `edgeR`, `fgsea` and `msigdbr`, then supply the cache and output directories:

```sh
Rscript verification_scripts/13_reconstruct_core_object_level.R /path/to/retained-cache . reconstruction_rebuilt
```

The archived results distinguish historical exports from audit reconstructions. The full historical workflow, individual doublet assignments and complete historical Hallmark enrichment archive were unavailable.
