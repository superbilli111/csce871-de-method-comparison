# =============================================================================
# 00_setup.R  --  install and load every R package the project needs
# -----------------------------------------------------------------------------
# What it does
#   1. Installs any missing CRAN and Bioconductor packages.
#   2. Loads each package once to confirm it works.
#   3. Saves sessionInfo() (R + package versions) to results/sessionInfo.txt
#      so the exact software versions are recorded with the results.
#
# Every later script assumes these packages are already installed.
#
# Run once from the project root:
#   Rscript scripts/00_setup.R
# =============================================================================

## ---- settings ---------------------------------------------------------
# CRAN packages: general data handling and plotting.
cran_packages <- c(
  "BiocManager",    # installer for Bioconductor packages
  "data.table",     # fast CSV reading/writing and table manipulation
  "dplyr",
  "tidyr",
  "ggplot2",        # all figures
  "ggrepel",        # non-overlapping text labels on PCA plots
  "matrixStats",    # fast row/column medians for the protein matrix
  "UpSetR",         # UpSet plots of overlapping significant gene sets
  "pheatmap",
  "pROC"            # 11_bench_prot.R, 12_bench_rna.R: AUC vs known truth
)

# Bioconductor packages: the differential expression (DE) methods themselves,
# annotation, and pathway analysis. The comment says which script uses each.
bioc_packages <- c(
  "GEOquery",       # 01_download.R: fetch GEO series + supplementary files
  "tximport",       # 02c_tximport.R: Salmon transcript -> gene counts
  "GenomicFeatures", # 02c_tximport.R: build tx2gene map from GTF
  "DESeq2",         # 03_rna_de.R
  "edgeR",          # 02_rna_prep.R, 03_rna_de.R
  "limma",          # 03_rna_de.R, 05_prot_de.R
  "apeglm",         # 03_rna_de.R: lfcShrink
  "org.Mm.eg.db",   # 02_rna_prep.R: Ensembl -> symbol mapping
  "AnnotationDbi",
  "MSstats",        # 05_prot_de.R
  "DEqMS",          # 05_prot_de.R
  "fgsea",          # 09_pathways.R
  "msigdbr"         # 09_pathways.R
)

results_dir <- "results"

## ---- install -----------------------------------------------------------
# BiocManager must exist before any Bioconductor package can be installed.
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}

# Only install what is missing, so re-running this script is fast.
installed <- rownames(installed.packages())

to_install_cran <- setdiff(cran_packages, installed)
if (length(to_install_cran) > 0) {
  install.packages(to_install_cran, repos = "https://cloud.r-project.org")
}

to_install_bioc <- setdiff(bioc_packages, installed)
if (length(to_install_bioc) > 0) {
  # update = FALSE / ask = FALSE: do not upgrade other packages or prompt.
  BiocManager::install(to_install_bioc, update = FALSE, ask = FALSE)
}

## ---- load and verify -----------------------------------------------------
# TRUE/FALSE for every package: can it be loaded?
all_packages <- c(cran_packages, bioc_packages)
load_status <- vapply(all_packages, function(pkg) {
  requireNamespace(pkg, quietly = TRUE)
}, logical(1))

## ---- save sessionInfo ----------------------------------------------------
# Attach every package that loaded, then record versions for reproducibility.
if (!dir.exists(results_dir)) dir.create(results_dir, recursive = TRUE)
invisible(lapply(all_packages[load_status], library, character.only = TRUE))
writeLines(capture.output(sessionInfo()), file.path(results_dir, "sessionInfo.txt"))

## ---- self-checks ----------------------------------------------------------
# Each script ends with PASS/WARN lines so problems are easy to spot in the log.
cat("\n==== 00_setup.R self-checks ====\n")
for (pkg in all_packages) {
  status <- if (load_status[[pkg]]) "PASS" else "WARN"
  cat(sprintf("%s: package '%s' available\n", status, pkg))
}
if (all(load_status)) {
  cat("PASS: all packages installed and loaded\n")
} else {
  cat("WARN: some packages failed to install/load, see above\n")
}
cat(sprintf("PASS: sessionInfo saved to %s\n", file.path(results_dir, "sessionInfo.txt")))
