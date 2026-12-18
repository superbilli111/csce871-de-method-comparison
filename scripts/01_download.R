# =============================================================================
# 01_download.R  --  fetch the GEO files and check for the MaxQuant files
# -----------------------------------------------------------------------------
# RNA:     downloads the supplementary files of GEO series GSE264294 with
#          GEOquery. NOTE: GEO only provides FPKM values for this study, which
#          count-based methods (DESeq2, edgeR) cannot use. The counts actually
#          used in the analysis are made from the raw FASTQ files with Salmon
#          (02b_rna_salmon.slurm) and tximport (02c_tximport.R).
#
# Protein: the MaxQuant output (proteinGroups.txt, evidence.txt) for
#          PXD051806 / iProX IPX0008667000 must be downloaded by hand because
#          iProX has no stable API for scripted downloads:
#            1. Download "Database_search_result.rar" (NOT Original_data.rar)
#            2. Extract it
#            3. Copy proteinGroups.txt and evidence.txt into data/raw/
#          This script only checks that those two files are present.
#
# Run: Rscript scripts/01_download.R
# =============================================================================

## ---- settings ---------------------------------------------------------
geo_acc      <- "GSE264294"                       # GEO series of the IL-10 study
raw_dir      <- "data/raw"
geo_dir      <- file.path(raw_dir, "geo")
counts_out   <- file.path(raw_dir, "rna_counts.csv")
protein_groups_path <- file.path(raw_dir, "proteinGroups.txt")
evidence_path       <- file.path(raw_dir, "evidence.txt")

suppressPackageStartupMessages({
  library(GEOquery)
  library(data.table)
})

if (!dir.exists(raw_dir)) dir.create(raw_dir, recursive = TRUE)
if (!dir.exists(geo_dir)) dir.create(geo_dir, recursive = TRUE)

## ---- fetch GEO supplementary files --------------------------------------
# A failed download (e.g. no internet) only prints a warning instead of
# stopping, so the protein-file check below still runs.
cat(sprintf("Fetching supplementary files for %s ...\n", geo_acc))
supp_files <- tryCatch(
  getGEOSuppFiles(geo_acc, baseDir = geo_dir, makeDirectory = TRUE),
  error = function(e) {
    cat(sprintf("WARN: getGEOSuppFiles failed: %s\n", conditionMessage(e)))
    NULL
  }
)

# List whatever ended up in data/raw/geo/GSE264294/.
supp_dir <- file.path(geo_dir, geo_acc)
supp_listing <- if (dir.exists(supp_dir)) list.files(supp_dir, full.names = TRUE) else character(0)

if (length(supp_listing) == 0) {
  cat(sprintf(
    "WARN: no supplementary files found under %s. Download manually from\n  https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=%s\n  and place the gene count matrix in %s, then re-run this script.\n",
    supp_dir, geo_acc, raw_dir
  ))
} else {
  cat("Found supplementary files:\n")
  print(supp_listing)

  # Identify the count matrix file: look for something with "count" in the
  # name (case-insensitive). If there are multiple candidates, pick the
  # first and WARN so the user can confirm manually.
  count_candidates <- supp_listing[grepl("count", basename(supp_listing), ignore.case = TRUE)]
  if (length(count_candidates) == 0) {
    # Expected for GSE264294: it only has an FPKM file (see header above).
    cat("WARN: could not auto-identify a count-matrix file by name. Inspect the files above manually.\n")
  } else {
    if (length(count_candidates) > 1) {
      cat("WARN: multiple candidate count files found, using the first:\n")
      print(count_candidates)
    }
    chosen <- count_candidates[1]
    cat(sprintf("Using candidate count file: %s\n", chosen))

    # Read (handles .csv/.tsv/.txt, gzipped or not) and write out a clean
    # copy at a predictable path for 02_rna_prep.R.
    counts_raw <- tryCatch(fread(chosen), error = function(e) NULL)
    if (is.null(counts_raw)) {
      cat(sprintf("WARN: failed to read %s with fread(). Inspect the file format manually.\n", chosen))
    } else {
      fwrite(counts_raw, counts_out)
      cat(sprintf("PASS: wrote count matrix copy to %s (%d rows x %d cols)\n",
                   counts_out, nrow(counts_raw), ncol(counts_raw)))
    }
  }
}

## ---- check for MaxQuant protein files ------------------------------------
cat("\nChecking for MaxQuant protein output files (manual download required)...\n")
protein_groups_present <- file.exists(protein_groups_path)
evidence_present       <- file.exists(evidence_path)

if (!protein_groups_present || !evidence_present) {
  # Print step-by-step instructions for the manual download.
  cat(sprintf(
    paste0(
      "WARN: MaxQuant files not found in %s.\n",
      "  Needed: proteinGroups.txt, evidence.txt\n",
      "  Source: PXD051806 / iProX IPX0008667000\n",
      "  https://www.iprox.cn/page/project.html?id=IPX0008667000\n",
      "  Download 'Database_search_result.rar' (NOT Original_data.rar), extract it,\n",
      "  and copy proteinGroups.txt and evidence.txt into %s\n"
    ),
    raw_dir, raw_dir
  ))
} else {
  cat(sprintf("PASS: found %s\n", protein_groups_path))
  cat(sprintf("PASS: found %s\n", evidence_path))
}

## ---- self-checks ----------------------------------------------------------
cat("\n==== 01_download.R self-checks ====\n")
cat(sprintf("%s: RNA count matrix present at %s\n",
            if (file.exists(counts_out)) "PASS" else "WARN", counts_out))
cat(sprintf("%s: proteinGroups.txt present at %s\n",
            if (protein_groups_present) "PASS" else "WARN", protein_groups_path))
cat(sprintf("%s: evidence.txt present at %s\n",
            if (evidence_present) "PASS" else "WARN", evidence_path))
